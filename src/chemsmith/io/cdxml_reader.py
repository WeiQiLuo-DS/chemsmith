"""CDXML and CDX structural reader -> verified ChemIR."""

from __future__ import annotations

import math
import xml.etree.ElementTree as ET
from pathlib import Path
from typing import Any, Dict, List, Optional, Set, Tuple

from rdkit import Chem
from rdkit.Chem import rdDepictor, rdMolDescriptors
from rdkit.Geometry import Point3D

from ..core.ir import ChemIR, _perm_parity, ir_from_rdkit, verify_ir
from ..gates.identity_gate import (
    _ORD_TO_RDKIT,
    _chiral_tag_from_star,
    _find_simple_cycles,
    _parse_order_kind,
    _parse_xy,
)
from ..packs import PackBundle, load_packs
from ..scaffolds.furanose_haworth import FuranoseHaworthPlugin
from ..scaffolds.pyranose_chair import PyranoseChairPlugin
from ..superatom.fragment_engine import AbbreviationRegistry


# Standard open-source inline group SMILES fallbacks beyond standard abbreviations
_INLINE_GROUP_SMILES: Dict[str, str] = {
    "OH": "[*]O",
    "HO": "[*]O",
    "NH2": "[*]N",
    "H2N": "[*]N",
    "SH": "[*]S",
    "HS": "[*]S",
    "CH3": "[*]C",
    "H3C": "[*]C",
    "OTf": "[*]OS(=O)(=O)C(F)(F)F",
    "TfO": "[*]OS(=O)(=O)C(F)(F)F",
    "OMs": "[*]OS(=O)(=O)C",
    "MsO": "[*]OS(=O)(=O)C",
    "OTs": "[*]OS(=O)(=O)c1ccc(C)cc1",
    "TsO": "[*]OS(=O)(=O)c1ccc(C)cc1",
    "NO2": "[*][N+](=O)[O-]",
    "O2N": "[*][N+](=O)[O-]",
    "CN": "[*]C#N",
    "NC": "[*]C#N",
    "CHO": "[*]C=O",
    "OHC": "[*]C=O",
    "SO2Me": "[*]S(=O)(=O)C",
    "MeO2S": "[*]S(=O)(=O)C",
    "SO2Ph": "[*]S(=O)(=O)c1ccccc1",
    "PhO2S": "[*]S(=O)(=O)c1ccccc1",
    "CH2OH": "[*]CO",
    "HOH2C": "[*]CO",
    "CH2OAc": "[*]COC(=O)C",
    "AcOH2C": "[*]COC(=O)C",
    "CH2OBz": "[*]COC(=O)c1ccccc1",
    "BzOH2C": "[*]COC(=O)c1ccccc1",
    "CH2OBn": "[*]COCc1ccccc1",
    "BnOH2C": "[*]COCc1ccccc1",
    "CCl3": "[*]C(Cl)(Cl)Cl",
    "Cl3C": "[*]C(Cl)(Cl)Cl",
    "CO2Bn": "[*]C(=O)OCc1ccccc1",
    "BnO2C": "[*]C(=O)OCc1ccccc1",
    "CO2tBu": "[*]C(=O)OC(C)(C)C",
    "tBuO2C": "[*]C(=O)OC(C)(C)C",
}

_PLAIN_ELEMENT_SPELLS: Dict[str, int] = {
    "H": 1, "B": 5, "C": 6, "N": 7, "O": 8, "F": 9,
    "Si": 14, "P": 15, "S": 16, "Cl": 17, "Se": 34, "Br": 35, "I": 53,
    "NH": 7, "HN": 7, "NH2": 7, "H2N": 7,
    "OH": 8, "HO": 8, "SH": 16, "HS": 16,
    "CH": 6, "HC": 6, "CH2": 6, "CH3": 6, "H3C": 6,
}


def _build_label_smiles_map(registry: AbbreviationRegistry) -> Dict[str, str]:
    """Build forward + left-reversed ChemDraw abbreviation lookup table from PackBundle."""
    table: Dict[str, str] = dict(_INLINE_GROUP_SMILES)
    fixed_revs = {
        "CO2Me": ["MeO2C", "MeOOC"],
        "CO2Et": ["EtO2C", "EtOOC"],
        "CO2H": ["HO2C", "HOOC"],
        "CF3": ["F3C"],
        "CCl3": ["Cl3C"],
        "NO2": ["O2N"],
        "N3": ["N3"],
        "N2": ["N2"],
        "NHAc": ["AcHN", "AcNH"],
        "NHBoc": ["BocHN", "BocNH"],
        "NHFmoc": ["FmocHN", "FmocNH"],
        "NHTroc": ["TrocHN", "TrocNH"],
    }
    for entry in registry.entries:
        lbl = entry.label
        smi = entry.smiles
        table[lbl] = smi
        if lbl in fixed_revs:
            for rv in fixed_revs[lbl]:
                table.setdefault(rv, smi)
        if len(lbl) >= 2 and lbl[0] in ("O", "S") and lbl not in ("OH", "SH"):
            table.setdefault(lbl[1:] + lbl[0], smi)
        elif len(lbl) >= 3 and lbl.startswith("NH"):
            table.setdefault(lbl[2:] + "HN", smi)
            table.setdefault(lbl[2:] + "NH", smi)
        elif len(lbl) >= 4 and lbl.startswith("CH2"):
            table.setdefault(lbl[3:] + "H2C", smi)
    return table


def _collect_molecule_fragments(container: ET.Element) -> List[ET.Element]:
    """Collect molecule-level <fragment> children from <page> or nested <group> elements."""
    frags: List[ET.Element] = []
    for child in container:
        if child.tag == "fragment":
            if child.find("n") is not None:
                frags.append(child)
        elif child.tag == "group":
            frags.extend(_collect_molecule_fragments(child))
    return frags


def _splice_smiles_subgraph(
    nid: str,
    xy: Tuple[float, float],
    smiles_star: str,
    nodes: Dict[str, Dict[str, Any]],
    bonds: List[Dict[str, Any]],
    frag_idx: int,
) -> Optional[str]:
    """Parse a [*]... SMILES group and add its atoms/bonds into (nodes, bonds), returning attach nid."""
    m = Chem.MolFromSmiles(smiles_star)
    if m is None:
        return None
    Chem.SanitizeMol(m)
    try:
        Chem.Kekulize(m, clearAromaticFlags=True)
    except Exception:
        pass
    dummy_idx = None
    attach_idx = None
    for a in m.GetAtoms():
        if a.GetAtomicNum() == 0:
            nbs = list(a.GetNeighbors())
            if len(nbs) == 1:
                dummy_idx = a.GetIdx()
                attach_idx = nbs[0].GetIdx()
                break
    if dummy_idx is None or attach_idx is None:
        return None

    rdDepictor.Compute2DCoords(m)
    conf = m.GetConformer()
    Chem.WedgeMolBonds(m, conf)
    p_att = conf.GetAtomPosition(attach_idx)

    idx_to_syn: Dict[int, str] = {}
    for a in m.GetAtoms():
        ix = a.GetIdx()
        if ix == dummy_idx:
            continue
        syn = f"{nid}__s{ix}"
        idx_to_syn[ix] = syn
        pos = conf.GetAtomPosition(ix)
        nodes[syn] = {
            "id": syn,
            "x": xy[0] + (pos.x - p_att.x) * 10.0,
            "y": xy[1] - (pos.y - p_att.y) * 10.0,
            "element": a.GetAtomicNum(),
            "charge": a.GetFormalCharge(),
            "isotope": a.GetIsotope() or None,
            "radical": a.GetNumRadicalElectrons(),
            "custom_text": None,
            "frag_idx": frag_idx,
        }

    b_type_to_ord = {
        Chem.BondType.SINGLE: 1.0,
        Chem.BondType.DOUBLE: 2.0,
        Chem.BondType.TRIPLE: 3.0,
        Chem.BondType.AROMATIC: 1.5,
    }
    for k, b in enumerate(m.GetBonds()):
        u, v = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        if u == dummy_idx or v == dummy_idx:
            continue
        bdir = b.GetBondDir()
        disp = ""
        if bdir == Chem.BondDir.BEGINWEDGE:
            disp = "WedgeBegin"
        elif bdir == Chem.BondDir.BEGINDASH:
            disp = "WedgedHashBegin"
        elif bdir == Chem.BondDir.UNKNOWN:
            disp = "Wavy"
        bonds.append({
            "id": f"{nid}__b{k}",
            "b": idx_to_syn[u],
            "e": idx_to_syn[v],
            "order": b_type_to_ord.get(b.GetBondType(), 1.0),
            "display": disp,
        })
    return idx_to_syn[attach_idx]


def _parse_radical(raw: Optional[str]) -> int:
    s = str(raw or "").strip().lower()
    if s == "doublet":
        return 1
    if s in ("triplet", "singlet", "diradical"):
        return 2
    return 0


def _extract_single_fragment_graph(
    frag_elem: ET.Element,
    frag_idx: int,
    label_map: Dict[str, str],
) -> Tuple[Dict[str, Dict[str, Any]], List[Dict[str, Any]], List[str]]:
    """Expand one molecule <fragment> including nested superatoms & Nicknames into (nodes, bonds, warnings)."""
    nodes: Dict[str, Dict[str, Any]] = {}
    bonds: List[Dict[str, Any]] = []
    rewire: Dict[str, str] = {}
    warnings: List[str] = []

    def _node_label(elem: ET.Element) -> str:
        if elem.attrib.get("GenericName"):
            return elem.attrib["GenericName"].strip()
        t_child = elem.find("t")
        if t_child is not None:
            return "".join(s.text or "" for s in t_child.findall(".//s")).strip()
        return ""

    for child in frag_elem:
        if child.tag == "n":
            nid = child.attrib["id"]
            x, y = _parse_xy(child.attrib.get("p"))
            nt = child.attrib.get("NodeType", "")
            lbl = _node_label(child)

            # 1. Native <n NodeType="Fragment"><fragment>...</fragment></n>
            if nt == "Fragment":
                sub_frag = child.find("fragment")
                if sub_frag is not None:
                    ext_ids: Set[str] = set()
                    sub_nodes: Dict[str, Dict[str, Any]] = {}
                    sub_bonds: List[Dict[str, Any]] = []
                    for sc in sub_frag:
                        if sc.tag == "n":
                            sid = f"{nid}__f_{sc.attrib['id']}"
                            sx, sy = _parse_xy(sc.attrib.get("p"))
                            snt = sc.attrib.get("NodeType", "")
                            if snt == "ExternalConnectionPoint":
                                ext_ids.add(sid)
                            else:
                                sub_nodes[sid] = {
                                    "id": sid,
                                    "x": sx,
                                    "y": sy,
                                    "element": int(sc.attrib.get("Element", "6")),
                                    "charge": int(sc.attrib.get("Charge", "0")),
                                    "isotope": int(sc.attrib["Isotope"]) if "Isotope" in sc.attrib else None,
                                    "num_h": int(sc.attrib["NumHydrogens"]) if "NumHydrogens" in sc.attrib else None,
                                    "radical": _parse_radical(sc.attrib.get("Radical")),
                                    "custom_text": _node_label(sc) or None,
                                    "frag_idx": frag_idx,
                                }
                        elif sc.tag == "b":
                            b_ord, b_kind = _parse_order_kind(sc.attrib.get("Order"), sc.attrib.get("Display"))
                            sub_bonds.append({
                                "id": f"{nid}__fb_{sc.attrib.get('id', '')}",
                                "b": f"{nid}__f_{sc.attrib['B']}",
                                "e": f"{nid}__f_{sc.attrib['E']}",
                                "order": b_ord,
                                "kind": b_kind,
                                "display": sc.attrib.get("Display", ""),
                            })
                    int_attach = None
                    kept_sub_bonds = []
                    for sb in sub_bonds:
                        if sb["b"] in ext_ids and sb["e"] in sub_nodes:
                            int_attach = sb["e"]
                        elif sb["e"] in ext_ids and sb["b"] in sub_nodes:
                            int_attach = sb["b"]
                        else:
                            kept_sub_bonds.append(sb)
                    # Only accept embedded expansion if every sub-node resolved to a real element
                    if int_attach is not None and all(sn["element"] > 0 for sn in sub_nodes.values()):
                        nodes.update(sub_nodes)
                        bonds.extend(kept_sub_bonds)
                        rewire[nid] = int_attach
                        continue

            # 2. Nickname / Fragment / Unspecified text label expansion via AbbreviationRegistry
            has_elem = "Element" in child.attrib and int(child.attrib.get("Element", "0")) > 0
            if nt in ("Fragment", "Nickname", "GenericNickname") or (lbl and (not has_elem or lbl not in _PLAIN_ELEMENT_SPELLS)):
                if lbl in label_map:
                    att = _splice_smiles_subgraph(nid, (x, y), label_map[lbl], nodes, bonds, frag_idx)
                    if att is not None:
                        rewire[nid] = att
                        continue
                elif nt == "Fragment" and lbl:
                    warnings.append(f"fragment_fallback_unresolved:{lbl}")

            # 3. Standard element or unresolved generic/Markush atom
            el_num = int(child.attrib.get("Element", "6")) if ("Element" in child.attrib or nt not in ("GenericNickname", "Nickname")) else 0
            if lbl in _PLAIN_ELEMENT_SPELLS and not has_elem:
                el_num = _PLAIN_ELEMENT_SPELLS[lbl]
            if nt in ("GenericNickname", "Nickname", "Query", "VariableAttachment", "MultiAttachment") and lbl not in _PLAIN_ELEMENT_SPELLS:
                el_num = 0
            nodes[nid] = {
                "id": nid,
                "x": x,
                "y": y,
                "element": el_num,
                "charge": int(child.attrib.get("Charge", "0")),
                "isotope": int(child.attrib["Isotope"]) if "Isotope" in child.attrib else None,
                "num_h": int(child.attrib["NumHydrogens"]) if "NumHydrogens" in child.attrib else None,
                "radical": _parse_radical(child.attrib.get("Radical")),
                "custom_text": lbl or None,
                "frag_idx": frag_idx,
            }
        elif child.tag == "b":
            b_ord, b_kind = _parse_order_kind(child.attrib.get("Order"), child.attrib.get("Display"))
            bonds.append({
                "id": child.attrib.get("id", ""),
                "b": child.attrib["B"],
                "e": child.attrib["E"],
                "order": b_ord,
                "kind": b_kind,
                "display": child.attrib.get("Display", ""),
            })

    # Rewire main bonds
    clean_bonds: List[Dict[str, Any]] = []
    for b in bonds:
        nb_a = rewire.get(b["b"], b["b"])
        nb_b = rewire.get(b["e"], b["e"])
        if nb_a in nodes and nb_b in nodes:
            b["b"] = nb_a
            b["e"] = nb_b
            clean_bonds.append(b)
    return nodes, clean_bonds, warnings


def _resolve_ball_legend_stitches(
    page: ET.Element,
    nodes: Dict[str, Dict[str, Any]],
    bonds: List[Dict[str, Any]],
) -> List[Tuple[str, str, str]]:
    """Detect ball-legend stub nodes in a fragment and stitch them to sphere attachment atoms on the page."""
    stub_ids = [nid for nid, nd in nodes.items() if nd.get("custom_text") == "R" or nd.get("element") == 0]
    if not stub_ids:
        return []

    spheres_on_page: List[Tuple[float, float, float]] = []
    legend_boxes: List[Tuple[float, float, float, float]] = []
    line_graphics: List[Tuple[float, float, float, float]] = []
    for g in page.findall("graphic"):
        gtype = g.attrib.get("GraphicType", "")
        if gtype == "Oval":
            ot = (g.attrib.get("OvalType") or "").lower()
            ft = (g.attrib.get("FillType") or "").lower()
            if "shaded" in ot or "shaded" in ft:
                cx, cy = _parse_xy(g.attrib.get("Center3D"))
                mx, my = _parse_xy(g.attrib.get("MajorAxisEnd3D"))
                r_sp = math.hypot(mx - cx, my - cy)
                if r_sp > 0.1:
                    spheres_on_page.append((cx, cy, r_sp))
        elif gtype == "Rectangle" and "roundedge" in (g.attrib.get("RectangleType") or "").lower():
            bb = (g.attrib.get("BoundingBox") or "").split()
            if len(bb) >= 4:
                x0, y0, x1, y1 = map(float, bb[:4])
                legend_boxes.append((min(x0, x1), min(y0, y1), max(x0, x1), max(y0, y1)))
        elif gtype == "Line":
            bb = (g.attrib.get("BoundingBox") or "").split()
            if len(bb) >= 4:
                x1, y1, x2, y2 = map(float, bb[:4])
                line_graphics.append((x1, y1, x2, y2))

    attach_pts: List[Tuple[float, float]] = []
    for x1, y1, x2, y2 in line_graphics:
        p1_on_sp = any(abs(math.hypot(x1 - scx, y1 - scy) - sr) < 2.5 for scx, scy, sr in spheres_on_page)
        p2_on_sp = any(abs(math.hypot(x2 - scx, y2 - scy) - sr) < 2.5 for scx, scy, sr in spheres_on_page)
        if p1_on_sp and not p2_on_sp:
            attach_pts.append((x2, y2))
        elif p2_on_sp and not p1_on_sp:
            attach_pts.append((x1, y1))
    if not attach_pts and legend_boxes:
        for x1, y1, x2, y2 in line_graphics:
            attach_pts.extend([(x1, y1), (x2, y2)])
    if not attach_pts:
        return []

    adj: Dict[str, List[str]] = {nid: [] for nid in nodes}
    for b in bonds:
        if b["b"] in adj and b["e"] in adj:
            adj[b["b"]].append(b["e"])
            adj[b["e"]].append(b["b"])

    def _component(start: str) -> Set[str]:
        comp: Set[str] = set()
        q = [start]
        while q:
            c = q.pop()
            if c in comp:
                continue
            comp.add(c)
            for nb in adj.get(c, []):
                if nb not in comp:
                    q.append(nb)
        return comp

    pending_stitches: List[Tuple[str, str, str]] = []
    for st_id in stub_ids:
        st_comp = _component(st_id)
        st_bonds = [b for b in bonds if b["b"] == st_id or b["e"] == st_id]
        if len(st_bonds) != 1:
            continue
        sb = st_bonds[0]
        legend_root = sb["e"] if sb["b"] == st_id else sb["b"]
        main_candidates = [
            nid
            for nid, nd in nodes.items()
            if nid not in st_comp and any(math.hypot(nd["x"] - lx, nd["y"] - ly) < 1.5 for lx, ly in attach_pts)
        ]
        if main_candidates:
            main_attach = sorted(main_candidates)[0]
            nodes[st_id]["element"] = 17
            pending_stitches.append((st_id, legend_root, main_attach))
    return pending_stitches


def _nodes_bonds_to_mol(
    nodes: Dict[str, Dict[str, Any]],
    bonds: List[Dict[str, Any]],
    pending_stitches: Optional[List[Tuple[str, str, str]]] = None,
) -> Tuple[Optional[Chem.Mol], Optional[str]]:
    """Convert expanded CDXML graph to sanitized RDKit Mol with 3D sugar & 2D wedge stereo restored."""
    for nid, nd in nodes.items():
        if int(nd["element"]) <= 0:
            return None, f"unresolved_markush_or_label:{nd.get('custom_text') or nid}"

    pyr_plugin = PyranoseChairPlugin()
    fur_plugin = FuranoseHaworthPlugin()
    stars: Dict[str, Dict[str, Any]] = {}

    for cyc6 in _find_simple_cycles(nodes, bonds, 6):
        s = pyr_plugin.lift_3d(nodes, bonds, cyc6)
        if s:
            stars.update(s)
    for cyc5 in _find_simple_cycles(nodes, bonds, 5):
        if any(c in stars for c in cyc5):
            continue
        s = fur_plugin.lift_3d(nodes, bonds, cyc5)
        if s:
            stars.update(s)

    rw = Chem.RWMol()
    nid_to_idx: Dict[str, int] = {}
    for nid, nd in nodes.items():
        a = Chem.Atom(int(nd["element"]))
        if nd.get("charge"):
            a.SetFormalCharge(int(nd["charge"]))
        if nd.get("isotope"):
            a.SetIsotope(int(nd["isotope"]))
        if nd.get("radical"):
            a.SetNumRadicalElectrons(int(nd["radical"]))
        if nd.get("num_h") is not None:
            a.SetNoImplicit(True)
            a.SetNumExplicitHs(int(nd["num_h"]))
        nid_to_idx[nid] = rw.AddAtom(a)

    for b in bonds:
        b_kind = str(b.get("kind", "covalent") or "covalent").lower()
        if b_kind in ("hbond", "ionic"):
            continue
        bt = Chem.BondType.DATIVE if b_kind == "dative" else _ORD_TO_RDKIT.get(float(b["order"]), Chem.BondType.SINGLE)
        u_i = nid_to_idx[b["b"]]
        v_i = nid_to_idx[b["e"]]
        if rw.GetBondBetweenAtoms(u_i, v_i) is not None:
            continue
        disp = (b.get("display") or "").lower()
        if disp == "wedgeend":
            rw.AddBond(v_i, u_i, bt)
            rb = rw.GetBondBetweenAtoms(v_i, u_i)
            if b["b"] not in stars and b["e"] not in stars:
                rb.SetBondDir(Chem.BondDir.BEGINWEDGE)
        elif disp == "wedgedhashend":
            rw.AddBond(v_i, u_i, bt)
            rb = rw.GetBondBetweenAtoms(v_i, u_i)
            if b["b"] not in stars and b["e"] not in stars:
                rb.SetBondDir(Chem.BondDir.BEGINDASH)
        else:
            rw.AddBond(u_i, v_i, bt)
            rb = rw.GetBondBetweenAtoms(u_i, v_i)
            if b["b"] not in stars and b["e"] not in stars:
                if disp == "wedgebegin":
                    rb.SetBondDir(Chem.BondDir.BEGINWEDGE)
                elif disp in ("wedgedhashbegin", "hash"):
                    rb.SetBondDir(Chem.BondDir.BEGINDASH)
                elif disp == "wavy":
                    rb.SetBondDir(Chem.BondDir.UNKNOWN)

    idx_to_nid = {v: k for k, v in nid_to_idx.items()}
    mol = rw.GetMol()
    conf2d = Chem.Conformer(mol.GetNumAtoms())
    for nid, ix in nid_to_idx.items():
        conf2d.SetAtomPosition(ix, Point3D(nodes[nid]["x"], -nodes[nid]["y"], 0.0))
    conf_id = mol.AddConformer(conf2d, assignId=True)
    Chem.SanitizeMol(mol)
    Chem.DetectBondStereoChemistry(mol, mol.GetConformer(conf_id))
    Chem.AssignChiralTypesFromBondDirs(mol, conf_id)

    rw2 = Chem.RWMol(mol)
    added_h: List[int] = []
    added_tags: List[Tuple[int, Chem.ChiralType]] = []
    for cid, star in stars.items():
        c_idx = nid_to_idx[cid]
        atom = rw2.GetAtomWithIdx(c_idx)
        cur_nbr_ids = [idx_to_nid[b.GetOtherAtom(atom).GetIdx()] for b in atom.GetBonds()]
        tag, needs_h = _chiral_tag_from_star(star, cur_nbr_ids)
        if needs_h:
            if atom.GetNoImplicit() and atom.GetNumExplicitHs() > 0:
                atom.SetNumExplicitHs(atom.GetNumExplicitHs() - 1)
            h_idx = rw2.AddAtom(Chem.Atom(1))
            rw2.AddBond(c_idx, h_idx, Chem.BondType.SINGLE)
            added_h.append(c_idx)
            added_tags.append((c_idx, tag))
        else:
            atom.SetChiralTag(tag)
    for c_idx, tag in added_tags:
        rw2.GetAtomWithIdx(c_idx).SetChiralTag(tag)

    stub_indices_to_remove: List[int] = []
    for st_id, legend_root, main_attach in (pending_stitches or ()):
        st_idx = nid_to_idx[st_id]
        lr_idx = nid_to_idx[legend_root]
        ma_idx = nid_to_idx[main_attach]
        lr_atom = rw2.GetAtomWithIdx(lr_idx)
        before_nbrs = [b.GetOtherAtom(lr_atom).GetIdx() for b in lr_atom.GetBonds()]
        before_tag = lr_atom.GetChiralTag()
        rw2.RemoveBond(lr_idx, st_idx)
        rw2.AddBond(lr_idx, ma_idx, Chem.BondType.SINGLE)
        after_nbrs = [b.GetOtherAtom(lr_atom).GetIdx() for b in lr_atom.GetBonds()]
        expected_nbrs = [ma_idx if x == st_idx else x for x in before_nbrs]
        if before_tag in (Chem.ChiralType.CHI_TETRAHEDRAL_CW, Chem.ChiralType.CHI_TETRAHEDRAL_CCW):
            if _perm_parity(expected_nbrs, after_nbrs) % 2 == 1:
                before_tag = (
                    Chem.ChiralType.CHI_TETRAHEDRAL_CCW
                    if before_tag == Chem.ChiralType.CHI_TETRAHEDRAL_CW
                    else Chem.ChiralType.CHI_TETRAHEDRAL_CW
                )
            lr_atom.SetChiralTag(before_tag)
        stub_indices_to_remove.append(st_idx)

    for st_idx in sorted(stub_indices_to_remove, reverse=True):
        rw2.RemoveAtom(st_idx)

    mol_final = rw2.GetMol()
    for b in mol_final.GetBonds():
        if b.GetBondDir() in (Chem.BondDir.BEGINWEDGE, Chem.BondDir.BEGINDASH, Chem.BondDir.UNKNOWN):
            b.SetBondDir(Chem.BondDir.NONE)
    mol_no_h = Chem.RemoveHs(mol_final)
    Chem.SanitizeMol(mol_no_h)
    Chem.AssignStereochemistry(mol_no_h, cleanIt=True, force=True)
    return mol_no_h, None


def read_cdxml_molecules(
    path: str | Path,
    include_user_packs: bool = True,
    bundle: Optional[PackBundle] = None,
) -> Dict[str, Any]:
    """Read a CDXML or CDX file into verified ChemIR objects per molecule fragment."""
    src = Path(path)
    suffix = src.suffix.lower()
    if suffix == ".cdx":
        return {
            "source": str(src),
            "kind": "cdx",
            "molecules": [],
            "skipped_fragments": [],
            "ok": False,
            "error": "Direct binary .cdx parsing is not bundled in clean-room MIT ChemSmith; convert to .cdxml first.",
        }
    else:
        root = ET.parse(str(src)).getroot()
        kind = "cdxml"

    if bundle is None:
        bundle = load_packs(include_user_packs=include_user_packs)
    label_map = _build_label_smiles_map(AbbreviationRegistry(bundle))

    pages = root.findall("page") or [root]
    molecules: List[Dict[str, Any]] = []
    skipped: List[Dict[str, Any]] = []

    fidx_global = 0
    for page in pages:
        frags = _collect_molecule_fragments(page)
        for frag in frags:
            fidx = fidx_global
            fidx_global += 1
            fid = frag.attrib.get("id", f"frag_{fidx}")
            bb = frag.attrib.get("BoundingBox", "")
            nodes, bonds, warnings = _extract_single_fragment_graph(frag, fidx, label_map)
            if not nodes:
                skipped.append({"fragment_id": fid, "status": "empty"})
                continue
            pending_stitches = _resolve_ball_legend_stitches(page, nodes, bonds)
            try:
                mol, err = _nodes_bonds_to_mol(nodes, bonds, pending_stitches=pending_stitches)
            except Exception as exc:
                skipped.append({"fragment_id": fid, "status": "parse_error", "reason": str(exc)})
                continue
            if mol is None:
                skipped.append({"fragment_id": fid, "status": "generic_markush", "reason": err})
                continue

            ir = ir_from_rdkit(mol, prefix=f"f{fidx}_")
            vrep = verify_ir(ir)
            molecules.append({
                "fragment_id": fid,
                "ir": ir,
                "smiles": Chem.MolToSmiles(mol, isomericSmiles=True),
                "inchikey": Chem.MolToInchiKey(mol),
                "formula": rdMolDescriptors.CalcMolFormula(mol),
                "verified": bool(vrep.get("ok")),
                "verify_report": vrep,
                "bbox": bb,
                "warnings": warnings,
            })

    return {
        "source": str(src),
        "kind": kind,
        "molecules": molecules,
        "skipped_fragments": skipped,
        "ok": True,
    }
