"""Generic CoordGen layout helper for non-scaffold subgraphs & sidechains."""

from __future__ import annotations

import math
from typing import Any, Dict, List, Optional, Set, Tuple

from rdkit import Chem
from rdkit.Chem import rdDepictor

from ..core.ir import BondIR, ChemIR, _element_z

_BOND_TYPES = {
    1.0: Chem.BondType.SINGLE,
    1.5: Chem.BondType.AROMATIC,
    2.0: Chem.BondType.DOUBLE,
    3.0: Chem.BondType.TRIPLE,
}


def layout_subgraph_coordgen(
    ir: ChemIR,
    atom_ids: Set[str],
    bond_len: float = 25.2,
    coord_map: Optional[Dict[str, Tuple[float, float]]] = None,
) -> Tuple[Dict[str, Tuple[float, float]], Dict[Tuple[str, str], Dict[str, Any]]]:
    """Generate clean 2D coordinates (y-down screen points) and wedge/hash displays via RDKit."""
    id_list = sorted(atom_ids)
    rw = Chem.RWMol()
    id_to_idx: Dict[str, int] = {}

    for aid in id_list:
        air = ir.atom_by_id(aid)
        z = _element_z(air.element)
        atom = Chem.Atom(z)
        if air.charge:
            atom.SetFormalCharge(int(air.charge))
        if air.radical:
            atom.SetNumRadicalElectrons(int(air.radical))
        if air.isotope:
            atom.SetIsotope(int(air.isotope))
        if air.explicit_h is not None:
            atom.SetNoImplicit(True)
            atom.SetNumExplicitHs(int(air.explicit_h))
        id_to_idx[aid] = rw.AddAtom(atom)

    for b in ir.bonds:
        if b.a in id_to_idx and b.b in id_to_idx:
            bt = _BOND_TYPES.get(float(b.order), Chem.BondType.SINGLE)
            rw.AddBond(id_to_idx[b.a], id_to_idx[b.b], bt)

    double_bond_specs: List[Tuple[int, int, int, int, str]] = []
    # Apply stereochemistry onto sub-mol BEFORE Compute2DCoords / WedgeMolBonds
    for st in ir.stereo:
        if st.kind == "tetrahedral" and st.atoms and st.atoms[0] in id_to_idx:
            cid = st.atoms[0]
            # Only apply if all stereocenter's neighbors are in id_to_idx
            cidx = id_to_idx[cid]
            atom = rw.GetAtomWithIdx(cidx)
            parity = st.params.get("parity")
            nbr_order = st.params.get("nbr_order")
            if parity in ("CW", "CCW") and nbr_order and all(n in id_to_idx for n in nbr_order):
                actual_nbrs = [b.GetOtherAtom(atom).GetIdx() for b in atom.GetBonds()]
                mapped = [id_to_idx[n] for n in nbr_order]
                if set(mapped) == set(actual_nbrs) and len(mapped) == len(actual_nbrs):
                    from ..core.ir import _perm_parity
                    tag = Chem.ChiralType.CHI_TETRAHEDRAL_CW if parity == "CW" else Chem.ChiralType.CHI_TETRAHEDRAL_CCW
                    if _perm_parity(mapped, actual_nbrs) % 2 == 1:
                        tag = (
                            Chem.ChiralType.CHI_TETRAHEDRAL_CCW
                            if tag == Chem.ChiralType.CHI_TETRAHEDRAL_CW
                            else Chem.ChiralType.CHI_TETRAHEDRAL_CW
                        )
                    atom.SetChiralTag(tag)
        elif st.kind == "double_bond" and len(st.atoms) >= 4:
            if all(x in id_to_idx for x in st.atoms[:4]):
                a1, d1, d2, a2 = [id_to_idx[x] for x in st.atoms[:4]]
                bond = rw.GetBondBetweenAtoms(d1, d2)
                if bond is not None and st.value in ("E", "Z"):
                    bond.SetStereoAtoms(a1, a2)
                    b1 = rw.GetBondBetweenAtoms(a1, d1)
                    b2 = rw.GetBondBetweenAtoms(d2, a2)
                    if b1 is not None and b2 is not None:
                        b1.SetBondDir(
                            Chem.BondDir.ENDUPRIGHT if b1.GetBeginAtomIdx() == a1 else Chem.BondDir.ENDDOWNRIGHT
                        )
                        want_trans = st.value == "E"
                        b2.SetBondDir(
                            (Chem.BondDir.ENDUPRIGHT if b2.GetBeginAtomIdx() == d2 else Chem.BondDir.ENDDOWNRIGHT)
                            if want_trans
                            else (Chem.BondDir.ENDDOWNRIGHT if b2.GetBeginAtomIdx() == d2 else Chem.BondDir.ENDUPRIGHT)
                        )
                        double_bond_specs.append((a1, d1, d2, a2, st.value))

    allow_relaxed = ir.has_non_closed_shell_features() or any(
        b.kind in ("partial", "hbond", "dative", "ionic")
        for b in ir.bonds
        if b.a in id_to_idx and b.b in id_to_idx
    )

    mol = rw.GetMol()
    relaxed_mode = False
    if allow_relaxed:
        try:
            Chem.SanitizeMol(mol)
        except Exception:
            relaxed_mode = True
            mol.UpdatePropertyCache(strict=False)
            Chem.SanitizeMol(
                mol,
                Chem.SanitizeFlags.SANITIZE_ALL
                ^ Chem.SanitizeFlags.SANITIZE_PROPERTIES
                ^ Chem.SanitizeFlags.SANITIZE_KEKULIZE,
            )
    else:
        Chem.SanitizeMol(mol)

    if relaxed_mode:
        try:
            Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
        except Exception:
            pass
    else:
        Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
    if double_bond_specs:
        for a1, d1, d2, a2, target_ez in double_bond_specs:
            db = mol.GetBondBetweenAtoms(d1, d2)
            if db is None:
                continue
            want = Chem.BondStereo.STEREOE if target_ez == "E" else Chem.BondStereo.STEREOZ
            if db.GetStereo() in (Chem.BondStereo.STEREOE, Chem.BondStereo.STEREOZ) and db.GetStereo() != want:
                b2 = mol.GetBondBetweenAtoms(d2, a2)
                if b2 is not None:
                    cur = b2.GetBondDir()
                    b2.SetBondDir(
                        Chem.BondDir.ENDDOWNRIGHT if cur == Chem.BondDir.ENDUPRIGHT else Chem.BondDir.ENDUPRIGHT
                    )
        Chem.AssignStereochemistry(mol, cleanIt=True, force=True)

    # Single-atom / monatomic ion guard (rdCoordGen produces NaN on 1-atom graphs)
    if len(id_list) <= 1:
        return {aid: (0.0, 0.0) for aid in id_list}, {}

    # Generate 2D coords via rdCoordGen (falls back to Compute2DCoords if coord_map given)
    if coord_map:
        # coord_map is in screen y-down points; convert to RDKit y-up (bond_len -> 1.5 A)
        scale_in = 1.5 / (bond_len or 25.2)
        cmap_rd = {
            id_to_idx[k]: Chem.rdGeometry.Point2D(v[0] * scale_in, -v[1] * scale_in)
            for k, v in coord_map.items()
            if k in id_to_idx
        }
        rdDepictor.Compute2DCoords(mol, coordMap=cmap_rd)
    else:
        try:
            from rdkit.Chem import rdCoordGen
            rdCoordGen.AddCoords(mol)
        except Exception:
            rdDepictor.Compute2DCoords(mol)

    conf = mol.GetConformer()
    # Normalize bond length strictly to bond_len unless pinned coord_map dictates scale
    def _bond_lens(c_obj):
        out_l = []
        for b in mol.GetBonds():
            p1 = c_obj.GetAtomPosition(b.GetBeginAtomIdx())
            p2 = c_obj.GetAtomPosition(b.GetEndAtomIdx())
            d = math.hypot(p2.x - p1.x, p2.y - p1.y)
            if math.isnan(d) or d > 1e-4:
                out_l.append(d)
        return out_l

    lens = _bond_lens(conf)
    med = sorted(lens)[len(lens) // 2] if lens else 1.5
    if not coord_map and lens and (any(math.isnan(v) for v in lens) or math.isnan(med) or med <= 1e-6 or (min(lens) / med) < 0.55):
        rdDepictor.Compute2DCoords(mol)
        conf = mol.GetConformer()
        lens = _bond_lens(conf)
        med = sorted(lens)[len(lens) // 2] if lens else 1.5
    scale_out = bond_len / (med if (med and not math.isnan(med) and med > 1e-6) else 1.5)

    coords: Dict[str, Tuple[float, float]] = {}
    for aid, idx in id_to_idx.items():
        p = conf.GetAtomPosition(idx)
        cx = 0.0 if math.isnan(p.x) else p.x * scale_out
        cy = 0.0 if math.isnan(p.y) else -p.y * scale_out
        coords[aid] = (cx, cy)

    # Assign 2D wedge/hash marks cleanly from mol chiral centers
    try:
        Chem.WedgeMolBonds(mol, conf)
    except Exception:
        if not relaxed_mode:
            raise
    idx_to_id = {v: k for k, v in id_to_idx.items()}
    bond_styles: Dict[Tuple[str, str], Dict[str, Any]] = {}
    for b in mol.GetBonds():
        u_id = idx_to_id[b.GetBeginAtomIdx()]
        v_id = idx_to_id[b.GetEndAtomIdx()]
        bdir = b.GetBondDir()
        disp = ""
        if bdir == Chem.BondDir.BEGINWEDGE:
            disp = "WedgeBegin"
        elif bdir == Chem.BondDir.BEGINDASH:
            disp = "WedgedHashBegin"
        elif bdir == Chem.BondDir.UNKNOWN:
            disp = "Wavy"
        bond_styles[(u_id, v_id)] = {"display": disp, "b": u_id, "e": v_id}

    return coords, bond_styles
