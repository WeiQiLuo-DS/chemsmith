"""Default common-core MCS orientation alignment across reaction and catalytic-cycle species."""

from __future__ import annotations

import math
from typing import Any, Dict, List, Optional, Sequence, Set, Tuple

from rdkit import Chem
from rdkit.Chem import rdFMCS

from ..core.ir import ChemIR, DisplayIntent
from ..scaffolds import default_scaffold_registry
from ..scaffolds.pyranose_chair import _ir_to_proxy_rdkit
from ..superatom.fragment_engine import compute_superatom_text_layout
from .models import AssembledMolecule


def _has_explicit_orientation_override(orients: Dict[str, Any], keys: Set[str]) -> bool:
    """Return True when orientations explicitly sets rotate_deg/flip_x/flip_y/view/conformer/align_core=False."""
    if orients.get("align_core") is False:
        return True
    for k in keys:
        ov = orients.get(k)
        if ov is None:
            continue
        if isinstance(ov, dict):
            if ov.get("align_core") is False:
                return True
            if any(
                ov.get(fk) is not None and ov.get(fk) is not False
                for fk in ("rotate_deg", "flip_x", "flip_y", "view", "conformer", "projection")
            ):
                return True
        elif ov:
            return True
    return False


def _is_molecule_skipped(
    idx: int,
    ir: ChemIR,
    scene_spec: Dict[str, Any],
    intent: Optional[DisplayIntent],
) -> bool:
    """Return True for locked scaffold templates or molecules with explicit orientation hints."""
    if ir.motifs or default_scaffold_registry().match_all(ir):
        return True

    if intent is not None and getattr(intent, "align_core", None) is False:
        return True

    pmis = scene_spec.get("per_molecule_intents") or []
    if idx < len(pmis) and isinstance(pmis[idx], dict):
        pmi = pmis[idx]
        if pmi.get("align_core") is False or pmi.get("face_toward"):
            return True
        pmi_or = pmi.get("orientations")
        if isinstance(pmi_or, dict) and pmi_or:
            mol_id = ir.identity.get("id") or ir.provenance.get("id")
            pmi_keys = {str(idx), f"mol_{idx}", f"m{idx}", *( [str(mol_id)] if mol_id else [] )}
            if _has_explicit_orientation_override(pmi_or, pmi_keys) or any(
                pmi_or.get(fk) is not None and pmi_or.get(fk) is not False
                for fk in ("rotate_deg", "flip_x", "flip_y", "view", "conformer", "projection")
            ):
                return True

    if intent is not None:
        orients = intent.orientations or {}
        mol_id = ir.identity.get("id") or ir.provenance.get("id")
        keys_to_check = {str(idx), f"mol_{idx}", f"m{idx}"}
        if mol_id:
            keys_to_check.add(str(mol_id))
        if _has_explicit_orientation_override(orients, keys_to_check):
            return True

        ir_atom_ids = {a.id for a in ir.atoms}
        for ft in intent.face_toward or ():
            if not isinstance(ft, dict):
                continue
            if ft.get("mol") == idx or ft.get("mol_idx") == idx:
                return True
            if ft.get("from") in ir_atom_ids or ft.get("to") in ir_atom_ids:
                return True
    return False


def _min_nonbonded_clearance_bl(asm: AssembledMolecule, bond_len: float) -> float:
    """Return minimum pairwise distance (in BL) between non-bonded nodes in AssembledMolecule."""
    adj: Dict[str, Set[str]] = {nid: set() for nid in asm.nodes}
    for bd in asm.bonds:
        b_id, e_id = bd["b"], bd["e"]
        if b_id in adj and e_id in adj:
            adj[b_id].add(e_id)
            adj[e_id].add(b_id)
    nids = list(asm.nodes.keys())
    if len(nids) < 2:
        return 999.0
    min_d = 999.0
    bl = max(1e-6, float(bond_len))
    for i in range(len(nids)):
        u = nids[i]
        ux, uy = float(asm.nodes[u]["x"]), float(asm.nodes[u]["y"])
        for j in range(i + 1, len(nids)):
            v = nids[j]
            if v in adj[u]:
                continue
            vx, vy = float(asm.nodes[v]["x"]), float(asm.nodes[v]["y"])
            d_bl = math.hypot(ux - vx, uy - vy) / bl
            if d_bl < min_d:
                min_d = d_bl
    return min_d


def _best_2d_rotation_kabsch(
    pts_k: List[Tuple[float, float]],
    pts_ref: List[Tuple[float, float]],
) -> Tuple[float, float]:
    """Compute optimal pure 2D rotation (det=+1, never reflection) aligning pts_k onto pts_ref."""
    n = len(pts_k)
    mx_k = sum(p[0] for p in pts_k) / n
    my_k = sum(p[1] for p in pts_k) / n
    mx_r = sum(p[0] for p in pts_ref) / n
    my_r = sum(p[1] for p in pts_ref) / n
    a_sum = 0.0
    b_sum = 0.0
    for (kx, ky), (rx, ry) in zip(pts_k, pts_ref):
        ux, uy = kx - mx_k, ky - my_k
        vx, vy = rx - mx_r, ry - my_r
        a_sum += ux * vx + uy * vy
        b_sum += ux * vy - uy * vx
    if math.hypot(a_sum, b_sum) < 1e-9:
        return 0.0, 1e9
    theta = math.atan2(b_sum, a_sum)
    ct, st = math.cos(theta), math.sin(theta)
    sq = 0.0
    for (kx, ky), (rx, ry) in zip(pts_k, pts_ref):
        ux, uy = kx - mx_k, ky - my_k
        vx, vy = rx - mx_r, ry - my_r
        dx = (ct * ux - st * uy) - vx
        dy = (st * ux + ct * uy) - vy
        sq += dx * dx + dy * dy
    return theta, math.sqrt(sq / n)


def _rotate_assembled_molecule(asm: AssembledMolecule, theta_rad: float) -> None:
    """Rotate all coordinates of an AssembledMolecule around its node centroid by theta_rad."""
    if not asm.nodes or abs(theta_rad) < 1e-6:
        return
    xs = [float(n["x"]) for n in asm.nodes.values()]
    ys = [float(n["y"]) for n in asm.nodes.values()]
    cx = sum(xs) / len(xs)
    cy = sum(ys) / len(ys)
    ct, st = math.cos(theta_rad), math.sin(theta_rad)

    def _rot(x: float, y: float) -> Tuple[float, float]:
        dx, dy = x - cx, y - cy
        return (cx + ct * dx - st * dy, cy + st * dx + ct * dy)

    parent_of: Dict[str, str] = {}
    for bd in asm.bonds:
        b_id, e_id = bd["b"], bd["e"]
        if b_id in asm.nodes and e_id in asm.nodes:
            parent_of.setdefault(b_id, e_id)
            parent_of.setdefault(e_id, b_id)

    for n in asm.nodes.values():
        n["x"], n["y"] = _rot(float(n["x"]), float(n["y"]))
        fd = n.get("fragment_data")
        if fd:
            for inn in fd.get("inner_nodes", ()):
                inn["x"], inn["y"] = _rot(float(inn["x"]), float(inn["y"]))

    for aid, n in asm.nodes.items():
        fd = n.get("fragment_data")
        if fd and aid in parent_of:
            par = asm.nodes[parent_of[aid]]
            fd["text_layout"] = compute_superatom_text_layout(
                fd["label"],
                (float(n["x"]), float(n["y"])),
                (float(par["x"]), float(par["y"])),
            )

    for sp in asm.spheres:
        sp.cx, sp.cy = _rot(float(sp.cx), float(sp.cy))
    for bx in asm.boxes:
        pts = [_rot(bx.x0, bx.y0), _rot(bx.x1, bx.y0), _rot(bx.x1, bx.y1), _rot(bx.x0, bx.y1)]
        bx.x0 = min(p[0] for p in pts)
        bx.x1 = max(p[0] for p in pts)
        bx.y0 = min(p[1] for p in pts)
        bx.y1 = max(p[1] for p in pts)
        bx.caption_xy = _rot(float(bx.caption_xy[0]), float(bx.caption_xy[1]))
    for hl in asm.halos:
        hl.cx, hl.cy = _rot(float(hl.cx), float(hl.cy))
    for ln in asm.extra_lines:
        ln["p1"] = _rot(float(ln["p1"][0]), float(ln["p1"][1]))
        ln["p2"] = _rot(float(ln["p2"][0]), float(ln["p2"][1]))
    for gr in getattr(asm, "graphics", []):
        if "center" in gr:
            gr["center"] = _rot(float(gr["center"][0]), float(gr["center"][1]))
        if "tip" in gr:
            gr["tip"] = _rot(float(gr["tip"][0]), float(gr["tip"][1]))
        if "p1" in gr:
            gr["p1"] = _rot(float(gr["p1"][0]), float(gr["p1"][1]))
        if "p2" in gr:
            gr["p2"] = _rot(float(gr["p2"][0]), float(gr["p2"][1]))
    for cap in getattr(asm, "captions", []):
        cap["x"], cap["y"] = _rot(float(cap["x"]), float(cap["y"]))


def _heavy_atom_count(mol: Chem.Mol) -> int:
    return sum(1 for a in mol.GetAtoms() if a.GetAtomicNum() > 1)


def _find_mcs_with_ring(m_ref: Chem.Mol, m_k: Chem.Mol) -> Optional[Tuple[Chem.Mol, rdFMCS.MCSResult]]:
    """Run FindMCS requiring >= 5 atoms, >= 50% of smaller heavy-atom core, and >= 1 ring bond."""
    min_heavy = min(_heavy_atom_count(m_ref), _heavy_atom_count(m_k))
    min_atoms = max(5.0, 0.5 * float(min_heavy))
    for bond_cmp in (rdFMCS.BondCompare.CompareOrder, rdFMCS.BondCompare.CompareAny):
        mcs = rdFMCS.FindMCS(
            [m_ref, m_k],
            ringMatchesRingOnly=True,
            completeRingsOnly=True,
            bondCompare=bond_cmp,
            atomCompare=rdFMCS.AtomCompare.CompareElements,
            timeout=2,
        )
        if mcs.canceled or mcs.numAtoms < min_atoms or mcs.numBonds < 1 or not mcs.smartsString:
            continue
        q_mol = Chem.MolFromSmarts(mcs.smartsString)
        if q_mol is None:
            continue
        match_ref = m_ref.GetSubstructMatch(q_mol)
        if not match_ref:
            continue
        mset_ref = set(match_ref)
        has_ring_bond = any(
            b.IsInRing() and b.GetBeginAtomIdx() in mset_ref and b.GetEndAtomIdx() in mset_ref
            for b in m_ref.GetBonds()
        )
        if has_ring_bond:
            return q_mol, mcs
    return None


def align_common_cores_across_molecules(
    irs: Sequence[ChemIR],
    asms: Sequence[AssembledMolecule],
    scene_spec: Optional[Dict[str, Any]],
    intent: Optional[DisplayIntent] = None,
    *,
    bond_len: float = 25.2,
) -> None:
    """Align generic molecules' common cyclic MCS core orientation to the reference molecule."""
    if not scene_spec or not scene_spec.get("align_common_core", True):
        return
    if intent is not None and getattr(intent, "align_core", None) is False:
        return
    kind = str(scene_spec.get("kind", "single")).lower()
    if kind not in ("reaction", "catalytic_cycle") or len(asms) < 2 or len(irs) != len(asms):
        return

    ref_idx = int(scene_spec.get("reference_mol", 0) or 0)
    ref_entry: Optional[Tuple[int, Chem.Mol, Dict[int, str], AssembledMolecule]] = None
    candidates: List[Tuple[int, Chem.Mol, Dict[int, str], AssembledMolecule]] = []
    for idx, (ir, asm) in enumerate(zip(irs, asms)):
        is_ref_cand = (idx == ref_idx)
        is_sym_anh = bool((asm.ball_stitch_info or {}).get("symmetric_anhydride"))
        if not is_ref_cand and (is_sym_anh or _is_molecule_skipped(idx, ir, scene_spec, intent)):
            continue
        try:
            mol, id_to_idx = _ir_to_proxy_rdkit(ir)
        except Exception:
            continue
        if _heavy_atom_count(mol) < 5:
            continue
        idx_to_id = {v: k for k, v in id_to_idx.items()}
        entry = (idx, mol, idx_to_id, asm)
        if is_ref_cand and not is_sym_anh:
            ref_entry = entry
        if not is_sym_anh and not _is_molecule_skipped(idx, ir, scene_spec, intent):
            candidates.append(entry)

    if ref_entry is None:
        if len(candidates) < 2:
            return
        ref_entry = candidates[0]
        targets = candidates[1:]
    else:
        targets = [c for c in candidates if c[0] != ref_entry[0]]
        if not targets:
            return

    _, m_ref, idx_to_id_ref, asm_ref = ref_entry
    for _, m_k, idx_to_id_k, asm_k in targets:
        res = _find_mcs_with_ring(m_ref, m_k)
        if res is None:
            continue
        q_mol, _ = res
        match_ref = m_ref.GetSubstructMatch(q_mol)
        matches_k = m_k.GetSubstructMatches(q_mol, uniquify=False)
        if not match_ref or not matches_k:
            continue

        best_theta: Optional[float] = None
        best_key: Optional[Tuple[float, float]] = None
        for match_k in matches_k[:24]:
            pts_ref: List[Tuple[float, float]] = []
            pts_k: List[Tuple[float, float]] = []
            for ix_r, ix_k in zip(match_ref, match_k):
                aid_r = idx_to_id_ref.get(ix_r)
                aid_k = idx_to_id_k.get(ix_k)
                if aid_r in asm_ref.nodes and aid_k in asm_k.nodes:
                    pts_ref.append((float(asm_ref.nodes[aid_r]["x"]), float(asm_ref.nodes[aid_r]["y"])))
                    pts_k.append((float(asm_k.nodes[aid_k]["x"]), float(asm_k.nodes[aid_k]["y"])))
            if len(pts_k) < 4:
                continue
            theta, rmsd = _best_2d_rotation_kabsch(pts_k, pts_ref)
            key = (round(rmsd, 4), abs(theta))
            if best_key is None or key < best_key:
                best_key = key
                best_theta = theta

        if best_theta is None or abs(best_theta) < 1e-3:
            continue
        if _min_nonbonded_clearance_bl(asm_k, bond_len) < 0.55:
            continue
        _rotate_assembled_molecule(asm_k, best_theta)
