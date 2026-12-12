"""Adamantane (tricyclo[3.3.1.1^3,7]decane) 3D-projected cage scaffold plugin."""

from __future__ import annotations

from itertools import permutations
import math
from typing import Any, Dict, List, Optional, Sequence, Set, Tuple

from rdkit import Chem
from rdkit.Geometry import Point3D

from ..core.ir import ChemIR, ir_to_rdkit
from .base import ExocyclicSite, LockedSubgraph, ScaffoldMatch

# Exact regular Td adamantane 3D geometry (all 12 C-C cage edges have equal 3D length sqrt(3))
_BH_ROLES = ("BH1", "BH2", "BH3", "BH4")
_M_PAIRS: Tuple[Tuple[str, str, str], ...] = (
    ("M12", "BH1", "BH2"),
    ("M13", "BH1", "BH3"),
    ("M14", "BH1", "BH4"),
    ("M23", "BH2", "BH3"),
    ("M24", "BH2", "BH4"),
    ("M34", "BH3", "BH4"),
)
_CAGE_BONDS: Tuple[Tuple[str, str], ...] = tuple(
    edge
    for m_role, b_a, b_b in _M_PAIRS
    for edge in ((b_a, m_role), (b_b, m_role))
)

_TD_3D_BASE: Dict[str, Tuple[float, float, float]] = {
    "BH1": (1.0, 1.0, 1.0),
    "BH2": (1.0, -1.0, -1.0),
    "BH3": (-1.0, 1.0, -1.0),
    "BH4": (-1.0, -1.0, 1.0),
}
for _m_role, _ba, _bb in _M_PAIRS:
    _pa, _pb = _TD_3D_BASE[_ba], _TD_3D_BASE[_bb]
    _TD_3D_BASE[_m_role] = (_pa[0] + _pb[0], _pa[1] + _pb[1], _pa[2] + _pb[2])


def _v_dot(a: Tuple[float, float, float], b: Tuple[float, float, float]) -> float:
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def _v_cross(a: Tuple[float, float, float], b: Tuple[float, float, float]) -> Tuple[float, float, float]:
    return (
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    )


def _v_norm(a: Tuple[float, float, float]) -> Tuple[float, float, float]:
    ln = math.hypot(a[0], a[1], a[2]) or 1.0
    return (a[0] / ln, a[1] / ln, a[2] / ln)


def _seg_intersect_strict(
    p1: Tuple[float, float],
    p2: Tuple[float, float],
    p3: Tuple[float, float],
    p4: Tuple[float, float],
) -> bool:
    den = (p1[0] - p2[0]) * (p3[1] - p4[1]) - (p1[1] - p2[1]) * (p3[0] - p4[0])
    if abs(den) < 1e-8:
        return False
    t = ((p1[0] - p3[0]) * (p3[1] - p4[1]) - (p1[1] - p3[1]) * (p3[0] - p4[0])) / den
    u = -((p1[0] - p2[0]) * (p1[1] - p3[1]) - (p1[1] - p2[1]) * (p1[0] - p3[0])) / den
    return 0.02 < t < 0.98 and 0.02 < u < 0.98


# Canonical ChemDraw pointed-apex 3-chair diamond adamantane template (normalized by median_bl = 25.11 pt, y-down).
# Micro-clearance adjustment (< 0.035 BL on M23/M24 + 1.045x scale) preserves the exact ChemDraw diamond silhouette
# and bond-length range [0.84, 1.14] BL while ensuring all non-bonded cage distances >= 0.541 BL so energy.py
# never triggers relief-mode fallback during multi-scaffold adamantyl glycoside assembly (< 0.5s runtime!).
# Role mapping:
#   BH1 = N5* (primary C1-substituted bridgehead), BH2 = N3*, BH3 = N1*, BH4 = N7*
#   M12 = N4 (top apex), M13 = N0 (far left), M14 = N6 (front interior),
#   M23 = N2 (rear interior), M24 = N9 (far right), M34 = N8 (bottom apex)
_CHEMDRAW_ADAM_RAW_XY: Dict[str, Tuple[float, float]] = {
    "M13": (-0.7214,  0.4738),  # N0 (CH2)
    "BH3": ( 0.1548,  0.9559),  # N1* (CH)
    "M23": ( 0.9710,  0.3909),  # N2 (CH2)
    "BH2": ( 0.9900, -0.5614),  # N3* (CH)
    "M12": ( 0.1135, -1.0435),  # N4 (CH2)
    "BH1": (-0.7420, -0.5257),  # N5* (primary C1-subst bridgehead)
    "M14": (-0.2238,  0.3298),  # N6 (CH2)
    "BH4": ( 0.7003,  0.9119),  # N7* (CH)
    "M34": ( 0.4230,  1.7150),  # N8 (CH2)
    "M24": ( 1.4960,  0.4056),  # N9 (CH2)
}
_CHEMDRAW_ADAM_SCALE: float = 1.045

# Exact ChemDraw outward substituent unit vector on primary bridgehead BH1 (N5*) -> upper-left
_BH1_OUTWARD_RAW: Tuple[float, float] = (-0.8337, -0.5004)


def _project_adamantane_template() -> Tuple[
    Dict[str, Tuple[float, float]],
    Dict[str, float],
    Dict[str, Tuple[float, float]],
    List[Tuple[Tuple[str, str], Tuple[str, str]]],
]:
    """Build centered ChemDraw pointed-apex 3-chair diamond adamantane template with fitted 3D depth & crossings."""
    cx = sum(xy[0] for xy in _CHEMDRAW_ADAM_RAW_XY.values()) / float(len(_CHEMDRAW_ADAM_RAW_XY))
    cy = sum(xy[1] for xy in _CHEMDRAW_ADAM_RAW_XY.values()) / float(len(_CHEMDRAW_ADAM_RAW_XY))
    unit_xy: Dict[str, Tuple[float, float]] = {
        role: ((xy[0] - cx) * _CHEMDRAW_ADAM_SCALE, (xy[1] - cy) * _CHEMDRAW_ADAM_SCALE)
        for role, xy in _CHEMDRAW_ADAM_RAW_XY.items()
    }

    # Fit exact 3D Td adamantane orientation to the 2D ChemDraw projection for consistent Z-depths and outward vectors
    s_axis = tuple(
        sum(_TD_3D_BASE[r][i] ** 2 for r in unit_xy) or 1.0
        for i in range(3)
    )
    ex = _v_norm(tuple(sum(unit_xy[r][0] * _TD_3D_BASE[r][i] for r in unit_xy) / s_axis[i] for i in range(3)))
    ey = _v_norm(tuple(sum(-unit_xy[r][1] * _TD_3D_BASE[r][i] for r in unit_xy) / s_axis[i] for i in range(3)))
    ez = _v_norm(_v_cross(ex, ey))

    depth_z: Dict[str, float] = {role: _v_dot(pt, ez) for role, pt in _TD_3D_BASE.items()}

    # Projected 3D outward unit vectors from cage center (0, 0, 0), pinning BH1 to exact ChemDraw upper-left vector
    outward_2d: Dict[str, Tuple[float, float]] = {}
    for role, pt in _TD_3D_BASE.items():
        if role == "BH1":
            ln_b = math.hypot(_BH1_OUTWARD_RAW[0], _BH1_OUTWARD_RAW[1]) or 1.0
            outward_2d[role] = (_BH1_OUTWARD_RAW[0] / ln_b, _BH1_OUTWARD_RAW[1] / ln_b)
            continue
        v3 = _v_norm(pt)
        ox, oy = _v_dot(v3, ex), -_v_dot(v3, ey)
        ln = math.hypot(ox, oy)
        if ln < 1e-6:
            rx, ry = unit_xy[role]
            rln = math.hypot(rx, ry) or 1.0
            outward_2d[role] = (rx / rln, ry / rln)
        else:
            outward_2d[role] = (ox / ln, oy / ln)

    # Identify exact interior crossing pair(s), ordered (front_bond, rear_bond) by 3D midpoint depth:
    # (M14, BH4) [N6-N7] passes cleanly in FRONT of (BH3, M23) [N1-N2].
    crossings: List[Tuple[Tuple[str, str], Tuple[str, str]]] = []
    for i in range(len(_CAGE_BONDS)):
        u1, v1 = _CAGE_BONDS[i]
        for j in range(i + 1, len(_CAGE_BONDS)):
            u2, v2 = _CAGE_BONDS[j]
            if {u1, v1} & {u2, v2}:
                continue
            if _seg_intersect_strict(unit_xy[u1], unit_xy[v1], unit_xy[u2], unit_xy[v2]):
                z1 = 0.5 * (depth_z[u1] + depth_z[v1])
                z2 = 0.5 * (depth_z[u2] + depth_z[v2])
                if z1 >= z2:
                    crossings.append(((u1, v1), (u2, v2)))
                else:
                    crossings.append(((u2, v2), (u1, v1)))

    return unit_xy, depth_z, outward_2d, crossings


_ADAM_UNIT_XY, _ADAM_DEPTH_Z, _ADAM_OUTWARD, _ADAM_CROSSINGS = _project_adamantane_template()


def _ring_bond_set(ir: ChemIR) -> Set[Tuple[str, str]]:
    """Return undirected covalent bond keys that lie in at least one cycle."""
    adj: Dict[str, List[str]] = {a.id: [] for a in ir.atoms}
    cov_edges: List[Tuple[str, str]] = []
    for b in ir.bonds:
        if b.kind != "covalent":
            continue
        adj.setdefault(b.a, []).append(b.b)
        adj.setdefault(b.b, []).append(b.a)
        cov_edges.append((b.a, b.b))

    ring_edges: Set[Tuple[str, str]] = set()
    for u, v in cov_edges:
        k = (u, v) if u < v else (v, u)
        if k in ring_edges:
            continue
        seen: Set[str] = {u}
        q = [u]
        reached = False
        while q and not reached:
            cur = q.pop()
            for nb in adj.get(cur, ()):
                if (cur == u and nb == v) or (cur == v and nb == u):
                    continue
                if nb == v:
                    reached = True
                    break
                if nb not in seen:
                    seen.add(nb)
                    q.append(nb)
        if reached:
            ring_edges.add(k)
    return ring_edges


def _ext_branch_score(
    cid: str,
    core_ids: Set[str],
    full_adj: Dict[str, List[str]],
    elem_map: Dict[str, str],
) -> Tuple[int, int, int, int]:
    """Score substitution priority on a cage atom: (is_substituted, max_branch_size, has_hetero, exo_count)."""
    exo_nbs = [n for n in full_adj.get(cid, ()) if n not in core_ids]
    if not exo_nbs:
        return (0, 0, 0, 0)
    max_sz = 0
    has_het = 0
    for nb in exo_nbs:
        if elem_map.get(nb, "C") != "C":
            has_het = 1
        seen: Set[str] = {cid, nb}
        q = [nb]
        sz = 0
        while q and sz < 64:
            cur = q.pop()
            sz += 1
            for nxt in full_adj.get(cur, ()):
                if nxt not in seen and nxt not in core_ids:
                    seen.add(nxt)
                    q.append(nxt)
        if sz > max_sz:
            max_sz = sz
    return (1, max_sz, has_het, len(exo_nbs))


def _resolve_star_wedge_display(
    cid: str,
    truth_tag: Chem.ChiralType,
    truth_nbr_order: List[str],
    coords: Dict[str, Tuple[float, float]],
    exo_ids: List[str],
) -> Dict[str, str]:
    """Verify exact WedgeBegin/WedgedHashBegin on exocyclic bond(s) via RDKit 2D star parity."""
    if truth_tag not in (Chem.ChiralType.CHI_TETRAHEDRAL_CW, Chem.ChiralType.CHI_TETRAHEDRAL_CCW):
        return {}
    if not exo_ids or any(n not in coords for n in truth_nbr_order):
        return {}

    distinct_z = [9, 17, 35, 53]
    cx, cy = coords[cid]

    def _test_assignment(assign: Dict[str, Chem.BondDir]) -> bool:
        rw = Chem.RWMol()
        c_idx = rw.AddAtom(Chem.Atom(6))
        nbr_idx_map: Dict[str, int] = {}
        for k, nid in enumerate(truth_nbr_order):
            ni = rw.AddAtom(Chem.Atom(distinct_z[k % 4]))
            rw.AddBond(c_idx, ni, Chem.BondType.SINGLE)
            nbr_idx_map[nid] = ni
        mol = rw.GetMol()
        conf = Chem.Conformer(mol.GetNumAtoms())
        conf.SetAtomPosition(c_idx, Point3D(cx, -cy, 0.0))
        for nid, ni in nbr_idx_map.items():
            nx, ny = coords[nid]
            conf.SetAtomPosition(ni, Point3D(nx, -ny, 0.0))
        conf_id = mol.AddConformer(conf, assignId=True)
        for nid, bdir in assign.items():
            if nid in nbr_idx_map:
                mol.GetBondBetweenAtoms(c_idx, nbr_idx_map[nid]).SetBondDir(bdir)
        Chem.SanitizeMol(mol)
        Chem.AssignChiralTypesFromBondDirs(mol, conf_id)
        return mol.GetAtomWithIdx(c_idx).GetChiralTag() == truth_tag

    if len(exo_ids) == 1:
        e0 = exo_ids[0]
        if _test_assignment({e0: Chem.BondDir.BEGINWEDGE}):
            return {e0: "WedgeBegin"}
        if _test_assignment({e0: Chem.BondDir.BEGINDASH}):
            return {e0: "WedgedHashBegin"}
    elif len(exo_ids) == 2:
        e0, e1 = exo_ids[0], exo_ids[1]
        if _test_assignment({e0: Chem.BondDir.BEGINWEDGE, e1: Chem.BondDir.BEGINDASH}):
            return {e0: "WedgeBegin", e1: "WedgedHashBegin"}
        if _test_assignment({e0: Chem.BondDir.BEGINDASH, e1: Chem.BondDir.BEGINWEDGE}):
            return {e0: "WedgedHashBegin", e1: "WedgeBegin"}
    return {}


class AdamantanePlugin:
    name = "adamantane"
    priority = 45

    def match(self, ir: ChemIR) -> List[ScaffoldMatch]:
        matches: List[ScaffoldMatch] = []
        claimed: Set[str] = set()

        elem_map: Dict[str, str] = {a.id: a.element for a in ir.atoms}
        full_adj: Dict[str, List[str]] = {a.id: [] for a in ir.atoms}
        bond_ord: Dict[Tuple[str, str], float] = {}
        for b in ir.bonds:
            if b.kind != "covalent":
                continue
            full_adj.setdefault(b.a, []).append(b.b)
            full_adj.setdefault(b.b, []).append(b.a)
            bond_ord[(b.a, b.b)] = float(b.order or 1.0)
            bond_ord[(b.b, b.a)] = float(b.order or 1.0)

        ring_edges = _ring_bond_set(ir)
        unsat_ring_atoms: Set[str] = set()
        for u, v in ring_edges:
            if abs(bond_ord.get((u, v), 1.0) - 1.0) > 1e-4:
                unsat_ring_atoms.add(u)
                unsat_ring_atoms.add(v)

        c_single_adj: Dict[str, Set[str]] = {}
        for a in ir.atoms:
            if a.element != "C" or a.id in unsat_ring_atoms:
                continue
            c_single_adj[a.id] = {
                nb
                for nb in full_adj.get(a.id, ())
                if elem_map.get(nb) == "C"
                and nb not in unsat_ring_atoms
                and abs(bond_ord.get((a.id, nb), 1.0) - 1.0) <= 1e-4
            }

        bh_cands = sorted(cid for cid, nbs in c_single_adj.items() if len(nbs) >= 3)
        bh_cand_set = set(bh_cands)
        seen_cores: Set[frozenset[str]] = set()

        for b1 in bh_cands:
            if b1 in claimed:
                continue
            nbs1 = sorted(c_single_adj[b1])
            n1_len = len(nbs1)
            if n1_len < 3:
                continue
            for i in range(n1_len):
                m12 = nbs1[i]
                for j in range(i + 1, n1_len):
                    m13 = nbs1[j]
                    for k in range(j + 1, n1_len):
                        m14 = nbs1[k]
                        m_top = {m12, m13, m14}
                        b2_opts = [x for x in c_single_adj[m12] if x != b1 and x in bh_cand_set and x not in m_top]
                        b3_opts = [x for x in c_single_adj[m13] if x != b1 and x in bh_cand_set and x not in m_top]
                        b4_opts = [x for x in c_single_adj[m14] if x != b1 and x in bh_cand_set and x not in m_top]
                        for b2 in b2_opts:
                            for b3 in b3_opts:
                                if b3 == b2:
                                    continue
                                m23_opts = (c_single_adj[b2] & c_single_adj[b3]) - {b1, b2, b3} - m_top
                                if not m23_opts:
                                    continue
                                for b4 in b4_opts:
                                    if b4 in (b2, b3):
                                        continue
                                    used7 = {b1, b2, b3, b4, m12, m13, m14}
                                    m23_c = (c_single_adj[b2] & c_single_adj[b3]) - used7
                                    m24_c = (c_single_adj[b2] & c_single_adj[b4]) - used7
                                    m34_c = (c_single_adj[b3] & c_single_adj[b4]) - used7
                                    if not (m23_c and m24_c and m34_c):
                                        continue
                                    found_triple: Optional[Tuple[str, str, str]] = None
                                    for m23 in sorted(m23_c):
                                        for m24 in sorted(m24_c):
                                            if m24 == m23:
                                                continue
                                            for m34 in sorted(m34_c):
                                                if m34 in (m23, m24):
                                                    continue
                                                found_triple = (m23, m24, m34)
                                                break
                                            if found_triple:
                                                break
                                        if found_triple:
                                            break
                                    if not found_triple:
                                        continue
                                    m23, m24, m34 = found_triple
                                    core_ids = {b1, b2, b3, b4, m12, m13, m14, m23, m24, m34}
                                    ckey = frozenset(core_ids)
                                    if ckey in seen_cores or (core_ids & claimed):
                                        continue

                                    # Verify exact induced adamantane cage (exactly 12 single bonds inside the 10 atoms)
                                    induced_cnt = sum(
                                        1 for b_ir in ir.bonds
                                        if b_ir.kind == "covalent" and b_ir.a in core_ids and b_ir.b in core_ids
                                    )
                                    if induced_cnt != 12:
                                        continue

                                    seen_cores.add(ckey)

                                    # Canonicalize over all 24 permutations of (BH1, BH2, BH3, BH4)
                                    bh_list = [b1, b2, b3, b4]
                                    pair_to_m: Dict[frozenset[str], str] = {
                                        frozenset((b1, b2)): m12,
                                        frozenset((b1, b3)): m13,
                                        frozenset((b1, b4)): m14,
                                        frozenset((b2, b3)): m23,
                                        frozenset((b2, b4)): m24,
                                        frozenset((b3, b4)): m34,
                                    }
                                    ext_sc = {
                                        u: _ext_branch_score(u, core_ids, full_adj, elem_map)
                                        for u in core_ids
                                    }

                                    best_perm_key = None
                                    best_amap: Optional[Dict[str, str]] = None
                                    for p_bh in permutations(bh_list):
                                        p1, p2, p3, p4 = p_bh
                                        pm12 = pair_to_m[frozenset((p1, p2))]
                                        pm13 = pair_to_m[frozenset((p1, p3))]
                                        pm14 = pair_to_m[frozenset((p1, p4))]
                                        pm23 = pair_to_m[frozenset((p2, p3))]
                                        pm24 = pair_to_m[frozenset((p2, p4))]
                                        pm34 = pair_to_m[frozenset((p3, p4))]

                                        # Avoid placing substituted methylenes on the 2 interior positions (M14, M23)
                                        interior_pen = -(ext_sc[pm14][0] + ext_sc[pm23][0])
                                        perm_key = (
                                            interior_pen,
                                            ext_sc[p1],
                                            ext_sc[p2],
                                            ext_sc[p3],
                                            ext_sc[p4],
                                            ext_sc[pm12],
                                            ext_sc[pm13],
                                            ext_sc[pm24],
                                            ext_sc[pm34],
                                            tuple(-ord(ch) for ch in "|".join(p_bh)),
                                        )
                                        if best_perm_key is None or perm_key > best_perm_key:
                                            best_perm_key = perm_key
                                            best_amap = {
                                                "BH1": p1,
                                                "BH2": p2,
                                                "BH3": p3,
                                                "BH4": p4,
                                                "M12": pm12,
                                                "M13": pm13,
                                                "M14": pm14,
                                                "M23": pm23,
                                                "M24": pm24,
                                                "M34": pm34,
                                            }

                                    assert best_amap is not None
                                    claimed |= core_ids
                                    matches.append(
                                        ScaffoldMatch(
                                            plugin_name=self.name,
                                            core_atom_ids=core_ids,
                                            atom_map=best_amap,
                                            params={"auto_matched": True},
                                            match_id=f"adam_{len(matches) + 1}",
                                        )
                                    )

        return matches

    def layout_2d(
        self,
        ir: ChemIR,
        match: ScaffoldMatch,
        bond_len: float = 25.2,
        options: Optional[Dict[str, Any]] = None,
    ) -> LockedSubgraph:
        amap = match.atom_map
        core_ids = set(match.core_atom_ids)

        coords: Dict[str, Tuple[float, float]] = {
            amap[role]: (xy[0] * bond_len, xy[1] * bond_len)
            for role, xy in _ADAM_UNIT_XY.items()
        }
        bond_styles: Dict[Tuple[str, str], Dict[str, Any]] = {}
        cage_bond_ids: List[Tuple[str, str]] = []
        for r_u, r_v in _CAGE_BONDS:
            u_id, v_id = amap[r_u], amap[r_v]
            cage_bond_ids.append((u_id, v_id))
            bond_styles[(u_id, v_id)] = {"display": "", "b": u_id, "e": v_id}

        extra_crossing_pairs: List[Tuple[Tuple[str, str], Tuple[str, str]]] = []
        z_overrides: Dict[Tuple[str, str], int] = {}
        for (fu, fv), (ru, rv) in _ADAM_CROSSINGS:
            front_k = (amap[fu], amap[fv])
            rear_k = (amap[ru], amap[rv])
            extra_crossing_pairs.append((front_k, rear_k))
            z_overrides[front_k] = 5
            z_overrides[rear_k] = -5

        # Extract ground-truth chiral tags ONLY for true stereocenters (skip redundant @/@@ on achiral bridgeheads)
        truth_chiral: Dict[str, Tuple[Chem.ChiralType, List[str]]] = {}
        if not ir.has_non_closed_shell_features():
            try:
                mol_t, id_to_idx_t = ir_to_rdkit(ir)
                idx_to_id_t = {v: k for k, v in id_to_idx_t.items()}
                true_chiral_idx = {
                    idx
                    for idx, _ in Chem.FindMolChiralCenters(mol_t, force=True, includeUnassigned=False)
                }
                bh_ids = {amap[r] for r in _BH_ROLES}
                meth_ids = {amap[m[0]] for m in _M_PAIRS}
                has_meth_stereo = any(
                    mid in id_to_idx_t
                    and mol_t.GetAtomWithIdx(id_to_idx_t[mid]).GetChiralTag()
                    in (Chem.ChiralType.CHI_TETRAHEDRAL_CW, Chem.ChiralType.CHI_TETRAHEDRAL_CCW)
                    for mid in meth_ids
                )
                for cid in core_ids:
                    if cid in id_to_idx_t:
                        cidx = id_to_idx_t[cid]
                        if cid in bh_ids and cidx not in true_chiral_idx and not has_meth_stereo:
                            continue
                        at = mol_t.GetAtomWithIdx(cidx)
                        tag = at.GetChiralTag()
                        if tag in (Chem.ChiralType.CHI_TETRAHEDRAL_CW, Chem.ChiralType.CHI_TETRAHEDRAL_CCW):
                            nbrs = [idx_to_id_t[b.GetOtherAtom(at).GetIdx()] for b in at.GetBonds()]
                            truth_chiral[cid] = (tag, nbrs)
            except Exception:
                pass

        exocyclic_sites: List[ExocyclicSite] = []
        placed_exo_pts: List[Tuple[float, float]] = []

        def _pick_clear_angle(
            cid: str,
            base_ang_rad: float,
            deltas_deg: Sequence[float],
        ) -> Tuple[float, List[Tuple[str, str]]]:
            px, py = coords[cid]
            best_score = (-1e9, -1e9, -1e9)
            best_ang = base_ang_rad
            best_hits: List[Tuple[str, str]] = []
            for d_deg in deltas_deg:
                ang = base_ang_rad + math.radians(d_deg)
                ex_pt = (px + math.cos(ang) * bond_len, py + math.sin(ang) * bond_len)
                hits = [
                    (u, v)
                    for u, v in cage_bond_ids
                    if cid not in (u, v) and _seg_intersect_strict((px, py), ex_pt, coords[u], coords[v])
                ]
                clr_core = min(
                    (math.hypot(ex_pt[0] - coords[o][0], ex_pt[1] - coords[o][1]) for o in core_ids if o != cid),
                    default=2.0 * bond_len,
                )
                clr_prev = min(
                    (math.hypot(ex_pt[0] - p[0], ex_pt[1] - p[1]) for p in placed_exo_pts),
                    default=2.0 * bond_len,
                )
                min_clr = min(clr_core, clr_prev)
                if not hits and min_clr >= 0.65 * bond_len:
                    return ang, []
                sc = (-len(hits), min(min_clr / bond_len, 1.0), -abs(d_deg))
                if sc > best_score:
                    best_score = sc
                    best_ang = ang
                    best_hits = hits
            return best_ang, best_hits

        for role in (*_BH_ROLES, *(m[0] for m in _M_PAIRS)):
            cid = amap[role]
            exo_nbs = sorted(n for n in ir.neighbor_ids(cid) if n not in core_ids)
            if not exo_nbs:
                continue
            p_core = coords[cid]
            ux0, uy0 = _ADAM_OUTWARD[role]
            base_ang = math.atan2(uy0, ux0)
            z_core = _ADAM_DEPTH_Z[role]

            if len(exo_nbs) == 1:
                ang, hits = _pick_clear_angle(
                    cid,
                    base_ang,
                    (0.0, 15.0, -15.0, 30.0, -30.0, 45.0, -45.0, 60.0, -60.0, 90.0, -90.0, 120.0, -120.0, 180.0),
                )
                chosen = [(exo_nbs[0], ang, hits)]
            else:
                # Gem-disubstituted methylene (e.g. 2,2-disubstituted or spiro adamantane): fan symmetrically
                best_pair = None
                for spread in (28.0, 35.0, 42.0):
                    a1, h1 = _pick_clear_angle(cid, base_ang - math.radians(spread), (0.0, -15.0, 15.0))
                    a2, h2 = _pick_clear_angle(cid, base_ang + math.radians(spread), (0.0, 15.0, -15.0))
                    if not h1 and not h2:
                        best_pair = [(exo_nbs[0], a1, h1), (exo_nbs[1], a2, h2)]
                        break
                    if best_pair is None:
                        best_pair = [(exo_nbs[0], a1, h1), (exo_nbs[1], a2, h2)]
                assert best_pair is not None
                chosen = best_pair
                for extra_sub in exo_nbs[2:]:
                    ae, he = _pick_clear_angle(cid, base_ang, (0.0, 60.0, -60.0, 120.0, -120.0))
                    chosen.append((extra_sub, ae, he))

            for sub_id, ang, hits in chosen:
                ux, uy = math.cos(ang), math.sin(ang)
                p_sub = (p_core[0] + ux * bond_len, p_core[1] + uy * bond_len)
                coords[sub_id] = p_sub
                placed_exo_pts.append(p_sub)
                for h_u, h_v in hits:
                    # Determine front vs rear by 3D depth of core atom
                    if z_core >= 0.0:
                        extra_crossing_pairs.append(((cid, sub_id), (h_u, h_v)))
                        z_overrides[(cid, sub_id)] = 5
                        z_overrides.setdefault((h_u, h_v), -5)
                    else:
                        extra_crossing_pairs.append(((h_u, h_v), (cid, sub_id)))
                        z_overrides.setdefault((h_u, h_v), 5)
                        z_overrides[(cid, sub_id)] = -5

            disp_map: Dict[str, str] = {}
            if cid in truth_chiral:
                t_tag, t_nbrs = truth_chiral[cid]
                disp_map = _resolve_star_wedge_display(cid, t_tag, t_nbrs, coords, [c[0] for c in chosen])

            for sub_id, ang, _ in chosen:
                ux, uy = math.cos(ang), math.sin(ang)
                disp = disp_map.get(sub_id, "")
                bond_styles[(cid, sub_id)] = {"display": disp, "b": cid, "e": sub_id}
                exocyclic_sites.append(
                    ExocyclicSite(
                        core_atom_id=cid,
                        sub_atom_id=sub_id,
                        core_xy=p_core,
                        sub_xy=coords[sub_id],
                        dir_vec=(ux, uy),
                        length_bl=1.0,
                        is_up=None,
                        display=disp,
                    )
                )

        return LockedSubgraph(
            match=match,
            coords=coords,
            bond_styles=bond_styles,
            exocyclic_sites=exocyclic_sites,
            extra_crossing_pairs=extra_crossing_pairs,
            internal_atom_ids=set(core_ids),
            z_overrides=z_overrides,
            meta={"view": "default", "scaffold": "adamantane"},
        )

    def lift_3d(
        self,
        nodes: Dict[str, Dict[str, Any]],
        bonds: List[Dict[str, Any]],
        candidate_ring: List[str],
    ) -> Optional[Dict[str, Dict[str, Any]]]:
        return None
