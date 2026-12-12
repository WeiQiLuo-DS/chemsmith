"""General native CDXML scene layouts (tables, catalytic cycles, composites) & mechanism/NMR annotations."""

from __future__ import annotations

import math
from typing import Any, Callable, Dict, List, Optional, Tuple

from ..core.ir import AtomIR, BondIR, ChemIR
from ..core.rich_text import (
    estimate_spans_bbox,
    estimate_spans_width_height,
    parse_atom_label,
    parse_rich_text,
    resolve_atom_label_layout,
)
from .models import AssembledMolecule


def _resolve_col(color_spec: Any, style: Dict[str, Any], default: int = 3) -> int:
    if isinstance(color_spec, int):
        return color_spec
    if isinstance(color_spec, str):
        cidx = style.get("color_indices", {}).get(color_spec)
        if cidx is not None:
            return int(cidx)
    return default


def translate_scene(scene: Any, dx: float, dy: float) -> None:
    """Shift an entire AssembledScene cleanly (molecules, arrows, curved centers, graphics, frames, dividers, captions)."""
    for mol in scene.molecules:
        mol.translate(dx, dy)
    for arr in scene.arrows:
        arr["tail"] = (arr["tail"][0] + dx, arr["tail"][1] + dy)
        arr["head"] = (arr["head"][0] + dx, arr["head"][1] + dy)
        if arr.get("center") is not None:
            arr["center"] = (arr["center"][0] + dx, arr["center"][1] + dy)
        if arr.get("major_end") is not None:
            arr["major_end"] = (arr["major_end"][0] + dx, arr["major_end"][1] + dy)
        if arr.get("minor_end") is not None:
            arr["minor_end"] = (arr["minor_end"][0] + dx, arr["minor_end"][1] + dy)
        if arr.get("slash_lines"):
            arr["slash_lines"] = [
                ((p1[0] + dx, p1[1] + dy), (p2[0] + dx, p2[1] + dy))
                for p1, p2 in arr["slash_lines"]
            ]
    for cap in scene.captions:
        cap["x"] += dx
        cap["y"] += dy
    for fr in scene.frames:
        fr["x0"] += dx
        fr["x1"] += dx
        fr["y0"] += dy
        fr["y1"] += dy
    for dv in scene.dividers:
        dv["p1"] = (dv["p1"][0] + dx, dv["p1"][1] + dy)
        dv["p2"] = (dv["p2"][0] + dx, dv["p2"][1] + dy)
    for gr in getattr(scene, "graphics", []):
        if "center" in gr:
            gr["center"] = (gr["center"][0] + dx, gr["center"][1] + dy)
        if "tip" in gr:
            gr["tip"] = (gr["tip"][0] + dx, gr["tip"][1] + dy)
        if "p1" in gr:
            gr["p1"] = (gr["p1"][0] + dx, gr["p1"][1] + dy)
        if "p2" in gr:
            gr["p2"] = (gr["p2"][0] + dx, gr["p2"][1] + dy)


def scene_bbox(scene: Any, style: Dict[str, Any], pad: float = 0.0) -> Tuple[float, float, float, float]:
    """Compute full bounding box of all molecules, arrows, graphics, frames, dividers, and captions."""
    label_size = float(style.get("label_size", 14.0))
    xs: List[float] = []
    ys: List[float] = []
    for m in scene.molecules:
        b = m.bbox(pad=8.0)
        xs.extend([b[0], b[2]])
        ys.extend([b[1], b[3]])
    for arr in scene.arrows:
        xs.extend([arr["tail"][0], arr["head"][0]])
        ys.extend([arr["tail"][1], arr["head"][1]])
        if arr.get("center") is not None and arr.get("major_end") is not None and arr.get("angular_size") is not None:
            cx, cy = arr["center"]
            mx, my = arr["major_end"]
            nx_a, ny_a = arr["minor_end"]
            ax, ay = mx - cx, my - cy
            bx, by = nx_a - cx, ny_a - cy
            det = ax * by - ay * bx
            if abs(det) > 1e-6:
                t0 = math.atan2((-(arr["tail"][0] - cx) * ay + (arr["tail"][1] - cy) * ax) / det, ((arr["tail"][0] - cx) * by - (arr["tail"][1] - cy) * bx) / det)
                t1 = math.atan2((-(arr["head"][0] - cx) * ay + (arr["head"][1] - cy) * ax) / det, ((arr["head"][0] - cx) * by - (arr["head"][1] - cy) * bx) / det)
                ang_val = float(arr["angular_size"])
                want_signed = math.radians(-ang_val if det > 0 else ang_val)
                d_pos = (t1 - t0) % (2.0 * math.pi)
                d_neg = d_pos - 2.0 * math.pi
                dt = d_pos if abs(d_pos - want_signed) <= abs(d_neg - want_signed) else d_neg
                for k_s in range(1, 8):
                    t_s = t0 + dt * (k_s / 8.0)
                    xs.append(cx + ax * math.cos(t_s) + bx * math.sin(t_s))
                    ys.append(cy + ay * math.cos(t_s) + by * math.sin(t_s))
        for p1, p2 in arr.get("slash_lines", []):
            xs.extend([p1[0], p2[0]])
            ys.extend([p1[1], p2[1]])
    for fr in scene.frames:
        xs.extend([fr["x0"], fr["x1"]])
        ys.extend([fr["y0"], fr["y1"]])
    for dv in scene.dividers:
        xs.extend([dv["p1"][0], dv["p2"][0]])
        ys.extend([dv["p1"][1], dv["p2"][1]])
    for gr in getattr(scene, "graphics", []):
        if "center" in gr:
            xs.append(gr["center"][0])
            ys.append(gr["center"][1])
        if "tip" in gr:
            xs.append(gr["tip"][0])
            ys.append(gr["tip"][1])
        if "p1" in gr and "p2" in gr:
            xs.extend([gr["p1"][0], gr["p2"][0]])
            ys.extend([gr["p1"][1], gr["p2"][1]])
    for cap in scene.captions:
        sz = float(cap.get("size", label_size))
        fc = int(cap.get("face", 0))
        cidx = int(cap.get("color_idx", 3))
        spans = parse_rich_text(
            cap["text"],
            default_color_idx=cidx,
            default_size=sz,
            default_face=fc,
            style=style,
        )
        cb = estimate_spans_bbox(spans, cap["x"], cap["y"], cap.get("justification", "Center"), sz)
        xs.extend([cb[0], cb[2]])
        ys.extend([cb[1], cb[3]])
    if not xs:
        return (0.0, 0.0, 100.0, 100.0)
    return (min(xs) - pad, min(ys) - pad, max(xs) + pad, max(ys) + pad)


def build_curved_arrow_spec(
    p0: Tuple[float, float],
    p1: Tuple[float, float],
    curvature: float = -0.28,
    *,
    color_idx: int = 3,
    double_headed: bool = False,
    head_type: str = "Full",
    arrow_style: str = "Solid",
    line_type: str = "",
    line_width: Optional[float] = None,
    head_size: int = 1000,
) -> Tuple[Dict[str, Any], Tuple[float, float], Tuple[float, float]]:
    """Build curved <arrow> parameters (Center3D/MajorAxisEnd3D/MinorAxisEnd3D/AngularSize) + apex & normal."""
    dx = p1[0] - p0[0]
    dy = p1[1] - p0[1]
    chord = math.hypot(dx, dy) or 1.0
    ux, uy = dx / chord, dy / chord
    # Outward screen-left normal: for left->right (1, 0), (ux, uy) gives nx=0, ny=-1 (upward arch for curvature > 0)
    nx, ny = uy, -ux
    mx = 0.5 * (p0[0] + p1[0])
    my = 0.5 * (p0[1] + p1[1])
    h = curvature * chord
    apex = (mx + h * nx, my + h * ny)
    out_dir = (nx if h >= 0 else -nx, ny if h >= 0 else -ny)

    if abs(h) < 0.5:
        arr = {
            "tail": p0,
            "head": p1,
            "color_idx": color_idx,
            "head_type": head_type,
            "tail_type": head_type if double_headed else "",
            "arrow_style": arrow_style,
            "line_type": line_type,
            "line_width": line_width,
            "head_size": head_size,
        }
        return arr, apex, out_dir

    r = ((0.5 * chord) ** 2 + h ** 2) / (2.0 * abs(h))
    sgn_h = 1.0 if h > 0 else -1.0
    cx = mx + (h - sgn_h * r) * nx
    cy = my + (h - sgn_h * r) * ny
    theta_half = math.atan2(0.5 * chord, max(1e-6, r - abs(h)))
    sweep_deg = 2.0 * math.degrees(theta_half)
    # Screen y-down cross product: > 0 means p0->p1 sweeps clockwise -> ChemDraw negative AngularSize
    cr = (p0[0] - cx) * (p1[1] - cy) - (p0[1] - cy) * (p1[0] - cx)
    ang_size = -sweep_deg if cr > 0 else sweep_deg
    arr = {
        "tail": p0,
        "head": p1,
        "center": (cx, cy),
        "major_end": (cx + r, cy),
        "minor_end": (cx, cy + r),
        "angular_size": round(ang_size, 2),
        "color_idx": color_idx,
        "head_type": head_type,
        "tail_type": head_type if double_headed else "",
        "arrow_style": arrow_style,
        "line_type": line_type,
        "line_width": line_width,
        "head_size": head_size,
    }
    return arr, apex, out_dir


def make_no_go_slashes(
    tail: Tuple[float, float],
    head: Tuple[float, float],
    size: float = 6.5,
) -> List[Tuple[Tuple[float, float], Tuple[float, float]]]:
    """Return two crossed 'X' line segments centered on an arrow midpoint in its local (ux, uy)/(nx, ny) frame."""
    # Cap cross half-height cleanly (~6.5-7.2 pt) so it remains crisp without crowding reagent labels.
    sz = max(4.0, min(7.2, float(size)))
    mx = 0.5 * (tail[0] + head[0])
    my = 0.5 * (tail[1] + head[1])
    dx, dy = head[0] - tail[0], head[1] - tail[1]
    L = math.hypot(dx, dy)
    if L > 1e-6:
        ux, uy = dx / L, dy / L
    else:
        ux, uy = 1.0, 0.0
    nx, ny = -uy, ux
    return [
        ((mx - sz * ux - sz * nx, my - sz * uy - sz * ny), (mx + sz * ux + sz * nx, my + sz * uy + sz * ny)),
        ((mx - sz * ux + sz * nx, my - sz * uy + sz * ny), (mx + sz * ux - sz * nx, my + sz * uy - sz * ny)),
    ]


def ensure_failed_arrow_label_clearance(
    scene: Any,
    style: Optional[Dict[str, Any]] = None,
    *,
    min_above_gap_pt: float = 9.5,
    min_below_gap_pt: float = 6.5,
) -> None:
    """Ensure captions above/below failed-reaction arrows stay cleanly clear of the X cross strokes (idempotent)."""
    arrows = getattr(scene, "arrows", None) or []
    captions = getattr(scene, "captions", None) or []
    if not arrows or not captions:
        return
    st = style if style is not None else (getattr(scene, "style", None) or {})
    label_size = float(st.get("label_size", 14.0))

    failed_boxes: List[Tuple[float, float, float, float, float]] = []  # (x0, y0, x1, y1, mid_y)
    for arr in arrows:
        slashes = list(arr.get("slash_lines") or [])
        nogo_v = str(arr.get("no_go") or "").strip().lower()
        if not slashes and nogo_v == "cross":
            slashes = make_no_go_slashes(arr["tail"], arr["head"])
        if not slashes:
            continue
        xs_s = [pt[0] for seg in slashes for pt in seg]
        ys_s = [pt[1] for seg in slashes for pt in seg]
        if not xs_s:
            continue
        # Account for 1.6 pt stroke half-width
        stroke_half = 0.85
        tx, ty = arr["tail"]
        hx, hy = arr["head"]
        x_lo = min(min(xs_s) - 6.0, min(tx, hx))
        x_hi = max(max(xs_s) + 6.0, max(tx, hx))
        y_top = min(ys_s) - stroke_half
        y_bot = max(ys_s) + stroke_half
        mid_y = 0.5 * (y_top + y_bot)
        failed_boxes.append((x_lo, y_top, x_hi, y_bot, mid_y))

    if not failed_boxes:
        return

    for cap in captions:
        txt = cap.get("text")
        if not txt:
            continue
        csz = float(cap.get("size", label_size))
        cface = int(cap.get("face", 0))
        ccol = int(cap.get("color_idx", 3))
        just = str(cap.get("justification", "Center"))
        spans = parse_rich_text(txt, default_color_idx=ccol, default_size=csz, default_face=cface, style=st)
        cx0, cy0, cx1, cy1 = estimate_spans_bbox(spans, float(cap["x"]), float(cap["y"]), just, csz)
        # Account for subscript descenders (e.g. "+ H2O") extending slightly below standard alphabetic bbox
        has_sub = any(int(sp.get("face", 0)) & 32 for sp in spans)
        eff_cy1 = cy1 + (0.14 * csz if has_sub else 0.0)
        cap_mid_y = 0.5 * (cy0 + eff_cy1)
        for fx0, fy_top, fx1, fy_bot, fmid_y in failed_boxes:
            if cx1 < fx0 or cx0 > fx1:
                continue
            if abs(cap_mid_y - fmid_y) > 48.0:
                continue
            if cap_mid_y < fmid_y:
                gap = fy_top - eff_cy1
                if gap < min_above_gap_pt:
                    shift_up = min_above_gap_pt - gap
                    cap["y"] = float(cap["y"]) - shift_up
                    cy0 -= shift_up
                    eff_cy1 -= shift_up
                    cap_mid_y -= shift_up
            else:
                gap = cy0 - fy_bot
                if gap < min_below_gap_pt:
                    shift_dn = min_below_gap_pt - gap
                    cap["y"] = float(cap["y"]) + shift_dn
                    cy0 += shift_dn
                    eff_cy1 += shift_dn
                    cap_mid_y += shift_dn


def _find_bond_pair(mol: Any, bond_spec: Any) -> Optional[Tuple[str, str]]:
    """Resolve an explicit [u, v] atom pair or semantic 'triple' / 'double' / 'carbonyl' bond on an AssembledMolecule."""
    if isinstance(bond_spec, (list, tuple)) and len(bond_spec) == 2:
        u, v = str(bond_spec[0]), str(bond_spec[1])
        if u in mol.nodes and v in mol.nodes:
            return (u, v)
        return None
    if isinstance(bond_spec, str):
        kind_b = bond_spec.lower()
        for bd in mol.bonds:
            u, v = bd["b"], bd["e"]
            if u not in mol.nodes or v not in mol.nodes:
                continue
            ord_v = float(bd.get("order", 1.0))
            if kind_b == "triple" and ord_v >= 2.5:
                return (u, v)
            if kind_b == "double" and 1.8 <= ord_v <= 2.2:
                return (u, v)
            if kind_b == "carbonyl" and ord_v >= 1.8:
                els = {mol.nodes[u].get("element"), mol.nodes[v].get("element")}
                if els == {6, 8}:
                    return (u, v)
    return None


def _find_atom_id(mol: Any, atom_key: str) -> Optional[str]:
    """Resolve an explicit atom ID, scaffold role (C1..C6, O4, O5), or unique suffix inside an AssembledMolecule."""
    if not atom_key:
        return None
    if atom_key in mol.nodes:
        return atom_key
    if atom_key in ("anomeric", "quaternary_anomeric", "C1", "C2", "C3", "C4", "C5", "C6", "O4", "O5"):
        role_want = "C1" if atom_key in ("anomeric", "quaternary_anomeric") else atom_key
        for mt in getattr(mol.ir, "motifs", []):
            tid = mt.atom_map.get(role_want)
            if tid and tid in mol.nodes:
                return tid
        if atom_key == "anomeric":
            for k, nd in mol.nodes.items():
                if nd.get("charge", 0) > 0:
                    return k
        from ..scaffolds import default_scaffold_registry
        for _, sm in default_scaffold_registry().match_all(mol.ir):
            tid = sm.atom_map.get(role_want)
            if tid and tid in mol.nodes:
                return tid
    for k in mol.nodes:
        if k == atom_key or k.endswith(f"_{atom_key}") or k.endswith(f".{atom_key}"):
            return k
    return None


def attach_markush_pg_crossing(
    mol: AssembledMolecule,
    style: Dict[str, Any],
    *,
    label: str = "(OR)n",
    bond: Tuple[str, str] = ("C4", "C3"),
    length_bl: float = 1.25,
    color_idx: int = 3,
    side: str = "left",
    dy_bl: float = 0.0,
    tag: str = "0",
) -> Optional[AssembledMolecule]:
    """Build a separate crossing Markush protecting-group fragment across a ring bond (e.g. C4-C3) with bidirectional CrossingBonds."""
    u_id = _find_atom_id(mol, str(bond[0]))
    v_id = _find_atom_id(mol, str(bond[1]))
    if not u_id or not v_id or u_id not in mol.nodes or v_id not in mol.nodes:
        return None
    target_bd = None
    for bd in mol.bonds:
        if {bd["b"], bd["e"]} == {u_id, v_id}:
            target_bd = bd
            break
    if target_bd is None:
        return None

    bond_len = float(style.get("bond_length", 25.2))
    seg_len = max(0.72, min(1.30, float(length_bl))) * bond_len
    nu, nv = mol.nodes[u_id], mol.nodes[v_id]
    mx = 0.5 * (float(nu["x"]) + float(nv["x"]))
    my = 0.5 * (float(nu["y"]) + float(nv["y"])) + float(dy_bl) * bond_len

    if str(side).lower() == "right":
        out_x = mx + 0.62 * seg_len
        in_x = mx - 0.38 * seg_len
    else:
        out_x = mx - 0.62 * seg_len
        in_x = mx + 0.38 * seg_len

    out_id = f"mpg_{tag}_out"
    in_id = f"mpg_{tag}_in"
    target_key = tuple(sorted((u_id, v_id)))
    mpg_key = tuple(sorted((out_id, in_id)))
    ck_t = list(target_bd.get("crosses_keys", []))
    if mpg_key not in ck_t:
        ck_t.append(mpg_key)
    target_bd["crosses_keys"] = ck_t

    ir_stub = ChemIR(
        atoms=[AtomIR(out_id, "*", label=label), AtomIR(in_id, "C")],
        bonds=[BondIR(f"b_mpg_{tag}", out_id, in_id)],
    )
    nodes_m = {
        out_id: {
            "id": out_id,
            "element": 0,
            "charge": 0,
            "radical": 0,
            "isotope": 0,
            "x": out_x,
            "y": my,
            "node_type": "GenericNickname",
            "custom_text": label,
            "color_idx": int(color_idx),
        },
        in_id: {
            "id": in_id,
            "element": 6,
            "charge": 0,
            "radical": 0,
            "isotope": 0,
            "x": in_x,
            "y": my,
            "node_type": "Element",
            "suppress_label": True,
            "color_idx": int(color_idx),
        },
    }
    bonds_m = [
        {
            "id": f"b_mpg_{tag}",
            "b": out_id,
            "e": in_id,
            "order": 1.0,
            "kind": "covalent",
            "display": "",
            "color_idx": int(color_idx),
            "z_boost": 20,
            "crosses_keys": [target_key],
        }
    ]
    return AssembledMolecule(ir=ir_stub, nodes=nodes_m, bonds=bonds_m)


def _preattach_markush_pg(
    asms: List[AssembledMolecule],
    annotations: List[Dict[str, Any]],
    style: Dict[str, Any],
) -> None:
    """Attach markush_pg crossing fragments into parent affiliated_assemblies before scene layout."""
    if not annotations or not asms:
        return
    for ann in annotations:
        if ann.get("kind") != "markush_pg":
            continue
        mi = int(ann.get("mol", 0))
        if not (0 <= mi < len(asms)):
            continue
        mol = asms[mi]
        bond_spec = tuple(ann.get("bond", ("C4", "C3")))
        mpg_asm = attach_markush_pg_crossing(
            mol,
            style,
            label=str(ann.get("label", "(OR)n")),
            bond=(str(bond_spec[0]), str(bond_spec[1])) if len(bond_spec) >= 2 else ("C4", "C3"),
            length_bl=float(ann.get("length_bl", 1.25)),
            color_idx=_resolve_col(ann.get("color", "fg"), style, default=3),
            side=str(ann.get("side", "left")),
            dy_bl=float(ann.get("dy_bl", 0.0)),
            tag=f"{mi}_{len(mol.affiliated_assemblies)}",
        )
        if mpg_asm is not None:
            mol.affiliated_assemblies.append(mpg_asm)


def _resolve_anchor_point(
    ref: Any,
    asms: List[Any],
    bond_len: float,
) -> Tuple[float, float]:
    """Resolve an annotation point: explicit (x, y), {mol, atom, dx_bl, dy_bl}, or {mol, bond, ...}."""
    if isinstance(ref, (list, tuple)) and len(ref) >= 2:
        return (float(ref[0]), float(ref[1]))
    if isinstance(ref, dict):
        mi = int(ref.get("mol", 0))
        dx = float(ref.get("dx_bl", 0.0)) * bond_len
        dy = float(ref.get("dy_bl", 0.0)) * bond_len
        if 0 <= mi < len(asms):
            mol = asms[mi]
            if "bond" in ref:
                bp = _find_bond_pair(mol, ref["bond"])
                if bp is not None:
                    nu, nv = mol.nodes[bp[0]], mol.nodes[bp[1]]
                    mx = 0.5 * (nu["x"] + nv["x"])
                    my = 0.5 * (nu["y"] + nv["y"])
                    n_off = float(ref.get("normal_bl", 0.0)) * bond_len
                    if abs(n_off) > 1e-6:
                        vx, vy = nv["x"] - nu["x"], nv["y"] - nu["y"]
                        ln = math.hypot(vx, vy) or 1.0
                        mx += (-vy / ln) * n_off
                        my += (vx / ln) * n_off
                    return (mx + dx, my + dy)
            aid = ref.get("atom")
            if aid == "carbonyl_o":
                bp = _find_bond_pair(mol, "carbonyl")
                if bp is not None:
                    o_id = bp[0] if mol.nodes[bp[0]].get("element") == 8 else bp[1]
                    return (mol.nodes[o_id]["x"] + dx, mol.nodes[o_id]["y"] + dy)
            if aid:
                resolved_aid = _find_atom_id(mol, str(aid))
                if resolved_aid and resolved_aid in mol.nodes:
                    nd = mol.nodes[resolved_aid]
                    return (nd["x"] + dx, nd["y"] + dy)
            b = mol.bbox(pad=0.0)
            edge = ref.get("anchor", "center")
            ax = 0.5 * (b[0] + b[2])
            ay = 0.5 * (b[1] + b[3])
            if "left" in edge:
                ax = b[0]
            elif "right" in edge:
                ax = b[2]
            if "top" in edge:
                ay = b[1]
            elif "bottom" in edge:
                ay = b[3]
            return (ax + dx, ay + dy)
    return (0.0, 0.0)


def _mol_visual_bbox(mol: Any, pad: float, label_size: float) -> Tuple[float, float, float, float]:
    """Compute molecule bbox expanded to cover protruding terminal heteroatom/custom labels, radicals, and circled charges."""
    bx0, by0, bx1, by1 = mol.bbox(pad=0.0)
    nbrs_x: Dict[Any, List[float]] = {}
    nbrs_ang: Dict[Any, List[float]] = {}
    bo_sum: Dict[Any, float] = {}
    for bd in getattr(mol, "bonds", []):
        u, v = bd["b"], bd["e"]
        ord_v = float(bd.get("order", 1.0))
        if u in mol.nodes and v in mol.nodes:
            nu, nv = mol.nodes[u], mol.nodes[v]
            nbrs_x.setdefault(u, []).append(float(nv["x"]))
            nbrs_x.setdefault(v, []).append(float(nu["x"]))
            nbrs_ang.setdefault(u, []).append(math.atan2(nv["y"] - nu["y"], nv["x"] - nu["x"]))
            nbrs_ang.setdefault(v, []).append(math.atan2(nu["y"] - nv["y"], nu["x"] - nv["x"]))
        bo_sum[u] = bo_sum.get(u, 0.0) + ord_v
        bo_sum[v] = bo_sum.get(v, 0.0) + ord_v

    def_val = {5: 3, 7: 3, 8: 2, 9: 1, 14: 4, 15: 3, 16: 2, 17: 1, 35: 1, 53: 1}
    for nid, nd in getattr(mol, "nodes", {}).items():
        x, y = float(nd["x"]), float(nd["y"])
        for dx_c, dy_c, rad_pt in nd.get("_circled_charges", ()):
            rc = float(rad_pt)
            bx0 = min(bx0, x + float(dx_c) - rc)
            bx1 = max(bx1, x + float(dx_c) + rc)
            by0 = min(by0, y + float(dy_c) - rc)
            by1 = max(by1, y + float(dy_c) + rc)

        rad_v = int(nd.get("radical", 0) or 0)
        if rad_v >= 1 and nd.get("node_type") != "Fragment":
            n_angs = nbrs_ang.get(nid, [])
            if not n_angs:
                open_ang = -math.pi * 0.25
            elif len(n_angs) == 1:
                open_ang = n_angs[0] + math.pi
            else:
                s_angs = sorted(n_angs)
                best_gap = -1.0
                open_ang = 0.0
                for idx_a in range(len(s_angs)):
                    a_curr = s_angs[idx_a]
                    a_next = s_angs[(idx_a + 1) % len(s_angs)] + (2.0 * math.pi if idx_a + 1 == len(s_angs) else 0.0)
                    if (a_next - a_curr) > best_gap:
                        best_gap = a_next - a_curr
                        open_ang = a_curr + 0.5 * best_gap
            has_lbl_r = bool(nd.get("custom_text") or nd.get("explicit_label") or int(nd.get("element", 6)) != 6)
            dot_dist = (0.52 if has_lbl_r else 0.34) * 25.2
            rx_d = x + dot_dist * math.cos(open_ang)
            ry_d = y + dot_dist * math.sin(open_ang)
            rad_pad = 0.35 * label_size + (2.1 if rad_v >= 2 else 0.0)
            bx0 = min(bx0, rx_d - rad_pad)
            bx1 = max(bx1, rx_d + rad_pad)
            by0 = min(by0, ry_d - rad_pad, y - 0.35 * label_size)
            by1 = max(by1, ry_d + rad_pad, y + 0.35 * label_size)

        if nd.get("fragment_data") or nd.get("suppress_label"):
            continue
        el = int(nd.get("element", 6))
        shown_lbl = nd.get("custom_text") or nd.get("explicit_label")
        if shown_lbl:
            disp_lbl, just, tx, _ = resolve_atom_label_layout(
                nd, nbrs_x.get(nid, []), bond_len=25.2, label_size=label_size
            )
            tw = estimate_spans_width_height(parse_atom_label(disp_lbl, default_size=label_size), default_size=label_size)[0]
            if just == "Right":
                bx0 = min(bx0, tx - tw)
                bx1 = max(bx1, tx)
            else:
                bx0 = min(bx0, tx)
                bx1 = max(bx1, tx + tw)
            by0 = min(by0, y - 0.62 * label_size)
            by1 = max(by1, y + 0.55 * label_size)
        elif el not in (0, 6):
            atom_hw = 0.48 * label_size
            val = def_val.get(el, 0)
            chg = int(nd.get("charge", 0))
            rad = int(nd.get("radical", 0))
            imp_h = max(0, int(round(val + chg - bo_sum.get(nid, 0.0) - rad))) if val else 0
            if imp_h >= 1:
                h_ext = (0.80 if imp_h == 1 else 1.25) * label_size
                nx_list = nbrs_x.get(nid, [])
                if nx_list and (sum(nx_list) / len(nx_list)) > x + 1.5:
                    bx0 = min(bx0, x - atom_hw - h_ext)
                    bx1 = max(bx1, x + atom_hw)
                else:
                    bx0 = min(bx0, x - atom_hw)
                    bx1 = max(bx1, x + atom_hw + h_ext)
            else:
                bx0 = min(bx0, x - atom_hw)
                bx1 = max(bx1, x + atom_hw)
            by0 = min(by0, y - 0.62 * label_size)
            by1 = max(by1, y + 0.55 * label_size)

    for child in getattr(mol, "affiliated_assemblies", ()):
        cx0, cy0, cx1, cy1 = _mol_visual_bbox(child, 0.0, label_size)
        bx0 = min(bx0, cx0)
        by0 = min(by0, cy0)
        bx1 = max(bx1, cx1)
        by1 = max(by1, cy1)
    return (bx0 - pad, by0 - pad, bx1 + pad, by1 + pad)


def apply_annotations(
    scene: Any,
    annotations: List[Dict[str, Any]],
    style: Dict[str, Any],
    bond_len: float,
    label_size: float,
) -> None:
    """Resolve orbital_2p, noesy, curved_arrow, steric_shield, and bracket annotations onto AssembledScene."""
    if not annotations:
        return
    asms = scene.molecules
    # Pre-register circled_charge extents on target nodes so bracket/pair_bracket always enclose them cleanly
    for ann in annotations:
        if ann.get("kind") == "circled_charge":
            mi = int(ann.get("mol", 0))
            if 0 <= mi < len(asms):
                mol = asms[mi]
                aid = _find_atom_id(mol, str(ann.get("atom", "O5")))
                if aid and aid in mol.nodes:
                    nd = mol.nodes[aid]
                    dx_c = float(ann.get("dx_bl", 0.45)) * bond_len
                    dy_c = float(ann.get("dy_bl", -0.45)) * bond_len
                    rad_pt = float(ann.get("radius", 10.5))
                    cc_list = nd.setdefault("_circled_charges", [])
                    entry_cc = (dx_c, dy_c, rad_pt)
                    if entry_cc not in cc_list:
                        cc_list.append(entry_cc)
    for ann in annotations:
        kind = ann.get("kind", "")
        col_i = _resolve_col(ann.get("color", "accent_blue"), style, default=4)

        if kind == "orbital_2p":
            if "center" in ann:
                cx, cy = _resolve_anchor_point(ann["center"], asms, bond_len)
            else:
                cx, cy = _resolve_anchor_point(
                    {"mol": ann.get("mol", 0), "atom": ann.get("atom"), "dx_bl": ann.get("dx_bl", 0.0), "dy_bl": ann.get("dy_bl", 0.0)},
                    asms,
                    bond_len,
                )
            ang = math.radians(float(ann.get("angle_deg", -90.0)))
            lobe_len = float(ann.get("lobe_len_bl", 1.15)) * bond_len
            tip1 = (cx + lobe_len * math.cos(ang), cy + lobe_len * math.sin(ang))
            tip2 = (cx - lobe_len * math.cos(ang), cy - lobe_len * math.sin(ang))
            top_type = ann.get("top_phase", "pFilled")
            bot_type = ann.get("bottom_phase", "lobe")
            scene.graphics.append({
                "kind": "orbital_lobe",
                "orbital_type": top_type,
                "center": (cx, cy),
                "tip": tip1,
                "color_idx": col_i,
                "line_width": float(ann.get("line_width", 1.2)),
            })
            scene.graphics.append({
                "kind": "orbital_lobe",
                "orbital_type": bot_type,
                "center": (cx, cy),
                "tip": tip2,
                "color_idx": col_i,
                "line_width": float(ann.get("line_width", 1.2)),
            })
            if ann.get("label"):
                loff = float(ann.get("label_offset_bl", 0.45)) * bond_len
                lx = cx + (lobe_len + loff) * math.cos(ang) + float(ann.get("label_dx_bl", 0.0)) * bond_len
                ly = cy + (lobe_len + loff) * math.sin(ang) + float(ann.get("label_dy_bl", 0.0)) * bond_len
                scene.captions.append({
                    "text": ann["label"],
                    "x": lx,
                    "y": ly,
                    "justification": "Center",
                    "color_idx": col_i,
                    "size": float(ann.get("label_size", label_size - 1.5)),
                })

        elif kind in ("noesy", "curved_arrow"):
            p0_raw = _resolve_anchor_point(ann.get("from"), asms, bond_len)
            p1_raw = _resolve_anchor_point(ann.get("to"), asms, bond_len)
            dx, dy = p1_raw[0] - p0_raw[0], p1_raw[1] - p0_raw[1]
            dist = math.hypot(dx, dy) or 1.0
            trim = float(ann.get("trim_bl", 0.34 if kind == "noesy" else 0.25)) * bond_len
            if dist > 2.4 * trim:
                ux, uy = dx / dist, dy / dist
                p0 = (p0_raw[0] + ux * trim, p0_raw[1] + uy * trim)
                p1 = (p1_raw[0] - ux * trim, p1_raw[1] - uy * trim)
            else:
                p0, p1 = p0_raw, p1_raw
            curv = float(ann.get("curvature", -0.32 if kind == "noesy" else 0.30))
            is_double = bool(ann.get("double_headed", kind == "noesy"))
            default_col = _resolve_col(ann.get("color", "accent_rose" if kind == "noesy" else "accent_blue"), style, default=8)
            arr, apex, out_dir = build_curved_arrow_spec(
                p0,
                p1,
                curvature=curv,
                color_idx=default_col,
                double_headed=is_double,
                line_type="Dashed" if ann.get("dashed") else "",
                line_width=float(ann.get("line_width", 1.35)),
                head_size=int(ann.get("head_size", 850)),
            )
            scene.arrows.append(arr)
            if ann.get("label"):
                ldist = float(ann.get("label_offset_bl", 0.55)) * bond_len
                lx = apex[0] + out_dir[0] * ldist + float(ann.get("label_dx_bl", 0.0)) * bond_len
                ly = apex[1] + out_dir[1] * ldist + float(ann.get("label_dy_bl", 0.0)) * bond_len + (0.45 * label_size if out_dir[1] >= 0 else -0.15 * label_size)
                scene.captions.append({
                    "text": ann["label"],
                    "x": lx,
                    "y": ly,
                    "justification": ann.get("label_just", "Center"),
                    "color_idx": default_col,
                    "size": float(ann.get("label_size", max(11.0, label_size - 2.0))),
                })

        elif kind == "steric_shield":
            col_s = _resolve_col(ann.get("color", "optimal_red"), style, default=19)
            p1 = _resolve_anchor_point(ann.get("p1"), asms, bond_len)
            p2 = _resolve_anchor_point(ann.get("p2"), asms, bond_len)
            chord = math.hypot(p2[0] - p1[0], p2[1] - p1[1]) or 1.0
            ux, uy = (p2[0] - p1[0]) / chord, (p2[1] - p1[1]) / chord
            nx, ny = uy, -ux
            curv = float(ann.get("curvature", 0.26))
            bulge = curv * chord
            ctrl = (0.5 * (p1[0] + p2[0]) + nx * bulge, 0.5 * (p1[1] + p2[1]) + ny * bulge)
            n_seg = int(ann.get("segments", 14))
            pts: List[Tuple[float, float]] = []
            for k in range(n_seg + 1):
                t = k / float(n_seg)
                a = (1.0 - t) ** 2
                b = 2.0 * (1.0 - t) * t
                c = t * t
                pts.append((a * p1[0] + b * ctrl[0] + c * p2[0], a * p1[1] + b * ctrl[1] + c * p2[1]))
            dashed = bool(ann.get("dashed", True))
            lw = float(ann.get("line_width", 1.8))
            for k in range(n_seg):
                if dashed and (k % 2 == 1):
                    continue
                scene.dividers.append({
                    "p1": pts[k],
                    "p2": pts[k + 1],
                    "color_idx": col_s,
                    "line_width": lw,
                })
            if ann.get("hash_ticks", True):
                out_sign = 1.0 if curv >= 0 else -1.0
                tick_len = float(ann.get("tick_len_pt", 5.5))
                for k in range(1, n_seg, 2):
                    tx = pts[k][0]
                    ty = pts[k][1]
                    tx2, ty2 = pts[min(n_seg, k + 1)]
                    tx0, ty0 = pts[max(0, k - 1)]
                    tl = math.hypot(tx2 - tx0, ty2 - ty0) or 1.0
                    tnx, tny = (ty2 - ty0) / tl * out_sign, -(tx2 - tx0) / tl * out_sign
                    scene.dividers.append({
                        "p1": (tx, ty),
                        "p2": (tx + tnx * tick_len, ty + tny * tick_len),
                        "color_idx": col_s,
                        "line_width": 1.2,
                    })
            if ann.get("label"):
                apex = (0.5 * (p1[0] + p2[0]) + nx * 0.55 * bulge, 0.5 * (p1[1] + p2[1]) + ny * 0.55 * bulge)
                out_sign = 1.0 if curv >= 0 else -1.0
                off = float(ann.get("label_offset_bl", 0.55)) * bond_len
                lx = apex[0] + nx * out_sign * off + float(ann.get("label_dx_bl", 0.0)) * bond_len
                ly = apex[1] + ny * out_sign * off + float(ann.get("label_dy_bl", 0.0)) * bond_len + 0.3 * label_size
                scene.captions.append({
                    "text": ann["label"],
                    "x": lx,
                    "y": ly,
                    "justification": "Center",
                    "color_idx": col_s,
                    "size": float(ann.get("label_size", max(11.0, label_size - 1.5))),
                })
            if ann.get("blocked_attack"):
                ba = ann["blocked_attack"]
                btail = _resolve_anchor_point(ba["tail"], asms, bond_len)
                bhead = _resolve_anchor_point(ba["head"], asms, bond_len)
                bcol = _resolve_col(ba.get("color", "optimal_red"), style, default=col_s)
                scene.arrows.append({
                    "tail": btail,
                    "head": bhead,
                    "color_idx": bcol,
                    "head_type": "Full",
                    "line_type": "Dashed" if ba.get("dashed", True) else "",
                    "line_width": float(ba.get("line_width", 1.5)),
                    "slash_lines": make_no_go_slashes(btail, bhead, size=6.0),
                })

        elif kind == "attack_arrow":
            tail = _resolve_anchor_point(ann.get("tail"), asms, bond_len)
            head = _resolve_anchor_point(ann.get("head"), asms, bond_len)
            is_blocked = bool(ann.get("blocked", False))
            acol = _resolve_col(ann.get("color", "optimal_red" if is_blocked else "accent_teal"), style, default=7)
            curv = float(ann.get("curvature", 0.0))
            if abs(curv) > 1e-3:
                arr, apex, out_dir = build_curved_arrow_spec(
                    tail,
                    head,
                    curvature=curv,
                    color_idx=acol,
                    line_type="Dashed" if (ann.get("dashed") or is_blocked) else "",
                    line_width=float(ann.get("line_width", 1.6)),
                )
            else:
                arr = {
                    "tail": tail,
                    "head": head,
                    "color_idx": acol,
                    "head_type": "Full",
                    "line_type": "Dashed" if (ann.get("dashed") or is_blocked) else "",
                    "line_width": float(ann.get("line_width", 1.6)),
                }
                apex = (0.5 * (tail[0] + head[0]), 0.5 * (tail[1] + head[1]))
                out_dir = (0.0, -1.0)
            if is_blocked:
                mid = apex if abs(curv) > 1e-3 else (0.5 * (tail[0] + head[0]), 0.5 * (tail[1] + head[1]))
                arr["slash_lines"] = make_no_go_slashes(
                    (mid[0] - 8.0, mid[1]),
                    (mid[0] + 8.0, mid[1]),
                    size=5.8,
                )
            scene.arrows.append(arr)
            if ann.get("label"):
                off = float(ann.get("label_offset_bl", 0.45)) * bond_len + (8.0 if is_blocked else 0.0)
                scene.captions.append({
                    "text": ann["label"],
                    "x": apex[0] + out_dir[0] * off + float(ann.get("label_dx_bl", 0.0)) * bond_len,
                    "y": apex[1] + out_dir[1] * off + float(ann.get("label_dy_bl", 0.0)) * bond_len + 0.3 * label_size,
                    "justification": "Center",
                    "color_idx": acol,
                    "size": float(ann.get("label_size", max(11.0, label_size - 1.5))),
                })

        elif kind in ("bracket", "pair_bracket"):
            pad = float(ann.get("pad_pt", 10.0))
            if "bbox" in ann:
                bx0, by0, bx1, by1 = [float(v) for v in ann["bbox"]]
            elif "mols" in ann:
                mol_idxs = [int(i) for i in ann["mols"] if 0 <= int(i) < len(asms)]
                bbs = [_mol_visual_bbox(asms[i], pad, label_size) for i in mol_idxs]
                bx0 = min(b[0] for b in bbs)
                by0 = min(b[1] for b in bbs)
                bx1 = max(b[2] for b in bbs)
                by1 = max(b[3] for b in bbs)
                if ann.get("plus_between") and len(mol_idxs) >= 2:
                    ordered_mols = sorted(
                        [(_mol_visual_bbox(asms[i], 0.0, label_size), i) for i in mol_idxs],
                        key=lambda t: t[0][0],
                    )
                    for k_p in range(len(ordered_mols) - 1):
                        b_l = ordered_mols[k_p][0]
                        b_r = ordered_mols[k_p + 1][0]
                        px_plus = 0.5 * (b_l[2] + b_r[0])
                        py_plus = 0.25 * (b_l[1] + b_l[3] + b_r[1] + b_r[3]) + 0.35 * label_size
                        scene.captions.append({
                            "text": "+",
                            "x": px_plus,
                            "y": py_plus,
                            "justification": "Center",
                            "color_idx": _resolve_col(ann.get("color", "fg"), style, default=3),
                            "face": 1,
                            "size": label_size + 1.0,
                        })
            else:
                mi = int(ann.get("mol", 0))
                bx0, by0, bx1, by1 = _mol_visual_bbox(asms[mi], pad, label_size)
            bstyle = ann.get("style", "Square")
            bcol = _resolve_col(ann.get("color", "fg"), style, default=3)
            scene.graphics.append({
                "kind": "bracket",
                "bracket_type": bstyle,
                "p1": (bx0, by1),
                "p2": (bx0, by0),
                "color_idx": bcol,
                "lip_size": float(ann.get("lip_size", 60.0)),
            })
            scene.graphics.append({
                "kind": "bracket",
                "bracket_type": bstyle,
                "p1": (bx1, by0),
                "p2": (bx1, by1),
                "color_idx": bcol,
                "lip_size": float(ann.get("lip_size", 60.0)),
            })
            if ann.get("superscript"):
                sup_s = str(ann["superscript"])
                scene.captions.append({
                    "text": f"^{{{sup_s}}}" if not sup_s.startswith("^") else sup_s,
                    "x": bx1 + 5.0,
                    "y": by0 + 10.0,
                    "justification": "Left",
                    "color_idx": bcol,
                    "size": label_size,
                })
            if ann.get("subscript"):
                sub_s = str(ann["subscript"])
                scene.captions.append({
                    "text": f"_{{{sub_s}}}" if not sub_s.startswith("_") else sub_s,
                    "x": bx1 + 5.0,
                    "y": by1 - 2.0,
                    "justification": "Left",
                    "color_idx": bcol,
                    "size": label_size,
                })

        elif kind == "pi_coord":
            mi = int(ann.get("mol", 0))
            if 0 <= mi < len(asms):
                mol = asms[mi]
                bp = _find_bond_pair(mol, ann.get("bond", "triple"))
                if bp is not None:
                    nu, nv = mol.nodes[bp[0]], mol.nodes[bp[1]]
                    mx = 0.5 * (nu["x"] + nv["x"])
                    my = 0.5 * (nu["y"] + nv["y"])
                    vx, vy = nv["x"] - nu["x"], nv["y"] - nu["y"]
                    ln = math.hypot(vx, vy) or 1.0
                    n1 = (-vy / ln, vx / ln)
                    n2 = (vy / ln, -vx / ln)
                    side = str(ann.get("side", "auto")).lower()
                    if side == "up":
                        nx, ny = n1 if n1[1] <= n2[1] else n2
                    elif side == "down":
                        nx, ny = n1 if n1[1] >= n2[1] else n2
                    elif side == "left":
                        nx, ny = n1 if n1[0] <= n2[0] else n2
                    elif side == "right":
                        nx, ny = n1 if n1[0] >= n2[0] else n2
                    else:
                        mb = mol.bbox(pad=0.0)
                        mcx, mcy = 0.5 * (mb[0] + mb[2]), 0.5 * (mb[1] + mb[3])
                        dot1 = (mx - mcx) * n1[0] + (my - mcy) * n1[1]
                        dot2 = (mx - mcx) * n2[0] + (my - mcy) * n2[1]
                        nx, ny = n1 if dot1 >= dot2 else n2
                    pcol = _resolve_col(ann.get("color", "fg"), style, default=3)
                    lw_p = float(ann.get("line_width", 1.5))
                    if ann.get("metal_atom"):
                        m_pt = _resolve_anchor_point(ann["metal_atom"], asms, bond_len)
                        mdx, mdy = m_pt[0] - mx, m_pt[1] - my
                        mlen = math.hypot(mdx, mdy) or 1.0
                        trim_m = min(0.38 * bond_len, 0.35 * mlen)
                        end_pt = (m_pt[0] - (mdx / mlen) * trim_m, m_pt[1] - (mdy / mlen) * trim_m)
                        scene.dividers.append({
                            "p1": (mx, my),
                            "p2": end_pt,
                            "color_idx": pcol,
                            "line_width": lw_p,
                            "line_type": "Dashed" if ann.get("dashed", False) else "",
                        })
                    else:
                        tlen = float(ann.get("length_bl", 1.15)) * bond_len
                        end_pt = (mx + nx * tlen, my + ny * tlen)
                        scene.dividers.append({
                            "p1": (mx, my),
                            "p2": end_pt,
                            "color_idx": pcol,
                            "line_width": lw_p,
                            "line_type": "Dashed" if ann.get("dashed", False) else "",
                        })
                        if ann.get("metal_label"):
                            loff = 0.42 * bond_len
                            lx = end_pt[0] + nx * loff
                            ly = end_pt[1] + ny * loff + 0.35 * label_size
                            just_p = "Left" if nx > 0.45 else ("Right" if nx < -0.45 else "Center")
                            scene.captions.append({
                                "text": str(ann["metal_label"]),
                                "x": lx,
                                "y": ly,
                                "justification": just_p,
                                "color_idx": pcol,
                                "face": 1,
                                "size": float(ann.get("label_size", label_size)),
                            })

        elif kind == "electron_push":
            p0_raw = _resolve_anchor_point(ann.get("from"), asms, bond_len)
            p1_raw = _resolve_anchor_point(ann.get("to"), asms, bond_len)
            dx, dy = p1_raw[0] - p0_raw[0], p1_raw[1] - p0_raw[1]
            dist = math.hypot(dx, dy) or 1.0
            trim = float(ann.get("trim_bl", 0.24)) * bond_len
            if dist > 2.4 * trim:
                ux, uy = dx / dist, dy / dist
                p0 = (p0_raw[0] + ux * trim, p0_raw[1] + uy * trim)
                p1 = (p1_raw[0] - ux * trim, p1_raw[1] - uy * trim)
            else:
                p0, p1 = p0_raw, p1_raw
            n_el = int(ann.get("electrons", 2))
            htype = "HalfLeft" if n_el == 1 else str(ann.get("head_type", "Full"))
            ep_col = _resolve_col(ann.get("color", "accent_blue"), style, default=4)
            arr, _, _ = build_curved_arrow_spec(
                p0,
                p1,
                curvature=float(ann.get("curvature", 0.35)),
                color_idx=ep_col,
                double_headed=False,
                head_type=htype,
                line_type="Dashed" if ann.get("dashed") else "",
                line_width=float(ann.get("line_width", 1.35)),
                head_size=int(ann.get("head_size", 850)),
            )
            scene.arrows.append(arr)

        elif kind == "ring_circle":
            mi = int(ann.get("mol", 0))
            if 0 <= mi < len(asms):
                mol = asms[mi]
                r_atoms = list(ann.get("atoms", []))
                if not r_atoms:
                    # Find first aromatic (order>=1.4) or conjugated >=2-double-bond 5/6-membered cycle
                    ar_adj: Dict[str, List[str]] = {}
                    all_adj: Dict[str, List[str]] = {}
                    db_set = set()
                    for bd in mol.bonds:
                        all_adj.setdefault(bd["b"], []).append(bd["e"])
                        all_adj.setdefault(bd["e"], []).append(bd["b"])
                        ov = float(bd.get("order", 1.0))
                        if ov >= 1.4:
                            ar_adj.setdefault(bd["b"], []).append(bd["e"])
                            ar_adj.setdefault(bd["e"], []).append(bd["b"])
                        if ov >= 1.9:
                            db_set.add(tuple(sorted((bd["b"], bd["e"]))))
                    for start_a in sorted(ar_adj):
                        stack = [[start_a]]
                        found_c = None
                        while stack and not found_c:
                            pth = stack.pop()
                            if len(pth) in (5, 6) and pth[-1] in all_adj.get(pth[0], []):
                                has_ar_15 = any(float(bd.get("order", 1.0)) == 1.5 for bd in mol.bonds if bd["b"] in pth and bd["e"] in pth)
                                db_cnt = sum(1 for k_p in range(len(pth)) if tuple(sorted((pth[k_p], pth[(k_p + 1) % len(pth)]))) in db_set)
                                if has_ar_15 or db_cnt >= 2:
                                    found_c = pth
                                    break
                            if len(pth) < 6:
                                for nxt_a in all_adj.get(pth[-1], []):
                                    if nxt_a not in pth:
                                        stack.append(pth + [nxt_a])
                        if found_c:
                            r_atoms = found_c
                            break
                pts_rc = [(mol.nodes[a]["x"], mol.nodes[a]["y"]) for a in r_atoms if a in mol.nodes]
                if len(pts_rc) >= 4:
                    rcx = sum(p[0] for p in pts_rc) / len(pts_rc)
                    rcy = sum(p[1] for p in pts_rc) / len(pts_rc)
                    rad_mean = sum(math.hypot(p[0] - rcx, p[1] - rcy) for p in pts_rc) / len(pts_rc)
                    r_circ = rad_mean * float(ann.get("radius_scale", 0.58))
                    r_col = _resolve_col(ann.get("color", "fg"), style, default=3)
                    is_dash_c = bool(ann.get("dashed", True))
                    n_segs = 24
                    for ks in range(n_segs):
                        if is_dash_c and (ks % 2 == 1):
                            continue
                        a0_r = 2.0 * math.pi * ks / n_segs
                        a1_r = 2.0 * math.pi * (ks + 1) / n_segs
                        scene.dividers.append({
                            "p1": (rcx + r_circ * math.cos(a0_r), rcy + r_circ * math.sin(a0_r)),
                            "p2": (rcx + r_circ * math.cos(a1_r), rcy + r_circ * math.sin(a1_r)),
                            "color_idx": r_col,
                            "line_width": float(ann.get("line_width", 1.3)),
                        })

        elif kind == "circled_charge":
            mi = int(ann.get("mol", 0))
            if 0 <= mi < len(asms):
                mol = asms[mi]
                aid = _find_atom_id(mol, str(ann.get("atom", "O5")))
                if aid and aid in mol.nodes:
                    nd = mol.nodes[aid]
                    if ann.get("suppress_inline_charge", True):
                        nd["suppress_inline_charge"] = True
                    sign_s = str(ann.get("sign", "+")).strip()
                    stype = "CircleMinus" if sign_s in ("-", "minus", "CircleMinus") else "CirclePlus"
                    dx_c = float(ann.get("dx_bl", 0.45)) * bond_len
                    dy_c = float(ann.get("dy_bl", -0.45)) * bond_len
                    rad_pt = float(ann.get("radius", 10.5))
                    ccol = _resolve_col(ann.get("color", "fg"), style, default=3)
                    scene.graphics.append({
                        "kind": "symbol",
                        "symbol_type": stype,
                        "center": (float(nd["x"]) + dx_c, float(nd["y"]) + dy_c),
                        "radius": rad_pt,
                        "color_idx": ccol,
                    })

        elif kind == "markush_pg":
            continue


def _resolve_col_align(col_align: Any, headers: List[str], n_cols: int) -> List[str]:
    out = ["Center"] * n_cols
    _map = {"left": "Left", "center": "Center", "right": "Right"}
    if isinstance(col_align, (list, tuple)):
        for i in range(min(n_cols, len(col_align))):
            val = _map.get(str(col_align[i]).strip().lower())
            if val:
                out[i] = val
    elif isinstance(col_align, dict):
        for i in range(n_cols):
            raw = col_align.get(i, col_align.get(str(i), col_align.get(headers[i])))
            if raw is not None:
                val = _map.get(str(raw).strip().lower())
                if val:
                    out[i] = val
    return out


def _build_three_line_optimization_table(
    table_spec: Dict[str, Any],
    *,
    headers: List[str],
    norm_rows: List[Tuple[List[str], bool, Any]],
    n_cols: int,
    style: Dict[str, Any],
    bond_len: float,
    label_size: float,
    center_x: float,
    top_y: float,
) -> Dict[str, List[Dict[str, Any]]]:
    """Academic pure B&W 3-line condition screening table (0 boxes/fills/vertical rules)."""
    fg_col = _resolve_col("fg", style, default=3)
    best_yield_col = _resolve_col(
        table_spec.get("best_yield_color", table_spec.get("best_color", "thesis_yield_navy")),
        style,
        default=25,
    )
    cell_size = float(table_spec.get("cell_size", style.get("caption_size", max(12.0, label_size - 2.0))))
    hdr_size = float(table_spec.get("header_size", cell_size))
    title_size = float(table_spec.get("title_size", cell_size + 1.0))
    show_title = bool(table_spec.get("show_title", False))
    title = str(table_spec.get("title", "Condition Optimization"))
    footnote = str(table_spec.get("footnote") or "")

    yc_raw = table_spec.get("yield_col", n_cols - 1)
    if isinstance(yc_raw, str):
        yc_low = yc_raw.strip().lower()
        y_col_idx = next((i for i, h in enumerate(headers) if h.strip().lower() == yc_low), n_cols - 1)
    else:
        y_col_idx = int(yc_raw)
        if y_col_idx < 0:
            y_col_idx = max(0, n_cols + y_col_idx)
    y_col_idx = max(0, min(n_cols - 1, y_col_idx))

    hl_yield_raw = list(table_spec.get("highlight_yield_rows", []))
    hl_yield_ints = {int(x) for x in hl_yield_raw if isinstance(x, int) and not isinstance(x, bool)}
    hl_yield_strs = {str(x).strip() for x in hl_yield_raw if isinstance(x, str)}

    row_is_hl: List[bool] = []
    for r_idx, (cells, is_hl, _) in enumerate(norm_rows):
        entry_s = str(cells[0]).strip() if cells else ""
        matched = bool(is_hl) or ((r_idx + 1) in hl_yield_ints) or (entry_s in hl_yield_strs)
        row_is_hl.append(matched)

    def _text_w(txt: Any, sz: float, fc: int = 0) -> float:
        sp = parse_rich_text(txt, default_size=sz, default_face=fc, style=style)
        return estimate_spans_width_height(sp, default_size=sz)[0]

    nat_ws: List[float] = []
    for c_i in range(n_cols):
        hw = _text_w(headers[c_i], hdr_size, 1)
        cw_max = max(
            (_text_w(cells[c_i], cell_size, 1 if (row_is_hl[ri] and c_i == y_col_idx) else 0) for ri, (cells, _, _) in enumerate(norm_rows)),
            default=0.0,
        )
        nat_ws.append(max(hw, cw_max, 26.0))

    pad_each = 16.0
    col_widths = [nw + pad_each for nw in nat_ws]
    sum_w = sum(col_widths)
    max_w = float(style.get("max_content_width_pt", 520.0))
    rxn_w = float(table_spec.get("_reaction_width_pt", 0.0) or 0.0)

    if table_spec.get("table_width_pt") is not None:
        target_w = max(sum(nat_ws) + 8.0 * n_cols, float(table_spec["table_width_pt"]))
    elif rxn_w > 0.0:
        target_w = max(sum_w, 320.0, rxn_w * 0.96)
    else:
        desired_min = min(max_w, 440.0)
        target_w = min(max_w, max(sum_w, desired_min))

    if target_w > sum_w + 1e-3:
        extra = target_w - sum_w
        weight_sum = sum(nat_ws) or float(n_cols)
        col_widths = [cw + extra * (nw / weight_sum) for cw, nw in zip(col_widths, nat_ws)]
    elif target_w < sum_w - 1e-3:
        min_sum = sum(nat_ws) + 6.0 * n_cols
        if target_w >= min_sum:
            avail_pad = target_w - sum(nat_ws)
            col_widths = [nw + avail_pad / float(n_cols) for nw in nat_ws]
        else:
            scale = target_w / max(sum_w, 1.0)
            col_widths = [cw * scale for cw in col_widths]

    total_w = sum(col_widths)
    x0 = center_x - 0.5 * total_w
    x1 = center_x + 0.5 * total_w

    dividers: List[Dict[str, Any]] = []
    captions: List[Dict[str, Any]] = []

    cur_y = top_y
    if show_title and title:
        captions.append({
            "text": f"**{title}**" if "**" not in title else title,
            "x": center_x,
            "y": cur_y + 0.85 * title_size,
            "justification": "Center",
            "color_idx": fg_col,
            "face": 1,
            "size": title_size,
        })
        cur_y += 1.45 * title_size

    hdr_y0 = cur_y
    header_h = 1.78 * hdr_size
    hdr_y1 = hdr_y0 + header_h
    hdr_base_y = hdr_y0 + 0.5 * header_h + 0.34 * hdr_size

    dividers.append({"p1": (x0, hdr_y0), "p2": (x1, hdr_y0), "color_idx": fg_col, "line_width": 1.6})
    dividers.append({"p1": (x0, hdr_y1), "p2": (x1, hdr_y1), "color_idx": fg_col, "line_width": 1.0})

    col_bounds: List[Tuple[float, float]] = []
    acc_x = x0
    for cw in col_widths:
        col_bounds.append((acc_x, acc_x + cw))
        acc_x += cw

    aligns = _resolve_col_align(
        table_spec.get("col_align") or table_spec.get("column_aligns"),
        headers,
        n_cols,
    )
    for (cx0, cx1), htxt, j_str in zip(col_bounds, headers, aligns):
        if htxt:
            if j_str == "Left":
                tx_h = cx0 + 6.0
            elif j_str == "Right":
                tx_h = cx1 - 6.0
            else:
                tx_h = 0.5 * (cx0 + cx1)
            captions.append({
                "text": htxt,
                "x": tx_h,
                "y": hdr_base_y,
                "justification": j_str,
                "color_idx": fg_col,
                "face": 1,
                "size": hdr_size,
            })

    row_h = 1.72 * cell_size
    pad_top_rows = 0.22 * cell_size
    pad_bot_rows = 0.28 * cell_size
    for r_idx, (cells, _, _) in enumerate(norm_rows):
        ry = hdr_y1 + pad_top_rows + (r_idx + 0.5) * row_h + 0.32 * cell_size
        is_best_row = row_is_hl[r_idx]
        for c_i, ((cx0, cx1), vtxt, j_str) in enumerate(zip(col_bounds, cells, aligns)):
            if not vtxt:
                continue
            if j_str == "Left":
                tx_c = cx0 + 6.0
            elif j_str == "Right":
                tx_c = cx1 - 6.0
            else:
                tx_c = 0.5 * (cx0 + cx1)
            is_best_cell = is_best_row and (c_i == y_col_idx)
            captions.append({
                "text": str(vtxt),
                "x": tx_c,
                "y": ry,
                "justification": j_str,
                "color_idx": best_yield_col if is_best_cell else fg_col,
                "face": 1 if is_best_cell else 0,
                "size": cell_size,
            })

    body_bot_y = hdr_y1 + pad_top_rows + max(1, len(norm_rows)) * row_h + pad_bot_rows
    dividers.append({"p1": (x0, body_bot_y), "p2": (x1, body_bot_y), "color_idx": fg_col, "line_width": 1.6})

    if footnote:
        fn_size = max(10.0, cell_size - 1.5)
        captions.append({
            "text": footnote,
            "x": x0 + 4.0,
            "y": body_bot_y + 1.20 * fn_size,
            "justification": "Left",
            "color_idx": fg_col,
            "size": fn_size,
        })

    return {"frames": [], "dividers": dividers, "captions": captions}


def build_optimization_table(
    table_spec: Dict[str, Any],
    *,
    style: Dict[str, Any],
    bond_len: float,
    label_size: float,
    center_x: float = 0.0,
    top_y: float = 0.0,
) -> Dict[str, List[Dict[str, Any]]]:
    """Construct native CDXML Condition Optimization table primitives (3-line or card style)."""
    title = str(table_spec.get("title", "Condition Optimization"))
    headers = [
        str(h)
        for h in table_spec.get(
            "headers",
            table_spec.get("columns", ["Entry", "Deviation from standard conditions", "Yield^{a}"]),
        )
    ]
    raw_entries = list(table_spec.get("entries", table_spec.get("rows", [])))
    hl_row_set = {int(i) for i in table_spec.get("highlight_rows", [])}

    norm_rows: List[Tuple[List[str], bool, Any]] = []
    for r_idx, row in enumerate(raw_entries):
        if isinstance(row, dict):
            if len(headers) <= 3 and any(k in row for k in ("entry", "change", "yield")):
                cells = [str(row.get("entry", "")), str(row.get("change", "")), str(row.get("yield", ""))]
            else:
                cells = [str(row.get(h, "")) for h in headers]
            is_hl = bool(row.get("highlight", False)) or (r_idx in hl_row_set)
            hl_mode = row.get("highlight", "row" if r_idx in hl_row_set else False)
        elif isinstance(row, (list, tuple)):
            cells = [str(c) for c in row]
            is_hl = r_idx in hl_row_set
            hl_mode = "row" if is_hl else False
        else:
            cells = [str(row)]
            is_hl = r_idx in hl_row_set
            hl_mode = "row" if is_hl else False
        norm_rows.append((cells, is_hl, hl_mode))

    n_cols = max(len(headers), max((len(c) for c, _, _ in norm_rows), default=0), 1)
    while len(headers) < n_cols:
        headers.append("")
    for cells, _, _ in norm_rows:
        while len(cells) < n_cols:
            cells.append("")

    table_style = str(table_spec.get("table_style", style.get("default_table_style", "card"))).lower()
    if table_style == "three_line":
        return _build_three_line_optimization_table(
            table_spec,
            headers=headers,
            norm_rows=norm_rows,
            n_cols=n_cols,
            style=style,
            bond_len=bond_len,
            label_size=label_size,
            center_x=center_x,
            top_y=top_y,
        )

    default_split = 2 if n_cols <= 3 else 1
    columns_split = 2 if int(table_spec.get("columns_split", default_split)) >= 2 and len(norm_rows) >= 2 else 1
    footnote = table_spec.get("footnote", "")

    border_col = _resolve_col(table_spec.get("border_color", "table_border"), style, default=15)
    title_col = _resolve_col(table_spec.get("title_color", "section_navy"), style, default=13)
    hdr_bg_col = _resolve_col(table_spec.get("header_bg_color", "table_header_bg"), style, default=16)
    if table_spec.get("best_color"):
        opt_col = _resolve_col(table_spec["best_color"], style, default=19)
        row_bg_col: Optional[int] = _resolve_col(table_spec.get("highlight_color", "soft_red_bg"), style, default=22)
    else:
        opt_col = _resolve_col(table_spec.get("highlight_color", "optimal_red"), style, default=19)
        row_bg_col = None
    change_hdr_col = _resolve_col(table_spec.get("change_header_color", "section_navy"), style, default=13)

    cell_size = float(table_spec.get("cell_size", max(12.0, label_size - 0.5)))
    hdr_size = float(table_spec.get("header_size", cell_size + 0.5))
    title_size = float(table_spec.get("title_size", label_size + 1.5))

    half = math.ceil(len(norm_rows) / 2) if columns_split == 2 else len(norm_rows)
    groups = [norm_rows[:half], norm_rows[half:]] if columns_split == 2 else [norm_rows]
    max_rows = max((len(g) for g in groups), default=1)

    def _text_w(txt: Any, sz: float, fc: int = 0) -> float:
        sp = parse_rich_text(txt, default_size=sz, default_face=fc, style=style)
        return estimate_spans_width_height(sp, default_size=sz)[0]

    col_widths: List[float] = []
    for c_i in range(n_cols):
        if n_cols == 3:
            min_cw = (28.0, 80.0, 42.0)[c_i]
            pad_cw = (22.0, 36.0, 26.0)[c_i]
        else:
            min_cw = 30.0
            pad_cw = 26.0
        max_cell_w = max(
            (_text_w(cells[c_i], cell_size, 1 if is_hl else 0) for cells, is_hl, _ in norm_rows),
            default=0.0,
        )
        col_widths.append(max(_text_w(headers[c_i], hdr_size, 1), max_cell_w, min_cw) + pad_cw)

    group_w = sum(col_widths)
    mid_gap = 0.85 * bond_len if columns_split == 2 else 0.0
    pad_x = 0.65 * bond_len
    total_w = columns_split * group_w + mid_gap + 2.0 * pad_x
    min_title_w = _text_w(title, title_size, 1) + 90.0
    if total_w < min_title_w:
        extra = (min_title_w - total_w) / float(columns_split)
        grow_idx = 1 if n_cols > 1 else 0
        col_widths[grow_idx] += extra
        group_w += extra
        total_w = min_title_w

    header_h = 1.95 * hdr_size
    row_h = 1.95 * cell_size
    top_inner_pad = 1.35 * title_size
    bot_inner_pad = 0.55 * bond_len
    body_h = header_h + max_rows * row_h + 0.35 * bond_len
    x0 = center_x - 0.5 * total_w
    x1 = center_x + 0.5 * total_w
    y0 = top_y
    y1 = y0 + top_inner_pad + body_h + bot_inner_pad

    frames: List[Dict[str, Any]] = []
    dividers: List[Dict[str, Any]] = []
    captions: List[Dict[str, Any]] = []

    # Split-top outer border around centered table title (consistent across CDXML and SVG/PNG viewers)
    pill_w = max(130.0, _text_w(title, title_size, 1) + 26.0)
    gap_l = max(x0, center_x - 0.5 * pill_w)
    gap_r = min(x1, center_x + 0.5 * pill_w)
    for lp1, lp2 in [
        ((x0, y0), (gap_l, y0)),
        ((gap_r, y0), (x1, y0)),
        ((x0, y0), (x0, y1)),
        ((x1, y0), (x1, y1)),
        ((x0, y1), (x1, y1)),
    ]:
        dividers.append({"p1": lp1, "p2": lp2, "color_idx": border_col, "line_width": 1.6})

    captions.append({
        "text": f"**{title}**" if "**" not in title else title,
        "x": center_x,
        "y": y0 + 0.34 * title_size,
        "justification": "Center",
        "color_idx": title_col,
        "face": 1,
        "size": title_size,
    })

    hdr_y0 = y0 + top_inner_pad
    hdr_y1 = hdr_y0 + header_h
    hdr_base_y = hdr_y0 + 0.5 * header_h + 0.33 * hdr_size

    if columns_split == 2:
        dividers.append({
            "p1": (center_x, hdr_y0 + 2.0),
            "p2": (center_x, y1 - 0.4 * bond_len),
            "color_idx": border_col,
            "line_width": 1.3,
            "line_type": "Dashed",
        })

    if n_cols == 3:
        hdr_cols = [3, change_hdr_col, 3]
    else:
        hdr_cols = [change_hdr_col if ("change_header_color" in table_spec and c == 1) else 3 for c in range(n_cols)]

    for g_idx, grp in enumerate(groups):
        gx0 = x0 + pad_x + g_idx * (group_w + mid_gap)
        gx1 = gx0 + group_w
        frames.append({
            "kind": "rect",
            "x0": gx0,
            "y0": hdr_y0,
            "x1": gx1,
            "y1": hdr_y1,
            "color_idx": hdr_bg_col,
            "line_width": 0.0,
            "fill_solid": True,
            "rect_type": "Filled",
        })
        col_xs: List[float] = []
        acc_x = gx0
        for cw in col_widths:
            col_xs.append(acc_x + 0.5 * cw)
            acc_x += cw
        for cx_col, htxt, hcol in zip(col_xs, headers, hdr_cols):
            if htxt:
                captions.append({
                    "text": htxt,
                    "x": cx_col,
                    "y": hdr_base_y,
                    "justification": "Center",
                    "color_idx": hcol,
                    "face": 1,
                    "size": hdr_size,
                })
        for r_idx, (cells, is_hl, hl_mode) in enumerate(grp):
            row_y0 = hdr_y1 + r_idx * row_h + 0.08 * row_h
            row_y1 = row_y0 + 0.92 * row_h
            if is_hl and row_bg_col is not None:
                frames.append({
                    "kind": "rect",
                    "x0": gx0,
                    "y0": row_y0,
                    "x1": gx1,
                    "y1": row_y1,
                    "color_idx": row_bg_col,
                    "line_width": 0.0,
                    "fill_solid": True,
                    "z_layer": -5,
                    "rect_type": "Filled",
                })
            ry = hdr_y1 + (r_idx + 0.58) * row_h + 0.30 * cell_size
            row_face = 1 if is_hl else 0
            for c_idx_col, (cx_col, vtxt) in enumerate(zip(col_xs, cells)):
                if not vtxt:
                    continue
                is_best_cell = is_hl and (c_idx_col == n_cols - 1 or hl_mode == "row" or bool(table_spec.get("best_color")))
                use_col = opt_col if is_best_cell else 3
                use_fc = 1 if is_best_cell else row_face
                captions.append({
                    "text": str(vtxt),
                    "x": cx_col,
                    "y": ry,
                    "justification": "Center",
                    "color_idx": use_col,
                    "face": use_fc,
                    "size": cell_size,
                })

    if footnote:
        fn_size = max(10.5, label_size - 2.0)
        captions.append({
            "text": footnote,
            "x": x0 + pad_x,
            "y": y1 + 1.15 * fn_size,
            "justification": "Left",
            "color_idx": 3,
            "size": fn_size,
        })

    return {"frames": frames, "dividers": dividers, "captions": captions}


def wrap_card_around_scene(
    scene: Any,
    card_spec: Dict[str, Any],
    style: Dict[str, Any],
    bond_len: float,
    label_size: float,
) -> None:
    """Wrap an already positioned AssembledScene block inside a Shadow/Plain/Dashed card + optional capsule title."""
    pad_x = float(card_spec.get("pad_x_bl", 0.9)) * bond_len
    pad_top = float(card_spec.get("pad_top_bl", 1.1)) * bond_len
    pad_bot = float(card_spec.get("pad_bot_bl", 0.65)) * bond_len
    b = scene_bbox(scene, style, pad=0.0)
    x0, y0, x1, y1 = b[0] - pad_x, b[1] - pad_top, b[2] + pad_x, b[3] + pad_bot
    min_w = max(
        float(card_spec.get("min_width_bl", 0.0)) * bond_len,
        float(card_spec.get("fixed_width", 0.0)),
    )
    if (x1 - x0) < min_w:
        extra = 0.5 * (min_w - (x1 - x0))
        x0 -= extra
        x1 += extra
    min_h = max(
        float(card_spec.get("min_height_bl", 0.0)) * bond_len,
        float(card_spec.get("fixed_height", 0.0)),
    )
    if (y1 - y0) < min_h:
        extra_h = 0.5 * (min_h - (y1 - y0))
        y0 -= extra_h
        y1 += extra_h

    c_style = str(card_spec.get("style", "shadow")).lower()
    col_i = _resolve_col(card_spec.get("color", "frame_slate"), style, default=14)
    capsule = card_spec.get("capsule_title")
    header = card_spec.get("header")
    bg_spec = card_spec.get("bg_color")
    crad = int(card_spec.get("corner_radius", 0))

    if bg_spec:
        bg_col = _resolve_col(bg_spec, style, default=21)
        scene.frames.append({
            "kind": "rect",
            "x0": x0,
            "y0": y0,
            "x1": x1,
            "y1": y1,
            "color_idx": bg_col,
            "line_width": 0.0,
            "fill_solid": True,
            "z_layer": -10,
            "rect_type": "RoundEdge Filled" if crad else "Filled",
            "corner_radius": crad,
        })

    if c_style == "none":
        pass
    elif c_style == "dashed":
        scene.frames.append({
            "kind": "rect",
            "x0": x0,
            "y0": y0,
            "x1": x1,
            "y1": y1,
            "color_idx": col_i,
            "line_width": 0.0,
            "z_layer": 0,
            "rect_type": "Dashed",
            "layout_only": True,
        })
        for lp1, lp2 in [
            ((x0, y0), (x1, y0)),
            ((x1, y0), (x1, y1)),
            ((x1, y1), (x0, y1)),
            ((x0, y1), (x0, y0)),
        ]:
            scene.dividers.append({
                "p1": lp1,
                "p2": lp2,
                "color_idx": col_i,
                "line_width": float(card_spec.get("line_width", 1.4)),
                "line_type": "Dashed",
            })
    else:
        rect_type = "Shadow" if c_style == "shadow" else ("RoundEdge" if crad else "")
        fr_d: Dict[str, Any] = {
            "kind": "rect",
            "x0": x0,
            "y0": y0,
            "x1": x1,
            "y1": y1,
            "color_idx": col_i,
            "line_width": float(card_spec.get("line_width", 1.6)),
            "z_layer": 0,
            "rect_type": rect_type,
        }
        if crad:
            fr_d["corner_radius"] = crad
        if c_style == "shadow":
            fr_d["shadow_size"] = int(card_spec.get("shadow_size", 400))
        scene.frames.append(fr_d)

    if capsule:
        csz = float(card_spec.get("capsule_size", label_size))
        sp = parse_rich_text(capsule, default_size=csz, default_face=1, style=style)
        tw = estimate_spans_width_height(sp, default_size=csz)[0]
        pw = max(120.0, tw + 34.0)
        ph = 1.65 * csz
        cx = 0.5 * (x0 + x1)
        scene.frames.append({
            "kind": "rect",
            "x0": cx - 0.5 * pw,
            "y0": y0 - 0.5 * ph,
            "x1": cx + 0.5 * pw,
            "y1": y0 + 0.5 * ph,
            "color_idx": _resolve_col(card_spec.get("capsule_color", "section_navy"), style, default=13),
            "line_width": 0.0,
            "fill_solid": True,
            "z_layer": 2,
            "rect_type": "RoundEdge Filled",
            "corner_radius": 600,
        })
        scene.captions.append({
            "text": str(capsule),
            "x": cx,
            "y": y0 + 0.34 * csz,
            "justification": "Center",
            "color_idx": 2,  # white text on filled navy capsule
            "face": 1,
            "size": csz,
        })
    elif header:
        hsz = float(card_spec.get("header_size", label_size + 0.5))
        scene.captions.append({
            "text": str(header),
            "x": x0 + 0.65 * bond_len,
            "y": y0 + 1.15 * hsz,
            "justification": "Left",
            "color_idx": _resolve_col(card_spec.get("header_color", "section_navy"), style, default=13),
            "face": 1,
            "size": hsz,
        })


def build_text_card(
    scene_spec: Dict[str, Any],
    style: Dict[str, Any],
    bond_len: float,
    label_size: float,
    scene_cls: Any,
) -> Any:
    """Build a molecule-free styled text/workflow/comparison card AssembledScene."""
    sc = scene_cls(style=style)
    sz = float(scene_spec.get("size", max(11.5, label_size - 0.5)))
    title = scene_spec.get("title")
    sections = list(scene_spec.get("sections", []))
    raw_lines = list(scene_spec.get("lines", scene_spec.get("bullets", [])))
    if raw_lines and not sections:
        sections = [{"heading": None, "bullets": raw_lines}]
    align = str(scene_spec.get("align", "left" if (sections and (sections[0].get("heading") or len(sections[0].get("bullets", [])) > 1)) else "center")).lower()
    lh = float(scene_spec.get("line_spacing", 1.32)) * sz

    # Compute widths of all text lines to center or left-align inside card cleanly
    def _w(txt: str, fsz: float, ffc: int = 0) -> float:
        sp = parse_rich_text(txt, default_size=fsz, default_face=ffc, style=style)
        return estimate_spans_width_height(sp, default_size=fsz)[0]

    max_w = float(scene_spec.get("min_width_bl", 6.5)) * bond_len
    if title:
        max_w = max(max_w, _w(str(title), sz + 1.0, 1))
    for sec in sections:
        if sec.get("heading"):
            max_w = max(max_w, _w(str(sec["heading"]), sz + 0.5, 1))
        for btxt in sec.get("bullets", []):
            max_w = max(max_w, _w(str(btxt), sz, 0))

    x_left = 0.0
    x_center = 0.5 * max_w
    cur_y = 0.0

    if title:
        tsz = sz + 1.0
        sc.captions.append({
            "text": str(title),
            "x": x_center if align == "center" or not sections else x_left,
            "y": cur_y + 0.72 * tsz,
            "justification": "Center" if (align == "center" or not sections) else "Left",
            "color_idx": _resolve_col(scene_spec.get("title_color", "section_navy"), style, default=13),
            "face": 1,
            "size": tsz,
        })
        sp_t = parse_rich_text(str(title), default_size=tsz, default_face=1, style=style)
        _, th_t = estimate_spans_width_height(sp_t, default_size=tsz)
        cur_y += th_t + 0.75 * sz

    for idx_s, sec in enumerate(sections):
        if sec.get("heading"):
            hsz = sz + 0.5
            h_txt = str(sec["heading"])
            sc.captions.append({
                "text": h_txt,
                "x": x_center if align == "center" else x_left,
                "y": cur_y + 0.72 * hsz,
                "justification": "Center" if align == "center" else "Left",
                "color_idx": _resolve_col(sec.get("heading_color", "section_navy"), style, default=13),
                "face": 1,
                "size": hsz,
            })
            _, hh = estimate_spans_width_height(parse_rich_text(h_txt, default_size=hsz, default_face=1, style=style), hsz)
            cur_y += hh + 0.55 * sz
        bcol = _resolve_col(sec.get("bullet_color", scene_spec.get("color", "fg")), style, default=3)
        for btxt in sec.get("bullets", []):
            bs = str(btxt)
            sp_b = parse_rich_text(bs, default_size=sz, style=style)
            _, bh = estimate_spans_width_height(sp_b, default_size=sz)
            sc.captions.append({
                "text": bs,
                "x": x_center if align == "center" else x_left,
                "y": cur_y + 0.72 * sz,
                "justification": "Center" if align == "center" else "Left",
                "color_idx": _resolve_col(sec.get("color", bcol), style, default=bcol),
                "face": 0,
                "size": sz,
            })
            cur_y += max(lh, bh + 0.45 * sz)
        if idx_s < len(sections) - 1:
            cur_y += 0.35 * sz

    # Anchor an explicit right-edge spacer? Estimate_spans_bbox already sets full text bbox!
    card_opts = dict(scene_spec.get("card", {}))
    card_opts.setdefault("style", scene_spec.get("border_style", "solid"))
    card_opts.setdefault("color", scene_spec.get("border_color", "frame_slate"))
    if "bg_color" in scene_spec:
        card_opts.setdefault("bg_color", scene_spec["bg_color"])
    if "min_width_bl" in scene_spec:
        card_opts.setdefault("min_width_bl", scene_spec["min_width_bl"])
    card_opts.setdefault("pad_x_bl", 0.75)
    card_opts.setdefault("pad_top_bl", 0.55)
    card_opts.setdefault("pad_bot_bl", 0.55)
    wrap_card_around_scene(sc, card_opts, style, bond_len, label_size)
    return sc


def apply_slide_header(
    scene: Any,
    header_spec: Optional[Dict[str, Any]],
    style: Dict[str, Any],
    bond_len: float,
    label_size: float,
) -> None:
    """Render PPT-style slide header (centered bold-italic title, blue italic subtitle, left square section)."""
    if not header_spec:
        return
    b = scene_bbox(scene, style, pad=0.0)
    cx = 0.5 * (b[0] + b[2])
    y_top = b[1] - 0.75 * bond_len

    section = header_spec.get("section")
    if section:
        ssz = float(header_spec.get("section_size", label_size + 1.5))
        sq_sz = 0.58 * ssz
        sx0 = b[0]
        sy_mid = y_top - 0.38 * ssz
        sq_col = _resolve_col(header_spec.get("square_color", "slide_navy"), style, default=24)
        scene.frames.append({
            "kind": "rect",
            "x0": sx0,
            "y0": sy_mid - 0.5 * sq_sz,
            "x1": sx0 + sq_sz,
            "y1": sy_mid + 0.5 * sq_sz,
            "color_idx": sq_col,
            "line_width": 0.0,
            "fill_solid": True,
            "z_layer": 1,
            "rect_type": "Filled",
        })
        scene.captions.append({
            "text": str(section),
            "x": sx0 + sq_sz + 0.45 * ssz,
            "y": y_top,
            "justification": "Left",
            "color_idx": _resolve_col(header_spec.get("section_color", "fg"), style, default=3),
            "face": 1,
            "size": ssz,
        })
        y_top -= 1.45 * ssz

    subtitle = header_spec.get("subtitle")
    if subtitle:
        sub_sz = float(header_spec.get("subtitle_size", label_size + 2.0))
        scene.captions.append({
            "text": str(subtitle),
            "x": cx,
            "y": y_top,
            "justification": "Center",
            "color_idx": _resolve_col(header_spec.get("subtitle_color", "slide_navy"), style, default=24),
            "face": 2,
            "size": sub_sz,
        })
        y_top -= 1.40 * sub_sz

    title = header_spec.get("title")
    if title:
        t_sz = float(header_spec.get("title_size", label_size + 4.0))
        scene.captions.append({
            "text": str(title),
            "x": cx,
            "y": y_top,
            "justification": "Center",
            "color_idx": _resolve_col(header_spec.get("title_color", "fg"), style, default=3),
            "face": 3,
            "size": t_sz,
        })


def apply_slide_frame(
    scene: Any,
    frame_spec: Any,
    style: Dict[str, Any],
    bond_len: float,
    label_size: float,
) -> None:
    """Wrap scene inside a 16:9 PPT presentation locator frame (default 1281.0 x 715.5 pt Shadow border)."""
    if not frame_spec:
        return
    if isinstance(frame_spec, dict):
        preset = str(frame_spec.get("preset", "ppt_16_9")).lower()
        target_w = float(frame_spec.get("width_pt", 1281.0 if preset in ("ppt_16_9", "16:9", "") else 1000.0))
        target_h = float(frame_spec.get("height_pt", 715.5 if preset in ("ppt_16_9", "16:9", "") else 600.0))
        border = bool(frame_spec.get("border", True))
        shadow = bool(frame_spec.get("shadow", True))
        shadow_size = int(frame_spec.get("shadow_size", 4))
        bcol = _resolve_col(frame_spec.get("border_color", frame_spec.get("color", "frame_slate")), style, default=14)
        lw_f = float(frame_spec.get("line_width", 1.6))
        if "padding_bl" in frame_spec and frame_spec["padding_bl"] is not None:
            pad_pt = float(frame_spec["padding_bl"]) * bond_len
        else:
            pad_pt = float(frame_spec.get("pad_pt", 36.0))
        hdr_div = bool(frame_spec.get("header_divider", False))
        hdr_div_y = frame_spec.get("header_divider_y_pt")
        title = str(frame_spec.get("title") or "").strip()
        title_col = _resolve_col(frame_spec.get("title_color", "slide_navy"), style, default=24)
        title_sz = float(frame_spec.get("title_size", 18.0))
    else:
        target_w, target_h = 1281.0, 715.5
        border, shadow, shadow_size = True, True, 4
        bcol = _resolve_col("frame_slate", style, default=14)
        lw_f, pad_pt = 1.6, 36.0
        hdr_div, hdr_div_y = False, None
        title = ""
        title_col = _resolve_col("slide_navy", style, default=24)
        title_sz = 18.0

    b = scene_bbox(scene, style, pad=0.0)
    cw = b[2] - b[0]
    ch = b[3] - b[1]
    aspect = target_w / max(1.0, target_h)
    fw = max(target_w, cw + 2.0 * pad_pt)
    fh = max(target_h, ch + 2.0 * pad_pt, fw / aspect)
    fw = max(fw, fh * aspect)
    cx = 0.5 * (b[0] + b[2])
    cy = 0.5 * (b[1] + b[3])
    fx0 = cx - 0.5 * fw
    fy0 = cy - 0.5 * fh
    fx1 = fx0 + fw
    fy1 = fy0 + fh

    if title:
        if shadow:
            scene.frames.insert(0, {
                "kind": "rect",
                "x0": fx0,
                "y0": fy0,
                "x1": fx1,
                "y1": fy1,
                "color_idx": bcol,
                "line_width": 0.0,
                "rect_type": "Shadow",
                "shadow_size": shadow_size,
                "z_layer": -10,
            })
        if border:
            sp_t = parse_rich_text(title, default_size=title_sz, default_face=3, style=style)
            tw_t, _ = estimate_spans_width_height(sp_t, default_size=title_sz)
            gap_w = tw_t + 28.0
            gap_l = max(fx0, cx - 0.5 * gap_w)
            gap_r = min(fx1, cx + 0.5 * gap_w)
            for lp1, lp2 in [
                ((fx0, fy0), (gap_l, fy0)),
                ((gap_r, fy0), (fx1, fy0)),
                ((fx0, fy0), (fx0, fy1)),
                ((fx1, fy0), (fx1, fy1)),
                ((fx0, fy1), (fx1, fy1)),
            ]:
                scene.dividers.append({"p1": lp1, "p2": lp2, "color_idx": bcol, "line_width": lw_f})
        scene.captions.append({
            "text": title,
            "x": cx,
            "y": fy0 + 0.34 * title_sz,
            "justification": "Center",
            "color_idx": title_col,
            "face": 3,
            "size": title_sz,
        })
    elif border:
        scene.frames.insert(0, {
            "kind": "rect",
            "x0": fx0,
            "y0": fy0,
            "x1": fx1,
            "y1": fy1,
            "color_idx": bcol,
            "line_width": lw_f,
            "rect_type": "Shadow" if shadow else "",
            "shadow_size": shadow_size if shadow else 0,
            "z_layer": -10,
        })
    if hdr_div or hdr_div_y is not None:
        div_y = (fy0 + float(hdr_div_y)) if hdr_div_y is not None else (b[1] + 2.2 * label_size)
        scene.dividers.append({
            "p1": (fx0, div_y),
            "p2": (fx1, div_y),
            "color_idx": _resolve_col("fg", style, default=3),
            "line_width": float(style.get("line_width", 1.59)),
        })


def layout_three_line_scope(
    asms: List[Any],
    scene_spec: Dict[str, Any],
    style: Dict[str, Any],
    bond_len: float,
    label_size: float,
    scene_cls: Any,
) -> Any:
    """Arrange substrates in a group-meeting 3-line horizontal-rule scope table with blue group headers."""
    sc = scene_cls(style=style, molecules=asms)
    groups = list(scene_spec.get("groups", []))
    if not groups:
        groups = [{"title": "", "items": list(range(len(asms))), "per_row": int(scene_spec.get("per_row", 4))}]
    titles = list(scene_spec.get("titles", []))
    subtitles = list(scene_spec.get("subtitles", []))
    rule_col = _resolve_col(scene_spec.get("rule_color", "slide_navy"), style, default=24)
    default_per_row = max(1, int(scene_spec.get("per_row", 4)))
    col_gap = float(scene_spec.get("col_gap_bl", 2.0)) * bond_len
    row_gap = float(scene_spec.get("row_gap_bl", 2.2)) * bond_len
    bboxes = [m.bbox(pad=0.35 * bond_len) for m in asms]
    cell_w = max((b[2] - b[0] for b in bboxes), default=4.0 * bond_len) + col_gap

    # Determine unified table width across all groups
    max_cols = max((min(len(g.get("items", [])), int(g.get("per_row", default_per_row))) for g in groups), default=1)
    max_cols = max(1, max_cols)
    max_gtitle_w = 0.0
    for grp in groups:
        gt = str(grp.get("title", ""))
        if gt:
            gsz = float(grp.get("title_size", label_size + 0.5))
            sp_g = parse_rich_text(gt, default_size=gsz, default_face=3, style=style)
            max_gtitle_w = max(max_gtitle_w, estimate_spans_width_height(sp_g, default_size=gsz)[0])
    hdr_pad_w = max(4.2 * bond_len, max_gtitle_w + 0.9 * bond_len) if any(g.get("title") for g in groups) else 0.0
    table_w = max(max_cols * cell_w + hdr_pad_w + 1.0 * bond_len, float(scene_spec.get("min_width_bl", 12.0)) * bond_len)

    x0 = 0.0
    x1 = table_w
    y_top = 0.0
    # Top 3-line navy rule
    sc.dividers.append({"p1": (x0, y_top), "p2": (x1, y_top), "color_idx": rule_col, "line_width": 2.1})
    cur_y = y_top + 0.55 * bond_len

    for g_idx, grp in enumerate(groups):
        items = [int(i) for i in grp.get("items", []) if 0 <= int(i) < len(asms)]
        per_row = max(1, int(grp.get("per_row", default_per_row)))
        g_title = str(grp.get("title", ""))
        g_col = _resolve_col(grp.get("title_color", "slide_navy"), style, default=24)
        n_rows = max(1, math.ceil(len(items) / float(per_row))) if items else 1
        g_y0 = cur_y

        row_y = g_y0
        for r_i in range(n_rows):
            row_items = items[r_i * per_row:(r_i + 1) * per_row]
            max_h = max(((bboxes[i][3] - bboxes[i][1]) for i in row_items), default=2.2 * bond_len)
            cy_mol = row_y + 0.5 * max_h
            start_x = x0 + (hdr_pad_w if hdr_pad_w > 0 else 0.4 * bond_len)
            avail_w = (x1 - start_x) - 0.3 * bond_len
            step_x = avail_w / float(max(len(row_items), 1))
            max_cap_bot = cy_mol + 0.5 * max_h
            for c_i, m_idx in enumerate(row_items):
                b = bboxes[m_idx]
                cx_cell = start_x + (c_i + 0.5) * step_x
                asms[m_idx].translate(cx_cell - 0.5 * (b[0] + b[2]), cy_mol - 0.5 * (b[1] + b[3]))
                nb = asms[m_idx].bbox(pad=0.35 * bond_len)
                ny_t = cy_mol + 0.5 * max_h + 1.05 * label_size
                if m_idx < len(titles) and titles[m_idx]:
                    sc.captions.append({
                        "text": str(titles[m_idx]),
                        "x": cx_cell,
                        "y": ny_t,
                        "justification": "Center",
                        "color_idx": 3,
                        "face": 1,
                        "size": max(11.5, label_size - 0.5),
                    })
                    ny_t += 1.25 * label_size
                    max_cap_bot = max(max_cap_bot, ny_t)
                if m_idx < len(subtitles) and subtitles[m_idx]:
                    sc.captions.append({
                        "text": str(subtitles[m_idx]),
                        "x": cx_cell,
                        "y": ny_t,
                        "justification": "Center",
                        "color_idx": 3,
                        "size": max(11.0, label_size - 1.0),
                    })
                    max_cap_bot = max(max_cap_bot, ny_t + 0.8 * label_size)
                max_cap_bot = max(max_cap_bot, nb[3])
            row_y = max_cap_bot + (0.65 * bond_len if r_i < n_rows - 1 else 0.45 * bond_len)

        if g_title:
            sc.captions.append({
                "text": g_title,
                "x": x0 + 0.45 * bond_len,
                "y": 0.5 * (g_y0 + row_y) + 0.35 * label_size,
                "justification": "Left",
                "color_idx": g_col,
                "face": 3,
                "size": float(grp.get("title_size", label_size + 0.5)),
            })

        cur_y = row_y
        if g_idx < len(groups) - 1:
            sc.dividers.append({
                "p1": (x0, cur_y),
                "p2": (x1, cur_y),
                "color_idx": _resolve_col("table_border", style, default=15),
                "line_width": 1.0,
            })
            cur_y += 0.55 * bond_len

    y_bot = cur_y + 0.15 * bond_len
    sc.dividers.append({"p1": (x0, y_bot), "p2": (x1, y_bot), "color_idx": rule_col, "line_width": 2.1})

    footnote = scene_spec.get("footnote")
    if footnote:
        fn_sz = max(10.5, label_size - 2.0)
        fn_align = str(scene_spec.get("footnote_align", "right")).lower()
        sc.captions.append({
            "text": str(footnote),
            "x": x1 - 0.25 * bond_len if fn_align == "right" else x0 + 0.25 * bond_len,
            "y": y_bot + 1.25 * fn_sz,
            "justification": "Right" if fn_align == "right" else "Left",
            "color_idx": 3,
            "size": fn_sz,
        })
    return sc


def _ray_box_exit_angles(
    cx: float,
    cy: float,
    w: float,
    h: float,
    radius: float,
    clearance: float = 14.0,
) -> Tuple[float, float]:
    """Compute exact (pad_ccw, pad_cw) exit angles on circle R around (0,0) for box at (cx, cy)."""
    R = max(float(radius), 1.0)
    hw = 0.5 * float(w) + clearance
    hh = 0.5 * float(h) + clearance
    a_deg = math.degrees(math.atan2(cy, cx))
    pts: List[Tuple[float, float]] = []
    for xe in (cx - hw, cx + hw):
        if abs(xe) <= R:
            sy = math.sqrt(max(0.0, R * R - xe * xe))
            for yi in (-sy, sy):
                if (cy - hh - 1e-6) <= yi <= (cy + hh + 1e-6):
                    pts.append((xe, yi))
    for ye in (cy - hh, cy + hh):
        if abs(ye) <= R:
            sx = math.sqrt(max(0.0, R * R - ye * ye))
            for xi in (-sx, sx):
                if (cx - hw - 1e-6) <= xi <= (cx + hw + 1e-6):
                    pts.append((xi, ye))
    if len(pts) < 2:
        return (90.0, 90.0)
    das = [(math.degrees(math.atan2(iy, ix)) - a_deg + 180.0) % 360.0 - 180.0 for ix, iy in pts]
    pos_das = [da for da in das if da > 1e-6]
    neg_das = [-da for da in das if da < -1e-6]
    if not pos_das or not neg_das:
        return (90.0, 90.0)
    return (min(90.0, max(neg_das)), min(90.0, max(pos_das)))


def _ray_box_exit_angle(cx: float, cy: float, w: float, h: float, radius: float) -> float:
    """Half-angle subtended on a circle of given radius by a rectangle centered at (cx, cy)."""
    pad_ccw, pad_cw = _ray_box_exit_angles(cx, cy, w, h, radius, clearance=14.0)
    return max(pad_ccw, pad_cw)


def layout_catalytic_cycle(
    asms: List[Any],
    scene_spec: Dict[str, Any],
    style: Dict[str, Any],
    bond_len: float,
    label_size: float,
) -> Dict[str, Any]:
    """Arrange catalytic intermediates & text catalyst nodes on a circle with cycle + tangential I/O arrows."""
    raw_nodes = list(scene_spec.get("cycle_nodes", scene_spec.get("cycle_mols", list(range(len(asms))))))
    n_cyc = len(raw_nodes)
    if n_cyc < 2:
        return {"arrows": [], "captions": [], "frames": [], "dividers": []}

    angles_deg = list(scene_spec.get("angles_deg", []))
    if len(angles_deg) != n_cyc:
        angles_deg = [-90.0 + k * (360.0 / n_cyc) for k in range(n_cyc)]

    captions: List[Dict[str, Any]] = []
    arrows: List[Dict[str, Any]] = []
    frames: List[Dict[str, Any]] = []
    dividers: List[Dict[str, Any]] = []

    # Build uniform node descriptors (molecule index OR rich-text catalyst node dict)
    node_entries: List[Dict[str, Any]] = []
    for k, item in enumerate(raw_nodes):
        if isinstance(item, int) and 0 <= item < len(asms):
            b = asms[item].bbox(pad=0.3 * bond_len)
            node_entries.append({"kind": "mol", "mol_idx": item, "bbox": b})
        elif isinstance(item, dict):
            txt = str(item.get("text", "Cat"))
            tsz = float(item.get("size", label_size + 0.5))
            sp = parse_rich_text(txt, default_size=tsz, default_face=int(item.get("face", 1)), style=style)
            tw, th = estimate_spans_width_height(sp, default_size=tsz)
            sub_tw, sub_th = 0.0, 0.0
            if item.get("subtitle"):
                sub_sz = max(10.5, label_size - 2.0)
                sub_sp = parse_rich_text(str(item["subtitle"]), default_size=sub_sz, style=style)
                sub_tw, sub_th = estimate_spans_width_height(sub_sp, default_size=sub_sz)
            pad_b = 0.45 * bond_len if item.get("box") else 0.25 * bond_len
            bw = max(tw, sub_tw) + (28.0 if item.get("box") else 2.0 * pad_b)
            bh = th + 2.0 * pad_b + ((sub_th + 0.55 * label_size) if item.get("subtitle") else 0.0)
            node_entries.append({
                "kind": "text",
                "spec": item,
                "bbox": (-0.5 * bw, -0.5 * bh, 0.5 * bw, 0.5 * bh),
                "th": th,
            })

    n_cyc = len(node_entries)
    if n_cyc < 2:
        return {"arrows": [], "captions": [], "frames": [], "dividers": []}
    is_clean_arc = (
        str(scene_spec.get("cycle_style", "")).lower() == "clean_arc"
        or (
            str(style.get("name", "")).lower() == "thesis_clean"
            and str(scene_spec.get("cycle_style", "")).lower() != "poster"
        )
    )
    arc_clearance = 10.0 if is_clean_arc else 14.0
    min_sweep_gap = 16.0 if is_clean_arc else 22.0
    default_lw = float(style.get("line_width", 1.59)) if is_clean_arc else 1.5
    diags = [math.hypot(ne["bbox"][2] - ne["bbox"][0], ne["bbox"][3] - ne["bbox"][1]) for ne in node_entries]
    clockwise = bool(scene_spec.get("clockwise", True))

    r_req = float(scene_spec.get("radius_bl", 0.0)) * bond_len
    if r_req <= 1e-3:
        r_req = (3.2 if is_clean_arc else 4.2) * bond_len
        for k in range(n_cyc):
            kn = (k + 1) % n_cyc
            da = abs((angles_deg[kn] - angles_deg[k]) % 360.0)
            da = min(da, 360.0 - da)
            sin_half = max(0.18, math.sin(math.radians(0.5 * da)))
            pad_diag = (1.7 if is_clean_arc else 2.6) * bond_len
            needed = (0.5 * (diags[k] + diags[kn]) + pad_diag) / (2.0 * sin_half)
            r_req = max(r_req, needed)

    # Dynamically grow r_req until every step arc clears both endpoint boxes
    for _ in range(40):
        all_ok = True
        for k in range(n_cyc):
            kn = (k + 1) % n_cyc
            a0 = angles_deg[k]
            a1 = angles_deg[kn]
            sweep = ((a1 - a0) % 360.0) if clockwise else ((a0 - a1) % 360.0)
            if sweep <= 1e-3:
                sweep = 360.0 / n_cyc
            b0_r = node_entries[k]["bbox"]
            b1_r = node_entries[kn]["bbox"]
            w0_r, h0_r = b0_r[2] - b0_r[0], b0_r[3] - b0_r[1]
            w1_r, h1_r = b1_r[2] - b1_r[0], b1_r[3] - b1_r[1]
            cx0_r, cy0_r = r_req * math.cos(math.radians(a0)), r_req * math.sin(math.radians(a0))
            cx1_r, cy1_r = r_req * math.cos(math.radians(a1)), r_req * math.sin(math.radians(a1))
            ccw0, cw0 = _ray_box_exit_angles(cx0_r, cy0_r, w0_r, h0_r, r_req, clearance=arc_clearance)
            ccw1, cw1 = _ray_box_exit_angles(cx1_r, cy1_r, w1_r, h1_r, r_req, clearance=arc_clearance)
            pad_a0 = cw0 if clockwise else ccw0
            pad_a1 = ccw1 if clockwise else cw1
            if pad_a0 + pad_a1 + min_sweep_gap > sweep:
                all_ok = False
                break
        if all_ok:
            break
        r_req += 0.35 * bond_len

    mol_centers: Dict[int, Tuple[float, float]] = {}
    node_bboxes: List[Tuple[float, float, float, float]] = []
    titles = list(scene_spec.get("titles", []))

    for k, ne in enumerate(node_entries):
        ang = math.radians(angles_deg[k])
        cx_m = r_req * math.cos(ang)
        cy_m = r_req * math.sin(ang)
        b = ne["bbox"]
        if ne["kind"] == "mol":
            m_idx = ne["mol_idx"]
            asms[m_idx].translate(cx_m - 0.5 * (b[0] + b[2]), cy_m - 0.5 * (b[1] + b[3]))
            mol_centers[m_idx] = (cx_m, cy_m)
            nb = asms[m_idx].bbox(pad=0.15 * bond_len)
            node_bboxes.append(nb)
            if m_idx < len(titles) and titles[m_idx]:
                captions.append({
                    "text": str(titles[m_idx]),
                    "x": 0.5 * (nb[0] + nb[2]),
                    "y": nb[3] + 1.05 * label_size,
                    "justification": "Center",
                    "color_idx": 3,
                    "face": 1,
                    "size": max(11.5, label_size - 1.0),
                })
        else:
            sp_d = ne["spec"]
            tsz = float(sp_d.get("size", label_size + 0.5))
            def_node_col = "fg" if is_clean_arc else "section_navy"
            tcol = _resolve_col(sp_d.get("color", def_node_col), style, default=3 if is_clean_arc else 13)
            bw = b[2] - b[0]
            bh = b[3] - b[1]
            bx0, by0, bx1, by1 = cx_m - 0.5 * bw, cy_m - 0.5 * bh, cx_m + 0.5 * bw, cy_m + 0.5 * bh
            node_bboxes.append((bx0, by0, bx1, by1))
            if sp_d.get("box"):
                if sp_d.get("bg_color") and not is_clean_arc:
                    frames.append({
                        "kind": "rect",
                        "x0": bx0, "y0": by0, "x1": bx1, "y1": by1,
                        "color_idx": _resolve_col(sp_d["bg_color"], style, default=17),
                        "line_width": 0.0,
                        "fill_solid": True,
                        "z_layer": -10,
                        "rect_type": "RoundEdge Filled",
                        "corner_radius": 500,
                    })
                frames.append({
                    "kind": "rect",
                    "x0": bx0, "y0": by0, "x1": bx1, "y1": by1,
                    "color_idx": _resolve_col(sp_d.get("box_color", sp_d.get("color", "fg" if is_clean_arc else "frame_slate")), style, default=3 if is_clean_arc else 14),
                    "line_width": 1.0 if is_clean_arc else 1.4,
                    "z_layer": 0,
                    "rect_type": "RoundEdge",
                    "corner_radius": 450 if is_clean_arc else 500,
                })
            sub_y_off = -0.35 * label_size if sp_d.get("subtitle") else 0.0
            captions.append({
                "text": str(sp_d.get("text", "")),
                "x": cx_m,
                "y": cy_m + 0.34 * tsz + sub_y_off,
                "justification": "Center",
                "color_idx": tcol,
                "face": int(sp_d.get("face", 1)),
                "size": tsz,
            })
            if sp_d.get("subtitle"):
                captions.append({
                    "text": str(sp_d["subtitle"]),
                    "x": cx_m,
                    "y": cy_m + 0.34 * tsz + 0.95 * label_size,
                    "justification": "Center",
                    "color_idx": _resolve_col(sp_d.get("subtitle_color", "muted_gray"), style, default=11),
                    "size": max(10.5, label_size - 2.0),
                })

    steps = list(scene_spec.get("steps", []))
    tangential_io_list = list(scene_spec.get("tangential_io", []))
    arc_spans: List[Tuple[float, float, float, float]] = []

    for k in range(n_cyc):
        b0 = node_bboxes[k]
        b1 = node_bboxes[(k + 1) % n_cyc]
        c0 = (0.5 * (b0[0] + b0[2]), 0.5 * (b0[1] + b0[3]))
        c1 = (0.5 * (b1[0] + b1[2]), 0.5 * (b1[1] + b1[3]))
        a0 = angles_deg[k]
        a1 = angles_deg[(k + 1) % n_cyc]
        step_spec = steps[k] if k < len(steps) else {}
        acol = _resolve_col(step_spec.get("color", "fg"), style, default=3)

        ccw0, cw0 = _ray_box_exit_angles(c0[0], c0[1], b0[2] - b0[0], b0[3] - b0[1], r_req, clearance=arc_clearance)
        ccw1, cw1 = _ray_box_exit_angles(c1[0], c1[1], b1[2] - b1[0], b1[3] - b1[1], r_req, clearance=arc_clearance)

        if clockwise:
            sweep = (a1 - a0) % 360.0
            if sweep <= 1e-3:
                sweep = 360.0 / n_cyc
            s_deg = a0 + cw0
            e_deg = a0 + sweep - ccw1
            ang_size = -(e_deg - s_deg)
            mid_deg = 0.5 * (s_deg + e_deg)
        else:
            sweep = (a0 - a1) % 360.0
            if sweep <= 1e-3:
                sweep = 360.0 / n_cyc
            s_deg = a0 - ccw0
            e_deg = a0 - sweep + cw1
            ang_size = +(s_deg - e_deg)
            mid_deg = 0.5 * (s_deg + e_deg)

        arc_spans.append((s_deg, e_deg, mid_deg, sweep))
        tail = (r_req * math.cos(math.radians(s_deg)), r_req * math.sin(math.radians(s_deg)))
        head = (r_req * math.cos(math.radians(e_deg)), r_req * math.sin(math.radians(e_deg)))
        arrows.append({
            "tail": tail,
            "head": head,
            "center": (0.0, 0.0),
            "major_end": (r_req, 0.0),
            "minor_end": (0.0, r_req),
            "angular_size": round(ang_size, 2),
            "color_idx": acol,
            "head_type": "Full",
            "line_type": "Dashed" if step_spec.get("dashed") else "",
            "line_width": float(step_spec.get("line_width", default_lw)),
            "head_size": int(step_spec.get("head_size", 950)),
        })

        lbl = step_spec.get("label") or step_spec.get("reagent")
        if lbl:
            mid_r = math.radians(mid_deg)
            lbl_r = r_req + float(step_spec.get("label_offset_bl", 0.9)) * bond_len
            lx = lbl_r * math.cos(mid_r)
            ly = lbl_r * math.sin(mid_r) + 0.32 * label_size
            cs = math.cos(mid_r)
            just = "Left" if cs > 0.35 else ("Right" if cs < -0.35 else "Center")
            captions.append({
                "text": str(lbl),
                "x": lx,
                "y": ly,
                "justification": just,
                "color_idx": _resolve_col(step_spec.get("label_color", "fg"), style, default=3),
                "size": float(step_spec.get("label_size", max(11.5, label_size - 1.5))),
            })

        # Support inline step tangential substrate_in / product_out specs
        for io_dir in ("in", "out"):
            has_io = any(f"{io_dir}_{k_io}" in step_spec for k_io in ("label", "mol"))
            if has_io:
                tangential_io_list.append({
                    "step": k,
                    "kind": io_dir,
                    "label": step_spec.get(f"{io_dir}_label"),
                    "mol": step_spec.get(f"{io_dir}_mol"),
                    "color": step_spec.get(f"{io_dir}_color", "fg"),
                    "offset_bl": step_spec.get(f"{io_dir}_offset_bl"),
                })

    # Render tangential substrate_in / product_out curved arrows
    cw_sgn = 1.0 if clockwise else -1.0
    r_io = r_req + 0.18 * bond_len
    for io_sp in tangential_io_list:
        sk = int(io_sp.get("step", 0))
        if not (0 <= sk < len(arc_spans)):
            continue
        _, _, mid_deg, _ = arc_spans[sk]
        io_kind = str(io_sp.get("kind", "in")).lower()
        io_col = _resolve_col(io_sp.get("color", "fg"), style, default=3)
        kiss_deg = mid_deg + (-5.0 if io_kind == "in" else +5.0) * cw_sgn
        kiss_r = math.radians(kiss_deg)
        r_hat = (math.cos(kiss_r), math.sin(kiss_r))
        # Forward tangent along cycle direction
        t_hat = (-math.sin(kiss_r) * cw_sgn, math.cos(kiss_r) * cw_sgn)
        kiss_pt = (r_io * r_hat[0], r_io * r_hat[1])
        ext_rad = float(io_sp.get("offset_bl") or (1.65 if is_clean_arc else 2.2)) * bond_len
        ext_tan = (1.35 if is_clean_arc else 1.75) * bond_len
        if io_kind == "in":
            ext_pt = (kiss_pt[0] + r_hat[0] * ext_rad - t_hat[0] * ext_tan, kiss_pt[1] + r_hat[1] * ext_rad - t_hat[1] * ext_tan)
            p_tail, p_head = ext_pt, kiss_pt
            curv_io = -0.26 * cw_sgn
        else:
            ext_pt = (kiss_pt[0] + r_hat[0] * ext_rad + t_hat[0] * ext_tan, kiss_pt[1] + r_hat[1] * ext_rad + t_hat[1] * ext_tan)
            p_tail, p_head = kiss_pt, ext_pt
            curv_io = -0.26 * cw_sgn

        arr_io, apex_io, out_io = build_curved_arrow_spec(
            p_tail, p_head, curvature=curv_io, color_idx=io_col, line_width=default_lw if is_clean_arc else 1.45, head_size=880
        )
        arrows.append(arr_io)

        io_mol = io_sp.get("mol")
        if io_mol is not None and 0 <= int(io_mol) < len(asms):
            mi_io = int(io_mol)
            bm = asms[mi_io].bbox(pad=0.25 * bond_len)
            half_ext = 0.5 * (abs((bm[2] - bm[0]) * r_hat[0]) + abs((bm[3] - bm[1]) * r_hat[1])) + 0.45 * bond_len
            mc_io = (ext_pt[0] + r_hat[0] * half_ext, ext_pt[1] + r_hat[1] * half_ext)
            asms[mi_io].translate(mc_io[0] - 0.5 * (bm[0] + bm[2]), mc_io[1] - 0.5 * (bm[1] + bm[3]))
            nb_io = asms[mi_io].bbox(pad=0.15 * bond_len)
            if mi_io < len(titles) and titles[mi_io]:
                captions.append({
                    "text": str(titles[mi_io]),
                    "x": 0.5 * (nb_io[0] + nb_io[2]),
                    "y": nb_io[3] + 1.05 * label_size,
                    "justification": "Center",
                    "color_idx": io_col,
                    "face": 1,
                    "size": max(11.0, label_size - 1.5),
                })

        if io_sp.get("label"):
            if io_mol is not None:
                lbl_side = str(io_sp.get("label_side", "out")).lower()
                out_dot = out_io[0] * r_hat[0] + out_io[1] * r_hat[1]
                use_convex = (out_dot < 0.0) if lbl_side == "in" else (out_dot >= 0.0)
                if use_convex:
                    side_dir = out_io
                    anchor_io = apex_io
                    off_io = float(io_sp.get("label_offset_bl", 0.45)) * bond_len
                else:
                    side_dir = (-out_io[0], -out_io[1])
                    anchor_io = (0.5 * (p_tail[0] + p_head[0]), 0.5 * (p_tail[1] + p_head[1]))
                    off_io = float(io_sp.get("label_offset_bl", 0.50)) * bond_len
                lx_io = anchor_io[0] + side_dir[0] * off_io + float(io_sp.get("label_dx_bl", 0.0)) * bond_len
                ly_io = anchor_io[1] + side_dir[1] * off_io + float(io_sp.get("label_dy_bl", 0.0)) * bond_len + 0.32 * label_size
                just_io = "Left" if side_dir[0] > 0.25 else ("Right" if side_dir[0] < -0.25 else "Center")
            else:
                lx_io = ext_pt[0] + r_hat[0] * 0.35 * bond_len + float(io_sp.get("label_dx_bl", 0.0)) * bond_len
                ly_io = ext_pt[1] + r_hat[1] * 0.35 * bond_len + float(io_sp.get("label_dy_bl", 0.0)) * bond_len + 0.35 * label_size
                just_io = "Left" if r_hat[0] > 0.30 else ("Right" if r_hat[0] < -0.30 else "Center")
            captions.append({
                "text": str(io_sp["label"]),
                "x": lx_io,
                "y": ly_io,
                "justification": just_io,
                "color_idx": io_col,
                "face": 1,
                "size": max(11.0, label_size - 1.5),
            })

    # Optional center caption inside catalytic ring (e.g. "Cu(I)/Cu(II)" or "Au(I) Cycle")
    if scene_spec.get("center_label"):
        c_txt = str(scene_spec["center_label"])
        c_sz = float(scene_spec.get("center_size", label_size))
        n_lines = max(1, len(c_txt.splitlines()))
        line_h = 1.18 * c_sz
        captions.append({
            "text": c_txt,
            "x": 0.0,
            "y": 0.35 * c_sz - 0.5 * (n_lines - 1) * line_h,
            "justification": "Center",
            "color_idx": _resolve_col(scene_spec.get("center_color", "fg" if is_clean_arc else "section_navy"), style, default=3 if is_clean_arc else 13),
            "face": 1,
            "size": c_sz,
        })

    # Optional side branches (e.g. competing dashed elimination pathway out of an intermediate)
    for sb in scene_spec.get("side_branches", []):
        from_i = int(sb.get("from_mol", 0))
        to_i = int(sb.get("to_mol", -1))
        if from_i not in mol_centers:
            continue
        ang_d = float(sb.get("direction_deg", -45.0))
        ang_r = math.radians(ang_d)
        ux, uy = math.cos(ang_r), math.sin(ang_r)
        b_from = asms[from_i].bbox(pad=0.25 * bond_len)
        cx_f, cy_f = 0.5 * (b_from[0] + b_from[2]), 0.5 * (b_from[1] + b_from[3])
        exit_dist = max(abs(0.5 * (b_from[2] - b_from[0]) * ux), abs(0.5 * (b_from[3] - b_from[1]) * uy), 0.7 * bond_len) + 0.5 * bond_len
        t_pt = (cx_f + ux * exit_dist, cy_f + uy * exit_dist)
        dist_bl = float(sb.get("dist_bl", 3.6)) * bond_len

        if 0 <= to_i < len(asms):
            b_to = asms[to_i].bbox(pad=0.25 * bond_len)
            enter_dist = max(abs(0.5 * (b_to[2] - b_to[0]) * ux), abs(0.5 * (b_to[3] - b_to[1]) * uy), 0.7 * bond_len) + 0.5 * bond_len
            center_to = (t_pt[0] + ux * (dist_bl + enter_dist), t_pt[1] + uy * (dist_bl + enter_dist))
            asms[to_i].translate(
                center_to[0] - 0.5 * (b_to[0] + b_to[2]),
                center_to[1] - 0.5 * (b_to[1] + b_to[3]),
            )
            h_pt = (center_to[0] - ux * enter_dist, center_to[1] - uy * enter_dist)
            if to_i < len(titles) and titles[to_i]:
                nb_t = asms[to_i].bbox(pad=0.15 * bond_len)
                captions.append({
                    "text": str(titles[to_i]),
                    "x": 0.5 * (nb_t[0] + nb_t[2]),
                    "y": nb_t[3] + 1.05 * label_size,
                    "justification": "Center",
                    "color_idx": _resolve_col(sb.get("color", "muted_gray"), style, default=11),
                    "face": 1,
                    "size": max(11.0, label_size - 1.5),
                })
        else:
            h_pt = (t_pt[0] + ux * dist_bl, t_pt[1] + uy * dist_bl)

        sb_col = _resolve_col(sb.get("color", "optimal_red"), style, default=19)
        is_dashed = (sb.get("style", "dashed") == "dashed") or bool(sb.get("dashed", False))
        arr_d: Dict[str, Any] = {
            "tail": t_pt,
            "head": h_pt,
            "color_idx": sb_col,
            "head_type": "Full",
            "line_type": "Dashed" if is_dashed else "",
            "line_width": float(sb.get("line_width", 1.5)),
        }
        is_blocked_sb = bool(sb.get("blocked") or sb.get("style") == "no_go" or sb.get("failed") or sb.get("cross"))
        if is_blocked_sb:
            arr_d["slash_lines"] = make_no_go_slashes(t_pt, h_pt)
        arrows.append(arr_d)

        if sb.get("label"):
            l_sz = max(11.0, label_size - 1.8)
            sp_sb = parse_rich_text(str(sb["label"]), default_size=l_sz, style=style)
            _, lh_sb = estimate_spans_width_height(sp_sb, default_size=l_sz)
            # Default: place label cleanly ABOVE nearly-horizontal arrows so it avoids molecule titles below
            px_perp, py_perp = (-uy, ux)
            want_below = str(sb.get("label_side", "above")).lower() == "below"
            if (want_below and py_perp < 0) or ((not want_below) and py_perp > 0):
                px_perp, py_perp = -px_perp, -py_perp
            extra_sb = (8.5 if not want_below else 6.5) if is_blocked_sb else 0.0
            perp_dist = ((0.5 * lh_sb + 1.15 * l_sz) if want_below else (lh_sb + 0.55 * l_sz)) + extra_sb
            mx = 0.5 * (t_pt[0] + h_pt[0]) + px_perp * perp_dist + float(sb.get("label_dx_bl", 0.0)) * bond_len
            my = 0.5 * (t_pt[1] + h_pt[1]) + py_perp * perp_dist + float(sb.get("label_dy_bl", 0.0)) * bond_len
            captions.append({
                "text": str(sb["label"]),
                "x": mx,
                "y": my,
                "justification": "Center",
                "color_idx": sb_col,
                "size": l_sz,
            })

    return {"arrows": arrows, "captions": captions, "frames": frames, "dividers": dividers}
