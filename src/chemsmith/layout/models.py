"""Core 2D layout data models and selector helpers for ChemSmith."""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import Any, Dict, List, Optional, Set, Tuple

from ..core.ir import ChemIR
from ..core.rich_text import (
    estimate_spans_bbox,
    estimate_spans_width_height,
    parse_atom_label,
    parse_rich_text,
    resolve_atom_label_layout,
)
from ..scaffolds import default_scaffold_registry


@dataclass
class SphereGraphic:
    label: str
    cx: float
    cy: float
    radius: float
    color_idx: int
    text_color_idx: int
    attach_atom_id: str  # atom bonded to sphere (e.g. glycosidic O)
    display_link: str = ""
    link_color_idx: Optional[int] = None


@dataclass
class BoxGraphic:
    x0: float
    y0: float
    x1: float
    y1: float
    caption: str
    caption_xy: Tuple[float, float]
    rounded: bool = True
    color_idx: int = 3


@dataclass
class AtomHaloGraphic:
    """Soft circular highlight halo behind a semantic atom center."""

    cx: float
    cy: float
    radius: float
    color_idx: int = 12


@dataclass
class AssembledMolecule:
    """Complete 2D layout ready for CDXML emission."""

    ir: ChemIR
    nodes: Dict[str, Dict[str, Any]]           # atom_id -> {id, element, charge, x, y, node_type, fragment_data, color_idx, num_h}
    bonds: List[Dict[str, Any]]                # [{id, b, e, order, display, color_idx, z_boost, crossing_bonds}]
    spheres: List[SphereGraphic] = field(default_factory=list)
    boxes: List[BoxGraphic] = field(default_factory=list)
    halos: List[AtomHaloGraphic] = field(default_factory=list)
    extra_lines: List[Dict[str, Any]] = field(default_factory=list)
    graphics: List[Dict[str, Any]] = field(default_factory=list)
    captions: List[Dict[str, Any]] = field(default_factory=list)
    diagnostics: List[Dict[str, Any]] = field(default_factory=list)
    ball_stitch_info: Optional[Dict[str, Any]] = None
    energy_report: Optional[Dict[str, Any]] = None
    affiliated_assemblies: List["AssembledMolecule"] = field(default_factory=list)
    skip_identity_gate: bool = False

    def bbox(self, pad: float = 12.0) -> Tuple[float, float, float, float]:
        xs: List[float] = []
        ys: List[float] = []
        nbr_xs_map: Dict[str, List[float]] = {}
        nbr_angs_map: Dict[str, List[float]] = {}
        for bd in self.bonds:
            b_id, e_id = bd["b"], bd["e"]
            if b_id in self.nodes and e_id in self.nodes:
                nb_n, ne_n = self.nodes[b_id], self.nodes[e_id]
                nbr_xs_map.setdefault(b_id, []).append(float(ne_n["x"]))
                nbr_xs_map.setdefault(e_id, []).append(float(nb_n["x"]))
                nbr_angs_map.setdefault(b_id, []).append(math.atan2(ne_n["y"] - nb_n["y"], ne_n["x"] - nb_n["x"]))
                nbr_angs_map.setdefault(e_id, []).append(math.atan2(nb_n["y"] - ne_n["y"], nb_n["x"] - ne_n["x"]))
        for nid, n in self.nodes.items():
            xs.append(n["x"])
            ys.append(n["y"])
            if n.get("fragment_data"):
                tl = n["fragment_data"]["text_layout"]
                w = max(14.0, len(n["fragment_data"]["label"]) * 8.5)
                if tl["justification"] == "Right":
                    xs.extend([tl["x"] - w, tl["x"]])
                else:
                    xs.extend([tl["x"], tl["x"] + w])
                ys.extend([tl["y"] - 11.0, tl["y"] + 4.0])
            elif (n.get("custom_text") or n.get("explicit_label")) and not n.get("suppress_label"):
                disp_lbl, just, tx, ty = resolve_atom_label_layout(
                    n, nbr_xs_map.get(nid, []), bond_len=25.2, label_size=14.0
                )
                tw = estimate_spans_width_height(parse_atom_label(disp_lbl, default_size=14.0), default_size=14.0)[0]
                if just == "Right":
                    xs.extend([tx - tw, tx])
                else:
                    xs.extend([tx, tx + tw])
                ys.extend([ty - 11.0, ty + 4.0])
            rad_v = int(n.get("radical", 0) or 0)
            if rad_v >= 1 and n.get("node_type") != "Fragment":
                n_angs = nbr_angs_map.get(nid, [])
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
                has_lbl = bool(
                    n.get("custom_text")
                    or n.get("explicit_label")
                    or int(n.get("element", 6)) != 6
                    or int(n.get("charge") or 0) != 0
                    or int(n.get("isotope") or 0) != 0
                    or len(n_angs) == 0
                )
                dot_dist = (0.52 * 25.2) if has_lbl else max(5.5, min(6.5, 0.24 * 25.2))
                rx = float(n["x"]) + dot_dist * math.cos(open_ang)
                ry = float(n["y"]) + dot_dist * math.sin(open_ang)
                rad_pad = 0.35 * 14.0 + (2.1 if rad_v >= 2 else 0.0)
                xs.extend([rx - rad_pad, rx + rad_pad])
                ys.extend([ry - rad_pad, ry + rad_pad])
        for sp in self.spheres:
            xs.extend([sp.cx - sp.radius, sp.cx + sp.radius])
            ys.extend([sp.cy - sp.radius, sp.cy + sp.radius])
        for bx in self.boxes:
            xs.extend([bx.x0, bx.x1])
            ys.extend([bx.y0, bx.y1])
        for hl in self.halos:
            xs.extend([hl.cx - hl.radius, hl.cx + hl.radius])
            ys.extend([hl.cy - hl.radius, hl.cy + hl.radius])
        for ln in self.extra_lines:
            xs.extend([ln["p1"][0], ln["p2"][0]])
            ys.extend([ln["p1"][1], ln["p2"][1]])
        for gr in self.graphics:
            if "center" in gr:
                r_g = float(gr.get("radius", 0.0) or 0.0)
                xs.extend([gr["center"][0] - r_g, gr["center"][0] + r_g])
                ys.extend([gr["center"][1] - r_g, gr["center"][1] + r_g])
            if "tip" in gr:
                xs.append(gr["tip"][0])
                ys.append(gr["tip"][1])
            if "p1" in gr and "p2" in gr:
                p1_g, p2_g = gr["p1"], gr["p2"]
                xs.extend([p1_g[0], p2_g[0]])
                ys.extend([p1_g[1], p2_g[1]])
                if gr.get("kind") == "bracket":
                    lip_pt = max(4.5, min(10.0, float(gr.get("lip_size", 60.0)) / 9.0))
                    dx_b, dy_b = p2_g[0] - p1_g[0], p2_g[1] - p1_g[1]
                    L_b = math.hypot(dx_b, dy_b)
                    if L_b > 1e-4:
                        nx_b, ny_b = -dy_b / L_b, dx_b / L_b
                        xs.extend([p1_g[0] + nx_b * lip_pt, p2_g[0] + nx_b * lip_pt])
                        ys.extend([p1_g[1] + ny_b * lip_pt, p2_g[1] + ny_b * lip_pt])
        for cap in self.captions:
            sz_c = float(cap.get("size", 14.0))
            fc_c = int(cap.get("face", 0))
            cidx_c = int(cap.get("color_idx", 3))
            sp_c = parse_rich_text(cap["text"], default_color_idx=cidx_c, default_size=sz_c, default_face=fc_c)
            cb = estimate_spans_bbox(sp_c, float(cap["x"]), float(cap["y"]), cap.get("justification", "Center"), sz_c)
            xs.extend([cb[0], cb[2]])
            ys.extend([cb[1], cb[3]])
        for child in self.affiliated_assemblies:
            cx0, cy0, cx1, cy1 = child.bbox(pad=0.0)
            xs.extend([cx0, cx1])
            ys.extend([cy0, cy1])
        if not xs:
            return (0.0, 0.0, 100.0, 100.0)
        return (min(xs) - pad, min(ys) - pad, max(xs) + pad, max(ys) + pad)

    def translate(self, dx: float, dy: float) -> None:
        for n in self.nodes.values():
            n["x"] += dx
            n["y"] += dy
            fd = n.get("fragment_data")
            if fd:
                fd["text_layout"]["x"] += dx
                fd["text_layout"]["y"] += dy
                for inn in fd["inner_nodes"]:
                    inn["x"] += dx
                    inn["y"] += dy
        for sp in self.spheres:
            sp.cx += dx
            sp.cy += dy
        for bx in self.boxes:
            bx.x0 += dx
            bx.x1 += dx
            bx.y0 += dy
            bx.y1 += dy
            bx.caption_xy = (bx.caption_xy[0] + dx, bx.caption_xy[1] + dy)
        for hl in self.halos:
            hl.cx += dx
            hl.cy += dy
        for ln in self.extra_lines:
            ln["p1"] = (ln["p1"][0] + dx, ln["p1"][1] + dy)
            ln["p2"] = (ln["p2"][0] + dx, ln["p2"][1] + dy)
        for gr in self.graphics:
            if "center" in gr:
                gr["center"] = (gr["center"][0] + dx, gr["center"][1] + dy)
            if "tip" in gr:
                gr["tip"] = (gr["tip"][0] + dx, gr["tip"][1] + dy)
            if "p1" in gr:
                gr["p1"] = (gr["p1"][0] + dx, gr["p1"][1] + dy)
            if "p2" in gr:
                gr["p2"] = (gr["p2"][0] + dx, gr["p2"][1] + dy)
        for cap in self.captions:
            cap["x"] = float(cap["x"]) + dx
            cap["y"] = float(cap["y"]) + dy
        if self.ball_stitch_info:
            for item in self.ball_stitch_info.get("balls", []):
                # Legend node coordinates shifted in place since they live in self.nodes!
                pass
        for child in self.affiliated_assemblies:
            child.translate(dx, dy)


@dataclass
class AssembledScene:
    """Multi-molecule scene (single molecule, reaction scheme, tables, cycles, or composites)."""

    style: Dict[str, Any]
    molecules: List[AssembledMolecule] = field(default_factory=list)
    arrows: List[Dict[str, Any]] = field(default_factory=list)
    captions: List[Dict[str, Any]] = field(default_factory=list)
    frames: List[Dict[str, Any]] = field(default_factory=list)
    dividers: List[Dict[str, Any]] = field(default_factory=list)
    graphics: List[Dict[str, Any]] = field(default_factory=list)
    meta: Dict[str, Any] = field(default_factory=dict)




def _resolve_color_idx(color_spec: Any, style: Dict[str, Any], default: int = 3) -> int:
    if isinstance(color_spec, int):
        return color_spec
    if isinstance(color_spec, str):
        cidx = style.get("color_indices", {}).get(color_spec)
        if cidx is not None:
            return int(cidx)
    return default


def _expand_subgraph_selector(selectors: List[str], ir: ChemIR) -> Set[str]:
    selected: Set[str] = set()
    motif_atom_sets: Dict[str, Set[str]] = {}
    motif_c1_ids: Dict[str, str] = {}
    for m in ir.motifs:
        rid = m.params.get("residue_id")
        if rid:
            motif_atom_sets[rid] = set(m.atom_map.values())
            if "C1" in m.atom_map:
                motif_c1_ids[rid] = m.atom_map["C1"]

    def _prefix_of(sel: str) -> Optional[str]:
        if sel.endswith(".*"):
            return sel[:-2]
        if sel.endswith(".glycosyl"):
            return sel[:-9]
        return None

    # Also allow selecting auto-matched scaffold match_ids (e.g. "fur_1.*", "pyr_1.*", "fur_1.glycosyl") on SMILES ChemIR
    prefixes = [p for p in (_prefix_of(s) for s in selectors) if p is not None]
    if any(p not in motif_atom_sets for p in prefixes):
        for _, sm in default_scaffold_registry().match_all(ir):
            motif_atom_sets.setdefault(sm.match_id, set(sm.core_atom_ids))
            if "C1" in sm.atom_map:
                motif_c1_ids.setdefault(sm.match_id, sm.atom_map["C1"])

    adj: Dict[str, List[str]] = {a.id: [] for a in ir.atoms}
    for b in ir.bonds:
        adj[b.a].append(b.b)
        adj[b.b].append(b.a)
    el_map = {a.id: a.element for a in ir.atoms}

    def _outside_component(start: str, blocked: Set[str]) -> Set[str]:
        comp: Set[str] = set()
        q = [start]
        while q:
            c = q.pop()
            if c in comp or c in blocked:
                continue
            comp.add(c)
            for nb in adj.get(c, []):
                if nb not in comp and nb not in blocked:
                    q.append(nb)
        return comp

    all_ids = {a.id for a in ir.atoms}
    for sel in selectors:
        if sel in all_ids:
            selected.add(sel)
            continue
        prefix = _prefix_of(sel)
        if prefix and prefix in motif_atom_sets:
            core_set = set(motif_atom_sets[prefix])
            other_cores: Set[str] = set()
            for k, v in motif_atom_sets.items():
                if k != prefix:
                    other_cores |= v

            # Identify non-sugar aglycone stop atom at C1 when no second sugar scaffold exists
            aglycone_stop: Optional[str] = None
            if not other_cores and prefix in motif_c1_ids:
                c1_id = motif_c1_ids[prefix]
                c1_exos = [nb for nb in adj.get(c1_id, []) if nb not in core_set]
                cand_stops: List[Tuple[int, int, str]] = []
                for nb in c1_exos:
                    comp = _outside_component(nb, core_set)
                    # Do not cut across intramolecular rings returning to another atom of core_set
                    if any(any(c2 in core_set and c2 != c1_id for c2 in adj.get(x, [])) for x in comp):
                        continue
                    el_nb = el_map.get(nb, "C")
                    has_f = any(el_map.get(x) == "F" for x in comp)
                    is_gly_bridge = 1 if (el_nb in ("O", "S", "N") and len(adj.get(nb, [])) >= 2) else 0
                    no_f_prio = 0 if has_f else 1
                    cand_stops.append((is_gly_bridge, no_f_prio * 100 + len(comp), nb))
                if cand_stops:
                    cand_stops.sort(reverse=True)
                    aglycone_stop = cand_stops[0][2]

            queue = list(core_set)
            visited: Set[str] = set()
            while queue:
                cur = queue.pop()
                if cur in visited or cur in other_cores or cur == aglycone_stop:
                    continue
                if cur not in core_set and any(nb in other_cores for nb in adj[cur]):
                    continue
                visited.add(cur)
                for nb in adj[cur]:
                    if nb not in visited and nb not in other_cores and nb != aglycone_stop:
                        queue.append(nb)
            selected |= visited
    return selected


