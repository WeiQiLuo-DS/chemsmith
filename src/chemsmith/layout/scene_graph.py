"""Composable Box / Row / Col / Grid scene graph primitives and arrow builders."""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Any, Dict, List, Optional, Sequence, Tuple, Union

from .models import AssembledScene, _resolve_color_idx
from .scene_primitives import (
    make_no_go_slashes,
    scene_bbox,
    translate_scene,
)


@dataclass
class Box:
    """Layout wrapper around an AssembledScene fragment with cached alignment helpers."""

    scene: AssembledScene
    style: Dict[str, Any]
    meta: Optional[Dict[str, Any]] = None

    def full_bbox(self, pad: float = 0.0) -> Tuple[float, float, float, float]:
        return scene_bbox(self.scene, self.style, pad=pad)

    def card_bbox(self) -> Tuple[float, float, float, float]:
        """Return base card bbox (ignoring z_layer >= 2 pill overhangs) or full_bbox."""
        base_frs = [
            fr
            for fr in self.scene.frames
            if fr.get("kind") == "rect" and int(fr.get("z_layer", 0)) <= 0
        ]
        if base_frs:
            return (
                min(float(f["x0"]) for f in base_frs),
                min(float(f["y0"]) for f in base_frs),
                max(float(f["x1"]) for f in base_frs),
                max(float(f["y1"]) for f in base_frs),
            )
        return self.full_bbox(pad=0.0)

    @property
    def width(self) -> float:
        b = self.card_bbox()
        return b[2] - b[0]

    @property
    def height(self) -> float:
        b = self.card_bbox()
        return b[3] - b[1]

    def anchor(self, pos: str = "center") -> Tuple[float, float]:
        x0, y0, x1, y1 = self.card_bbox()
        cx, cy = 0.5 * (x0 + x1), 0.5 * (y0 + y1)
        p = (pos or "center").lower()
        if p == "left":
            return (x0, cy)
        if p == "right":
            return (x1, cy)
        if p == "top":
            return (cx, y0)
        if p == "bottom":
            return (cx, y1)
        return (cx, cy)

    def translate(self, dx: float, dy: float) -> "Box":
        if abs(dx) > 1e-9 or abs(dy) > 1e-9:
            translate_scene(self.scene, dx, dy)
        return self

    def expand_base_frames(self, target_w: float, target_h: float) -> None:
        """Expand base card rects cleanly to uniform grid cell width/height."""
        base_frs = [
            fr
            for fr in self.scene.frames
            if fr.get("kind") == "rect" and int(fr.get("z_layer", 0)) <= 0
        ]
        if not base_frs:
            return
        fx0 = min(float(fr["x0"]) for fr in base_frs)
        fy0 = min(float(fr["y0"]) for fr in base_frs)
        fx1 = max(float(fr["x1"]) for fr in base_frs)
        fy1 = max(float(fr["y1"]) for fr in base_frs)
        cw, ch = fx1 - fx0, fy1 - fy0
        dw = max(0.0, target_w - cw)
        dh = max(0.0, target_h - ch)
        if dw <= 1e-6 and dh <= 1e-6:
            return
        has_left = any(c.get("justification") == "Left" for c in self.scene.captions)
        if has_left:
            nx0, nx1 = fx0, fx1 + dw
        else:
            nx0, nx1 = fx0 - 0.5 * dw, fx1 + 0.5 * dw
        ny0, ny1 = fy0 - 0.5 * dh, fy1 + 0.5 * dh
        for fr in base_frs:
            if (
                abs(float(fr["x0"]) - fx0) <= 0.5
                and abs(float(fr["y0"]) - fy0) <= 0.5
                and abs(float(fr["x1"]) - fx1) <= 0.5
                and abs(float(fr["y1"]) - fy1) <= 0.5
            ):
                fr["x0"], fr["y0"], fr["x1"], fr["y1"] = nx0, ny0, nx1, ny1


def build_arrow_dicts(
    conn: Dict[str, Any],
    tail_pt: Tuple[float, float],
    head_pt: Tuple[float, float],
    style: Dict[str, Any],
) -> List[Dict[str, Any]]:
    """Build 1 arrow (or 2 parallel opposing HalfLeft equilibrium shafts) for any connector spec."""
    a_style = str(conn.get("style", conn.get("arrow_style", "solid"))).lower()
    if a_style == "retro":
        a_style = "retrosynthetic"
    acol = _resolve_color_idx(conn.get("color", "fg"), style, default=3)
    lw = float(conn.get("line_width", 1.5))

    if a_style == "equilibrium":
        dx, dy = head_pt[0] - tail_pt[0], head_pt[1] - tail_pt[1]
        length = math.hypot(dx, dy) or 1.0
        nx, ny = dy / length, -dx / length
        sep = 0.5 * float(conn.get("equilibrium_gap_pt", 3.2))
        return [
            {
                "tail": (tail_pt[0] + nx * sep, tail_pt[1] + ny * sep),
                "head": (head_pt[0] + nx * sep, head_pt[1] + ny * sep),
                "color_idx": acol,
                "head_type": "HalfLeft",
                "tail_type": "",
                "line_width": lw,
            },
            {
                "tail": (head_pt[0] - nx * sep, head_pt[1] - ny * sep),
                "head": (tail_pt[0] - nx * sep, tail_pt[1] - ny * sep),
                "color_idx": acol,
                "head_type": "HalfLeft",
                "tail_type": "",
                "line_width": lw,
            },
        ]

    arr_d: Dict[str, Any] = {
        "tail": tail_pt,
        "head": head_pt,
        "color_idx": acol,
        "head_type": conn.get("type", "Full"),
        "line_width": lw,
    }
    is_no_go = (
        a_style in ("no_go", "no_go_cross")
        or bool(conn.get("failed"))
        or bool(conn.get("cross"))
    )
    if a_style == "dashed":
        arr_d["line_type"] = "Dashed"
    elif a_style == "retrosynthetic":
        arr_d["arrow_style"] = "Angle"
        arr_d["shaft_spacing"] = int(conn.get("shaft_spacing", 320))
    elif a_style == "hollow":
        arr_d["arrow_style"] = "Hollow"
        arr_d["shaft_spacing"] = int(conn.get("shaft_spacing", 800))
    elif a_style == "continuum":
        arr_d["tail_type"] = "Full"
        arr_d["head_type"] = "Full"
        arr_d["line_width"] = float(conn.get("line_width", 1.8))
    if is_no_go:
        arr_d["no_go"] = "Cross"
        arr_d["line_type"] = "Dashed" if conn.get("dashed", False) else arr_d.get("line_type", "")
        arr_d["slash_lines"] = make_no_go_slashes(tail_pt, head_pt)
    return [arr_d]


def layout_row(
    boxes: Sequence[Box],
    gap: float = 40.0,
    align: str = "center",
) -> List[Tuple[float, float, float, float]]:
    """Arrange boxes left-to-right starting at x=0 and return placed full bboxes."""
    cur_x = 0.0
    out_bboxes: List[Tuple[float, float, float, float]] = []
    al = (align or "center").lower()
    for bx in boxes:
        sb = bx.full_bbox(pad=0.0)
        cb = bx.card_bbox()
        if al == "top":
            dy = -cb[1]
        elif al == "bottom":
            dy = -cb[3]
        else:
            dy = -0.5 * (cb[1] + cb[3])
        bx.translate(cur_x - sb[0], dy)
        nb = bx.full_bbox(pad=0.0)
        out_bboxes.append(nb)
        cur_x = nb[2] + gap
    return out_bboxes


def layout_col(
    boxes: Sequence[Box],
    gap: float = 40.0,
    align: str = "center",
) -> List[Tuple[float, float, float, float]]:
    """Arrange boxes top-to-bottom starting at y=0 and return placed full bboxes."""
    cur_y = 0.0
    out_bboxes: List[Tuple[float, float, float, float]] = []
    al = (align or "center").lower()
    for bx in boxes:
        sb = bx.full_bbox(pad=0.0)
        cb = bx.card_bbox()
        if al == "left":
            dx = -cb[0]
        elif al == "right":
            dx = -cb[2]
        else:
            dx = -0.5 * (cb[0] + cb[2])
        bx.translate(dx, cur_y - sb[1])
        nb = bx.full_bbox(pad=0.0)
        out_bboxes.append(nb)
        cur_y = nb[3] + gap
    return out_bboxes


def layout_grid(
    boxes: Sequence[Box],
    cols: int = 2,
    col_gap: float = 40.0,
    row_gap: float = 40.0,
    equal_size: Union[bool, str] = True,
    card_specs: Optional[Sequence[Optional[Dict[str, Any]]]] = None,
    wrap_card_fn: Any = None,
) -> List[Tuple[float, float, float, float]]:
    """Arrange boxes in a grid with optional uniform sizing (True | 'row_col' | False)."""
    if not boxes:
        return []
    n_cols = max(1, int(cols))
    n_rows = math.ceil(len(boxes) / float(n_cols))
    eq_row_col = isinstance(equal_size, str) and equal_size.strip().lower() == "row_col"
    eq_on = eq_row_col or bool(equal_size)

    style0 = boxes[0].style
    bond_len = float(style0.get("bond_length", 25.2))
    label_size = float(style0.get("label_size", 14.0))

    cell_dims: List[Tuple[float, float]] = []
    for idx, bx in enumerate(boxes):
        sb = bx.full_bbox(pad=0.0)
        w_in, h_in = sb[2] - sb[0], sb[3] - sb[1]
        csp = card_specs[idx] if (card_specs and idx < len(card_specs)) else None
        if csp:
            px_c = float(csp.get("pad_x_bl", 0.9)) * bond_len
            pt_c = float(csp.get("pad_top_bl", 1.1)) * bond_len
            pb_c = float(csp.get("pad_bot_bl", 0.65)) * bond_len
            w_tot = max(w_in + 2.0 * px_c, float(csp.get("min_width_bl", 0.0)) * bond_len)
            h_tot = max(h_in + pt_c + pb_c, float(csp.get("min_height_bl", 0.0)) * bond_len)
        else:
            w_tot, h_tot = w_in, h_in
        cell_dims.append((w_tot, h_tot))

    col_ws = [
        max((cell_dims[r * n_cols + c][0] for r in range(n_rows) if (r * n_cols + c) < len(boxes)), default=100.0)
        for c in range(n_cols)
    ]
    row_hs = [
        max((cell_dims[r * n_cols + c][1] for c in range(n_cols) if (r * n_cols + c) < len(boxes)), default=100.0)
        for r in range(n_rows)
    ]
    if eq_on and not eq_row_col:
        max_w = max(col_ws)
        max_h = max(row_hs)
        col_ws = [max_w] * n_cols
        row_hs = [max_h] * n_rows

    for idx, bx in enumerate(boxes):
        r_i, c_i = idx // n_cols, idx % n_cols
        csp = card_specs[idx] if (card_specs and idx < len(card_specs)) else None
        if csp and wrap_card_fn is not None:
            c_opt = dict(csp)
            if eq_on:
                c_opt["fixed_width"] = col_ws[c_i]
                c_opt["fixed_height"] = row_hs[r_i]
            wrap_card_fn(bx.scene, c_opt, bx.style, bond_len, label_size)
        elif eq_on:
            bx.expand_base_frames(col_ws[c_i], row_hs[r_i])

    col_x0s: List[float] = [0.0]
    for c_i in range(n_cols - 1):
        col_x0s.append(col_x0s[-1] + col_ws[c_i] + col_gap)
    row_y0s: List[float] = [0.0]
    for r_i in range(n_rows - 1):
        row_y0s.append(row_y0s[-1] + row_hs[r_i] + row_gap)

    out_bboxes: List[Tuple[float, float, float, float]] = []
    for idx, bx in enumerate(boxes):
        r_i, c_i = idx // n_cols, idx % n_cols
        ref_b = bx.card_bbox()
        cell_cx = col_x0s[c_i] + 0.5 * col_ws[c_i]
        cell_cy = row_y0s[r_i] + 0.5 * row_hs[r_i]
        dx_c = cell_cx - 0.5 * (ref_b[0] + ref_b[2])
        dy_c = cell_cy - 0.5 * (ref_b[1] + ref_b[3])
        bx.translate(dx_c, dy_c)
        out_bboxes.append((ref_b[0] + dx_c, ref_b[1] + dy_c, ref_b[2] + dx_c, ref_b[3] + dy_c))
    return out_bboxes


def merge_boxes(boxes: Sequence[Box], style: Dict[str, Any]) -> AssembledScene:
    """Merge placed Boxes into one AssembledScene without losing layers."""
    merged = AssembledScene(style=dict(style))
    for bx in boxes:
        sc = bx.scene
        merged.molecules.extend(sc.molecules)
        merged.arrows.extend(sc.arrows)
        merged.captions.extend(sc.captions)
        merged.frames.extend(sc.frames)
        merged.dividers.extend(sc.dividers)
        merged.graphics.extend(sc.graphics)
    return merged
