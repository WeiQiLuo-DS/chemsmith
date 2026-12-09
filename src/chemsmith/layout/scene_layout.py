"""Unified scene assembler supporting all 10 semantic layouts plus composable row/col/grid boxes."""

from __future__ import annotations

import math
import re
from typing import Any, Dict, List, Optional, Sequence, Tuple

from ..core.ir import ChemIR, DisplayIntent, normalize_and_validate_scene
from ..core.rich_text import estimate_spans_width_height, parse_rich_text
from ..packs import PackBundle, load_packs
from ..scaffolds import default_scaffold_registry
from .core_align import align_common_cores_across_molecules
from .models import AssembledMolecule, AssembledScene, _resolve_color_idx
from .mol_assembler import assemble_molecule
from .scene_graph import (
    Box,
    build_arrow_dicts,
    layout_col,
    layout_grid,
    layout_row,
    merge_boxes,
)
from .scene_primitives import (
    _preattach_markush_pg,
    apply_annotations as _apply_annotations,
    apply_slide_frame as _apply_slide_frame,
    apply_slide_header as _apply_slide_header,
    build_optimization_table as _build_optimization_table,
    build_text_card as _build_text_card,
    layout_catalytic_cycle as _layout_catalytic_cycle,
    layout_three_line_scope as _layout_three_line_scope,
    scene_bbox as _scene_bbox,
    translate_scene as _translate_scene,
    wrap_card_around_scene as _wrap_card_around_scene,
)


def _mol_ring_center_y(mol: AssembledMolecule) -> float:
    """Compute vertical center of the molecule's primary 6/5-membered ring (fallback to bbox center)."""
    nodes = mol.nodes
    if not nodes:
        return 0.0
    adj: Dict[str, List[str]] = {nid: [] for nid in nodes}
    for bd in mol.bonds:
        u, v = bd["b"], bd["e"]
        if u in adj and v in adj:
            adj[u].append(v)
            adj[v].append(u)
    ring_atoms: List[str] = []
    for target_len in (6, 5):
        for nid in sorted(nodes):
            stack: List[List[str]] = [[nid]]
            while stack:
                path = stack.pop()
                if len(path) == target_len:
                    if nid in adj[path[-1]]:
                        ring_atoms = path
                        break
                    continue
                for nxt in adj[path[-1]]:
                    if nxt not in path and nxt >= nid:
                        stack.append(path + [nxt])
            if ring_atoms:
                break
        if ring_atoms:
            break
    if ring_atoms:
        return sum(float(nodes[a]["y"]) for a in ring_atoms) / float(len(ring_atoms))
    b = mol.bbox(pad=0.0)
    return 0.5 * (b[1] + b[3])


_AUTO_SCAFFOLD_ID_RE = re.compile(r"^(?:fur|pyr)_\d+$")
_SCAFFOLD_OPT_KEYS = (
    "view", "conformer", "anomeric_bond_style", "projection",
    "rotate_deg", "auto_rotate", "c6_rotamer",
)


def _merge_orientations(base: Dict[str, Any], override: Dict[str, Any]) -> Dict[str, Any]:
    out = {k: (dict(v) if isinstance(v, dict) else v) for k, v in (base or {}).items()}
    for k, v in (override or {}).items():
        if isinstance(v, dict) and isinstance(out.get(k), dict):
            out[k] = {**out[k], **v}
        else:
            out[k] = dict(v) if isinstance(v, dict) else v
    return out


def _slice_orientations_for_subset(
    parent_orients: Dict[str, Any],
    irs_sub: Sequence[ChemIR],
    orig_indices: Sequence[int],
    fur_offset: int,
    pyr_offset: int,
    scaffold_registry,
) -> Tuple[Dict[str, Any], int, int]:
    """Map scene-level sequential scaffold & molecule-prefixed orientations into a subset's local namespace."""
    if not parent_orients:
        # Still advance offsets accurately across subblocks
        g_fur, g_pyr = fur_offset, pyr_offset
        for ir_i in irs_sub:
            for _, m in scaffold_registry.match_all(ir_i):
                if m.plugin_name == "furanose":
                    g_fur += 1
                elif m.plugin_name == "pyranose":
                    g_pyr += 1
        return {}, g_fur, g_pyr

    sliced: Dict[str, Any] = {}
    if isinstance(parent_orients.get("__molecule__"), dict):
        sliced["__molecule__"] = dict(parent_orients["__molecule__"])
    if "align_core" in parent_orients:
        sliced["align_core"] = parent_orients["align_core"]

    local_fur = 0
    local_pyr = 0
    g_fur = fur_offset
    g_pyr = pyr_offset

    for (sub_i, orig_i), ir_i in zip(enumerate(orig_indices), irs_sub):
        mol_id = ir_i.identity.get("id") or ir_i.provenance.get("id")
        prefixes = [p for p in (str(mol_id) if mol_id else "", f"mol_{orig_i}", f"m{orig_i}", str(orig_i)) if p]
        mol_lvl_spec: Dict[str, Any] = {}
        for pref in reversed(prefixes):
            pv = parent_orients.get(pref)
            if isinstance(pv, dict):
                mol_lvl_spec.update(pv)
        if mol_lvl_spec:
            sliced[f"mol_{sub_i}"] = dict(mol_lvl_spec)
            if mol_id:
                sliced[str(mol_id)] = dict(mol_lvl_spec)
            if len(irs_sub) == 1:
                mol_meta = dict(sliced.get("__molecule__", {}))
                for mk in ("color", "rotate_deg", "align_core"):
                    if mk in mol_lvl_spec:
                        mol_meta[mk] = mol_lvl_spec[mk]
                if mol_meta:
                    sliced["__molecule__"] = mol_meta

        hits = scaffold_registry.match_all(ir_i)
        for _, m in hits:
            if m.plugin_name == "furanose":
                g_fur += 1
                local_fur += 1
                global_key = f"fur_{g_fur}"
                local_key = f"fur_{local_fur}"
            elif m.plugin_name == "pyranose":
                g_pyr += 1
                local_pyr += 1
                global_key = f"pyr_{g_pyr}"
                local_key = f"pyr_{local_pyr}"
            else:
                global_key = m.match_id
                local_key = m.match_id

            is_auto = bool(_AUTO_SCAFFOLD_ID_RE.match(m.match_id))
            spec: Dict[str, Any] = {}
            if isinstance(parent_orients.get(global_key), dict):
                spec.update(parent_orients[global_key])
            if (not is_auto) and isinstance(parent_orients.get(m.match_id), dict):
                spec.update(parent_orients[m.match_id])
            for mk in _SCAFFOLD_OPT_KEYS:
                if mk in mol_lvl_spec:
                    spec[mk] = mol_lvl_spec[mk]
            for pref in reversed(prefixes):
                for sc_k in (global_key, m.match_id):
                    if not sc_k:
                        continue
                    pk = f"{pref}.{sc_k}"
                    if isinstance(parent_orients.get(pk), dict):
                        spec.update(parent_orients[pk])
            if spec:
                target_k = local_key if is_auto else m.match_id
                sliced[target_k] = spec

    return sliced, g_fur, g_pyr


def _sub_intent(
    parent: DisplayIntent,
    override: Dict[str, Any],
    scene_dict: Dict[str, Any],
    per_mol_balls: Optional[List[Dict[str, Any]]] = None,
) -> DisplayIntent:
    return DisplayIntent(
        style_pack=str(override.get("style_pack", parent.style_pack)),
        abbreviate={**parent.abbreviate, **override.get("abbreviate", {})},
        balls=list(override.get("balls", per_mol_balls if per_mol_balls is not None else parent.balls)),
        orientations=_merge_orientations(parent.orientations, override.get("orientations", {})),
        layout_policy=override.get("layout_policy", parent.layout_policy),
        highlights=list(parent.highlights) + list(override.get("highlights", [])),
        annotations=list(override.get("annotations", [])),
        face_toward=list(override.get("face_toward", parent.face_toward)),
        align_core=override.get("align_core", parent.align_core),
        scene=scene_dict,
    )


def _flatten_affiliated_molecules(scene: AssembledScene) -> None:
    """Append deduplicated affiliated_assemblies (e.g. markush_pg) onto scene.molecules."""
    seen: set = {id(m) for m in scene.molecules}
    extra: List[AssembledMolecule] = []
    for m in scene.molecules:
        for child in getattr(m, "affiliated_assemblies", ()):
            if id(child) not in seen:
                seen.add(id(child))
                extra.append(child)
    if extra:
        scene.molecules.extend(extra)


def _subblock_scene_dict(blk: Dict[str, Any]) -> Optional[Dict[str, Any]]:
    if "children" in blk and "scene" not in blk:
        return blk
    sc = blk.get("scene")
    return sc if isinstance(sc, dict) else None


def _is_card_block(blk: Dict[str, Any]) -> bool:
    if blk.get("card"):
        return True
    sc = _subblock_scene_dict(blk)
    return bool(sc and str(sc.get("kind", "")).lower() == "text_card")


def _is_nested_row_of_cards(blk: Dict[str, Any]) -> bool:
    if blk.get("card"):
        return False
    sc = _subblock_scene_dict(blk)
    if not sc:
        return False
    sk = str(sc.get("kind", "")).lower()
    sl = str(sc.get("layout", "")).lower()
    sd = str(sc.get("direction", "")).lower()
    is_row = (
        (sk == "row")
        or (sk == "composite" and (sl == "row" or (not sl and sd == "row")))
        or ("children" in blk and "scene" not in blk and (sl == "row" or sd == "row"))
    )
    if not is_row:
        return False
    ch_list = list(sc.get("blocks", sc.get("children", [])))
    return bool(ch_list) and all(_is_card_block(ch) for ch in ch_list)


def _measure_card_nat_dims(
    bx: Box,
    csp: Optional[Dict[str, Any]],
    bond_len: float,
) -> Tuple[float, float]:
    sb = bx.full_bbox(pad=0.0)
    w_in, h_in = sb[2] - sb[0], sb[3] - sb[1]
    if csp:
        px_c = float(csp.get("pad_x_bl", 0.9)) * bond_len
        pt_c = float(csp.get("pad_top_bl", 1.1)) * bond_len
        pb_c = float(csp.get("pad_bot_bl", 0.65)) * bond_len
        nat_w = max(w_in + 2.0 * px_c, float(csp.get("min_width_bl", 0.0)) * bond_len, float(csp.get("fixed_width", 0.0)))
        nat_h = max(h_in + pt_c + pb_c, float(csp.get("min_height_bl", 0.0)) * bond_len, float(csp.get("fixed_height", 0.0)))
        return nat_w, nat_h
    cb = bx.card_bbox()
    return max(w_in, cb[2] - cb[0]), max(h_in, cb[3] - cb[1])


def _layout_reaction_row(
    asms: List[AssembledMolecule],
    scene_spec: Dict[str, Any],
    style: Dict[str, Any],
    bond_len: float,
    label_size: float,
) -> Dict[str, Any]:
    """Place molecules/text-slots left-to-right with connectors, titles, subtitles, and row bounds."""
    connectors = list(scene_spec.get("connectors", []))
    arrow_specs = list(scene_spec.get("arrows", [{}]))
    subtitles = list(scene_spec.get("subtitles", []))
    titles = list(scene_spec.get("titles", []))
    gap = float(scene_spec.get("gap_bl", 1.25)) * bond_len
    align_mode = str(scene_spec.get("align", "bbox_center")).lower()
    cur_x = 0.0
    min_row_x: Optional[float] = None
    min_row_y = 0.0
    max_row_x = 0.0
    max_row_y = 0.0
    arrow_idx = 0
    arrows: List[Dict[str, Any]] = []
    captions: List[Dict[str, Any]] = []

    raw_items = list(scene_spec.get("items", []))
    if not raw_items:
        raw_items = [{"mol": i} for i in range(len(asms))]

    for idx, it_spec in enumerate(raw_items):
        if isinstance(it_spec, dict) and "text" in it_spec:
            txt_slot = str(it_spec["text"])
            tsz_s = float(it_spec.get("size", label_size))
            tfc_s = int(it_spec.get("face", 1))
            tcol_s = _resolve_color_idx(it_spec.get("color", "fg"), style, default=3)
            sp_sl = parse_rich_text(txt_slot, default_size=tsz_s, default_face=tfc_s, style=style)
            tw_sl, th_sl = estimate_spans_width_height(sp_sl, default_size=tsz_s)
            nb = (cur_x, -0.5 * th_sl - 0.15 * bond_len, cur_x + tw_sl, +0.5 * th_sl + 0.15 * bond_len)
            captions.append({
                "text": txt_slot,
                "x": 0.5 * (nb[0] + nb[2]),
                "y": -0.5 * th_sl + 0.72 * tsz_s,
                "justification": "Center",
                "color_idx": tcol_s,
                "face": tfc_s,
                "size": tsz_s,
            })
        else:
            mi_r = int(it_spec.get("mol", idx)) if isinstance(it_spec, dict) else int(it_spec)
            mol_asm = asms[mi_r]
            b = mol_asm.bbox(pad=0.35 * bond_len)
            cy = _mol_ring_center_y(mol_asm) if align_mode == "ring_center" else 0.5 * (b[1] + b[3])
            mol_asm.translate(cur_x - b[0], -cy)
            nb = mol_asm.bbox(pad=0.35 * bond_len)

        if min_row_x is None:
            min_row_x = nb[0]
        min_row_y = min(min_row_y, nb[1])
        max_row_x = max(max_row_x, nb[2])
        max_row_y = max(max_row_y, nb[3])
        next_y = nb[3] + 1.15 * label_size
        if idx < len(titles) and titles[idx]:
            captions.append({
                "text": titles[idx],
                "x": 0.5 * (nb[0] + nb[2]),
                "y": next_y,
                "justification": "Center",
                "color_idx": 3,
                "face": 1,
            })
            sp_t = parse_rich_text(titles[idx], default_size=label_size, default_face=1, style=style)
            _, th = estimate_spans_width_height(sp_t, default_size=label_size)
            next_y += th + 0.35 * label_size
            max_row_y = max(max_row_y, next_y)
        if idx < len(subtitles) and subtitles[idx]:
            captions.append({
                "text": subtitles[idx],
                "x": 0.5 * (nb[0] + nb[2]),
                "y": next_y,
                "justification": "Center",
                "color_idx": 3,
            })
            sp_s = parse_rich_text(subtitles[idx], default_size=label_size, style=style)
            _, sh = estimate_spans_width_height(sp_s, default_size=label_size)
            max_row_y = max(max_row_y, next_y + sh)

        if idx < len(raw_items) - 1:
            if connectors and idx < len(connectors):
                conn = connectors[idx]
            else:
                conn = {"kind": "arrow", **(arrow_specs[min(arrow_idx, len(arrow_specs) - 1)] if arrow_specs else {})}
                arrow_idx += 1

            if conn.get("kind") == "plus":
                plus_gap = 1.35 * bond_len
                captions.append({
                    "text": "+",
                    "x": nb[2] + 0.5 * plus_gap,
                    "y": 0.35 * label_size,
                    "justification": "Center",
                    "color_idx": _resolve_color_idx(conn.get("color", "fg"), style, default=3),
                    "face": 1,
                    "size": label_size + 2.0,
                })
                cur_x = nb[2] + plus_gap
            else:
                reag = conn.get("reagent", "")
                cond = conn.get("condition", "")
                rw = estimate_spans_width_height(parse_rich_text(reag, default_size=label_size, style=style), label_size)[0] if reag else 0.0
                cw = estimate_spans_width_height(parse_rich_text(cond, default_size=label_size, style=style), label_size)[0] if cond else 0.0
                a_style = str(conn.get("style", conn.get("arrow_style", "solid"))).lower()
                if a_style == "retro":
                    a_style = "retrosynthetic"
                is_no_go = (a_style == "no_go")
                min_arrow_len = float(conn.get("length_bl", 3.2)) * bond_len + (16.0 if is_no_go else 0.0)
                lbl_pad_x = 40.0 if is_no_go else 24.0
                arrow_len = max(min_arrow_len, rw + lbl_pad_x, cw + lbl_pad_x)
                x_tail = nb[2] + gap
                x_head = x_tail + arrow_len
                arrs_d = build_arrow_dicts(conn, (x_tail, 0.0), (x_head, 0.0), style)
                arrows.extend(arrs_d)
                extra_no_go = 7.0 if is_no_go else 0.0
                if reag:
                    sp_r = parse_rich_text(reag, default_size=label_size, style=style)
                    _, rh_r = estimate_spans_width_height(sp_r, label_size)
                    extra_h = max(0.0, rh_r - 0.86 * label_size)
                    reag_pad = 0.85 if a_style in ("retrosynthetic", "hollow") else 0.65
                    reag_y = -reag_pad * label_size - extra_h - extra_no_go
                    captions.append({
                        "text": reag,
                        "x": 0.5 * (x_tail + x_head),
                        "y": reag_y,
                        "justification": "Center",
                        "color_idx": 3,
                    })
                    min_row_y = min(min_row_y, reag_y - 0.72 * label_size)
                if cond:
                    sp_c = parse_rich_text(cond, default_size=label_size, style=style)
                    _, ch_c = estimate_spans_width_height(sp_c, label_size)
                    cond_pad = 1.50 if a_style in ("retrosynthetic", "hollow") else 1.35
                    cond_y = +cond_pad * label_size + extra_no_go
                    captions.append({
                        "text": cond,
                        "x": 0.5 * (x_tail + x_head),
                        "y": cond_y,
                        "justification": "Center",
                        "color_idx": 3,
                    })
                    max_row_y = max(max_row_y, cond_y - 0.72 * label_size + ch_c)
                cur_x = x_head + gap
                max_row_x = max(max_row_x, cur_x)

    return {
        "arrows": arrows,
        "captions": captions,
        "min_row_x": min_row_x,
        "min_row_y": min_row_y,
        "max_row_x": max_row_x,
        "max_row_y": max_row_y,
    }


def assemble_scene(
    irs: List[ChemIR],
    intent: Optional[DisplayIntent] = None,
    bundle: Optional[PackBundle] = None,
) -> AssembledScene:
    """Arrange single molecules, reaction schemes, optimization tables, cycles, grids, or nested scenes."""
    return _assemble_scene_impl(irs, intent=intent, bundle=bundle, flatten_affiliated=True, target_row_w=None)


def _assemble_scene_impl(
    irs: List[ChemIR],
    intent: Optional[DisplayIntent] = None,
    bundle: Optional[PackBundle] = None,
    *,
    flatten_affiliated: bool = True,
    target_row_w: Optional[float] = None,
) -> AssembledScene:
    if intent is None:
        intent = DisplayIntent()
    if bundle is None:
        bundle = load_packs()
    style = dict(bundle.styles.get(intent.style_pack, bundle.styles["standard_acs"]))
    bond_len = float(style["bond_length"])
    label_size = float(style["label_size"])

    scene_spec = normalize_and_validate_scene(intent.scene)
    if "kind" not in scene_spec and ("children" in scene_spec or "blocks" in scene_spec or "layout" in scene_spec):
        scene_spec["kind"] = "composite"
    kind = str(scene_spec.get("kind", "single")).lower()
    per_mol_intents = list(scene_spec.get("per_molecule_intents", []))

    scaffold_registry = default_scaffold_registry()

    def _assemble_subblock(
        bdict: Dict[str, Any],
        *,
        row_target_w: Optional[float] = None,
        fur_offset: int = 0,
        pyr_offset: int = 0,
    ) -> Tuple[AssembledScene, int, int]:
        if "children" in bdict and "scene" not in bdict:
            s_sc = dict(bdict)
        else:
            s_sc = dict(bdict.get("scene", {"kind": "single"}))
        has_mol_idxs_key = "mol_indices" in bdict
        m_idxs = [int(i) for i in bdict.get("mol_indices", []) if 0 <= int(i) < len(irs)]
        is_text_blk = str(s_sc.get("kind", "")).lower() == "text_card" and not m_idxs
        if is_text_blk:
            s_irs: List[ChemIR] = []
            orig_indices: List[int] = []
            s_pmis: List[Dict[str, Any]] = []
        elif m_idxs:
            s_irs = [irs[i] for i in m_idxs]
            orig_indices = m_idxs
            s_pmis = [per_mol_intents[i] if i < len(per_mol_intents) else {} for i in m_idxs]
        else:
            s_irs = list(irs)
            orig_indices = list(range(len(irs)))
            s_pmis = list(per_mol_intents)
        if s_pmis and "per_molecule_intents" not in s_sc:
            s_sc["per_molecule_intents"] = s_pmis

        sliced_orients, next_fur, next_pyr = _slice_orientations_for_subset(
            intent.orientations,
            s_irs,
            orig_indices,
            fur_offset,
            pyr_offset,
            scaffold_registry,
        )
        sub_orients = _merge_orientations(sliced_orients, bdict.get("orientations") or {})

        sub_anns = list(bdict.get("annotations", []))
        for ann in (intent.annotations or []):
            if ann.get("kind") != "markush_pg":
                continue
            mi_ann = int(ann.get("mol", 0))
            if m_idxs:
                if mi_ann in m_idxs:
                    remapped = {**ann, "mol": m_idxs.index(mi_ann)}
                    if remapped not in sub_anns:
                        sub_anns.append(remapped)
            elif not has_mol_idxs_key:
                if ann not in sub_anns:
                    sub_anns.append(dict(ann))

        b_in = DisplayIntent(
            style_pack=intent.style_pack,
            abbreviate=intent.abbreviate,
            balls=list(bdict.get("balls", intent.balls if not s_pmis else [])),
            orientations=sub_orients,
            layout_policy=intent.layout_policy,
            highlights=list(intent.highlights) + list(bdict.get("highlights", [])),
            annotations=sub_anns,
            face_toward=list(bdict.get("face_toward", intent.face_toward)),
            align_core=intent.align_core,
            scene=s_sc,
        )
        sc_res = _assemble_scene_impl(
            s_irs,
            intent=b_in,
            bundle=bundle,
            flatten_affiliated=False,
            target_row_w=row_target_w,
        )
        return sc_res, next_fur, next_pyr

    def _finalize_scene(sc: AssembledScene) -> AssembledScene:
        if flatten_affiliated:
            _flatten_affiliated_molecules(sc)
        return sc

    if kind == "text_card":
        sc_tc = _build_text_card(scene_spec, style, bond_len, label_size, AssembledScene)
        _apply_annotations(sc_tc, list(intent.annotations or []), style, bond_len, label_size)
        _apply_slide_header(sc_tc, scene_spec.get("slide_header"), style, bond_len, label_size)
        _apply_slide_frame(sc_tc, scene_spec.get("slide_frame"), style, bond_len, label_size)
        return sc_tc

    if kind == "divergent":
        stem_spec = dict(scene_spec.get("stem", {}))
        if "stem_mols" in scene_spec and "mol_indices" not in stem_spec:
            stem_spec["mol_indices"] = scene_spec["stem_mols"]
        if not stem_spec and len(irs) >= 1:
            stem_spec = {"mol_indices": [0]}

        div_fur, div_pyr = 0, 0

        def _build_div_block(bdict: Dict[str, Any]) -> AssembledScene:
            nonlocal div_fur, div_pyr
            sc_sub, div_fur, div_pyr = _assemble_subblock(bdict, fur_offset=div_fur, pyr_offset=div_pyr)
            if bdict.get("card"):
                _wrap_card_around_scene(sc_sub, bdict["card"], style, bond_len, label_size)
            return sc_sub

        align_mode = str(scene_spec.get("align", "bbox_center")).lower()
        stem_box = Box(_build_div_block(stem_spec), style)
        sb_st = stem_box.full_bbox(pad=0.0)
        stem_cy = (
            _mol_ring_center_y(stem_box.scene.molecules[0])
            if align_mode == "ring_center" and stem_box.scene.molecules
            else 0.5 * (sb_st[1] + sb_st[3])
        )
        stem_box.translate(-sb_st[2], -stem_cy)

        branches_spec = list(scene_spec.get("branches", []))
        br_boxes = [Box(_build_div_block(br), style) for br in branches_spec]
        br_gap = float(scene_spec.get("branch_gap_bl", 1.5)) * bond_len
        br_style = str(scene_spec.get("branch_style", "fork")).lower()
        is_ortho_bus = br_style in ("bracket", "y_fork", "orthogonal")

        max_lbl_w = 0.0
        any_no_go = False
        for br in branches_spec:
            arr_sp = {**br, **(br.get("arrow") or {})} if isinstance(br.get("arrow"), dict) else br
            if str(arr_sp.get("style", arr_sp.get("arrow_style", ""))).lower() == "no_go":
                any_no_go = True
            for k_l in ("reagent", "condition"):
                if arr_sp.get(k_l):
                    sp_l = parse_rich_text(str(arr_sp[k_l]), default_size=label_size, style=style)
                    max_lbl_w = max(max_lbl_w, estimate_spans_width_height(sp_l, label_size)[0])
        arrow_span_x = max(
            float(scene_spec.get("arrow_span_bl", 4.6)) * bond_len + (16.0 if any_no_go else 0.0),
            max_lbl_w + 1.8 * bond_len + (16.0 if any_no_go else 0.0),
        )

        br_boxes_raw = [bx.full_bbox(pad=0.0) for bx in br_boxes]
        br_x_start = arrow_span_x + (1.2 * bond_len if is_ortho_bus else 0.6 * bond_len)
        br_centers_y: List[float] = []
        placed_br_boxes: List[Tuple[float, float, float, float]] = []
        if br_style in ("y_fork", "orthogonal") and len(br_boxes) == 2:
            h0 = br_boxes_raw[0][3] - br_boxes_raw[0][1]
            h1 = br_boxes_raw[1][3] - br_boxes_raw[1][1]
            half_sep = 0.5 * (max(h0, h1) + br_gap)
            for bx, brb, tgt_cy in zip(br_boxes, br_boxes_raw, (-half_sep, +half_sep)):
                cur_cy = (
                    _mol_ring_center_y(bx.scene.molecules[0])
                    if align_mode == "ring_center" and bx.scene.molecules
                    else 0.5 * (brb[1] + brb[3])
                )
                bx.translate(br_x_start - brb[0], tgt_cy - cur_cy)
                nb_b = bx.full_bbox(pad=0.0)
                br_centers_y.append(tgt_cy if (align_mode == "ring_center" and bx.scene.molecules) else 0.5 * (nb_b[1] + nb_b[3]))
                placed_br_boxes.append(nb_b)
        else:
            total_br_h = sum((b[3] - b[1]) for b in br_boxes_raw) + max(0, len(br_boxes) - 1) * br_gap
            cur_by = -0.5 * total_br_h
            for bx, brb in zip(br_boxes, br_boxes_raw):
                bh = brb[3] - brb[1]
                bx.translate(br_x_start - brb[0], cur_by - brb[1])
                nb_b = bx.full_bbox(pad=0.0)
                br_centers_y.append(
                    _mol_ring_center_y(bx.scene.molecules[0])
                    if align_mode == "ring_center" and bx.scene.molecules
                    else 0.5 * (nb_b[1] + nb_b[3])
                )
                placed_br_boxes.append(nb_b)
                cur_by += bh + br_gap

        merged_div = merge_boxes([stem_box, *br_boxes], style)

        hub_x = 0.55 * bond_len
        spine_x = 1.45 * bond_len
        if is_ortho_bus and br_boxes:
            merged_div.dividers.append({"p1": (hub_x, 0.0), "p2": (spine_x, 0.0), "color_idx": 3, "line_width": 1.6})
            merged_div.dividers.append({"p1": (spine_x, min(br_centers_y)), "p2": (spine_x, max(br_centers_y)), "color_idx": 3, "line_width": 1.6})

        for br, cy_b, bb_b in zip(branches_spec, br_centers_y, placed_br_boxes):
            arr_sp = {**br, **(br.get("arrow") or {})} if isinstance(br.get("arrow"), dict) else br
            head_pt = (bb_b[0] - 0.35 * bond_len, cy_b)
            tail_pt = (spine_x, cy_b) if is_ortho_bus else (hub_x, 0.0)
            arrs_b = build_arrow_dicts(arr_sp, tail_pt, head_pt, style)
            merged_div.arrows.extend(arrs_b)
            arr_b = arrs_b[0]
            a_style_b = str(arr_sp.get("style", arr_sp.get("arrow_style", "solid"))).lower()
            extra_no_go_b = 7.0 if a_style_b == "no_go" else 0.0
            reag = arr_sp.get("reagent", "")
            cond = arr_sp.get("condition", "")
            mx_a = 0.5 * (tail_pt[0] + head_pt[0])
            my_a = 0.5 * (tail_pt[1] + head_pt[1])
            dx_a = max(1.0, head_pt[0] - tail_pt[0])
            dy_a = head_pt[1] - tail_pt[1]
            slope_a = abs(dy_a) / dx_a
            is_upper_fork = (br_style == "fork" and dy_a < -2.0)
            is_lower_fork = (br_style == "fork" and dy_a > 2.0)
            rw_r, rh_r = 0.0, 0.0
            rx_pos = mx_a
            ry_pos = my_a
            if reag:
                sp_r = parse_rich_text(str(reag), default_size=label_size, style=style)
                rw_r, rh_r = estimate_spans_width_height(sp_r, label_size)
                if is_upper_fork:
                    rx_pos = mx_a - 0.08 * dx_a
                    y_line_r = tail_pt[1] + ((rx_pos - tail_pt[0]) / dx_a) * dy_a
                    ry_pos = y_line_r - slope_a * 0.48 * rw_r - 0.55 * label_size - max(0.0, rh_r - 0.86 * label_size) - extra_no_go_b
                elif is_lower_fork:
                    rx_pos = mx_a - 0.08 * dx_a
                    y_line_r = tail_pt[1] + ((rx_pos - tail_pt[0]) / dx_a) * dy_a
                    ry_pos = y_line_r + slope_a * 0.48 * rw_r + 1.45 * label_size + extra_no_go_b
                else:
                    ry_pos = my_a - 0.70 * label_size - max(0.0, rh_r - 0.86 * label_size) - extra_no_go_b
                merged_div.captions.append({
                    "text": str(reag),
                    "x": rx_pos,
                    "y": ry_pos,
                    "justification": "Center",
                    "color_idx": arr_b["color_idx"],
                    "size": max(11.0, label_size - 0.5),
                })
            if cond:
                sp_c = parse_rich_text(str(cond), default_size=label_size, style=style)
                rw_c, _ = estimate_spans_width_height(sp_c, label_size)
                if is_upper_fork:
                    cx_pos = mx_a + 0.10 * dx_a
                    y_line_c = tail_pt[1] + ((cx_pos - tail_pt[0]) / dx_a) * dy_a
                    cy_pos = y_line_c + slope_a * 0.48 * rw_c + 1.45 * label_size + extra_no_go_b
                elif is_lower_fork:
                    cx_pos = rx_pos if reag else (mx_a - 0.08 * dx_a)
                    y_line_c = tail_pt[1] + ((cx_pos - tail_pt[0]) / dx_a) * dy_a
                    cy_pos = (ry_pos + rh_r + 0.50 * label_size) if reag else (y_line_c + slope_a * 0.48 * rw_c + 1.45 * label_size + extra_no_go_b)
                else:
                    cx_pos = mx_a
                    cy_pos = my_a + 1.55 * label_size + extra_no_go_b
                merged_div.captions.append({
                    "text": str(cond),
                    "x": cx_pos,
                    "y": cy_pos,
                    "justification": "Center",
                    "color_idx": 3,
                    "size": max(11.0, label_size - 0.5),
                })

        _apply_annotations(merged_div, list(intent.annotations or []), style, bond_len, label_size)
        if scene_spec.get("card"):
            _wrap_card_around_scene(merged_div, scene_spec["card"], style, bond_len, label_size)
        _apply_slide_header(merged_div, scene_spec.get("slide_header"), style, bond_len, label_size)
        _apply_slide_frame(merged_div, scene_spec.get("slide_frame"), style, bond_len, label_size)
        return _finalize_scene(merged_div)

    if kind in ("composite", "row", "col", "grid"):
        blocks = list(scene_spec.get("blocks", scene_spec.get("children", [])))
        if not blocks:
            if len(irs) == 0:
                raise ValueError(f"Scene kind '{kind}' requires non-empty 'items' or 'children'/'blocks'.")
            titles = list(scene_spec.get("titles", []))
            subtitles = list(scene_spec.get("subtitles", []))
            blocks = [
                {
                    "mol_indices": [i],
                    "scene": {
                        "kind": "single",
                        "titles": [titles[i]] if i < len(titles) and titles[i] else [],
                        "subtitles": [subtitles[i]] if i < len(subtitles) and subtitles[i] else [],
                    },
                }
                for i in range(len(irs))
            ]
        if kind in ("row", "col", "grid"):
            comp_layout = kind
            direction = kind
        else:
            comp_layout = str(scene_spec.get("layout", "")).lower()
            direction = str(scene_spec.get("direction", "col")).lower()
            if not comp_layout:
                comp_layout = "grid" if "rows" in scene_spec or "cols" in scene_spec else direction
        gap = float(scene_spec.get("gap_bl", 2.4)) * bond_len
        col_gap = float(scene_spec.get("col_gap_bl", scene_spec.get("gap_bl", 2.0))) * bond_len
        row_gap = float(scene_spec.get("row_gap_bl", scene_spec.get("gap_bl", 2.2))) * bond_len

        raw_boxes: List[Box] = []
        blk_offsets: List[Tuple[int, int]] = []
        cur_fur, cur_pyr = 0, 0
        for blk in blocks:
            blk_offsets.append((cur_fur, cur_pyr))
            sc_blk, cur_fur, cur_pyr = _assemble_subblock(blk, fur_offset=cur_fur, pyr_offset=cur_pyr)
            raw_boxes.append(Box(sc_blk, style, meta=blk))
        block_bboxes: List[Tuple[float, float, float, float]] = []

        if raw_boxes and comp_layout == "grid":
            block_bboxes = layout_grid(
                raw_boxes,
                cols=int(scene_spec.get("cols", 2)),
                col_gap=col_gap,
                row_gap=row_gap,
                equal_size=scene_spec.get("equal_size", True),
                card_specs=[blk.get("card") for blk in blocks],
                wrap_card_fn=_wrap_card_around_scene,
            )
        elif raw_boxes and (direction == "row" or comp_layout == "row"):
            has_row_cards = any(_is_card_block(blk) for blk in blocks)
            eq_h = bool(scene_spec["equal_height"]) if "equal_height" in scene_spec else has_row_cards
            eq_w_row = bool(scene_spec.get("equal_width", False))
            nat_dims = [_measure_card_nat_dims(bx, blk.get("card"), bond_len) for blk, bx in zip(blocks, raw_boxes)]
            target_row_h = max((h for _, h in nat_dims), default=0.0) if eq_h else 0.0
            fixed_ws: List[Optional[float]] = [None] * len(blocks)
            if target_row_w is not None and all(_is_card_block(blk) for blk in blocks):
                cur_total_w = sum(w for w, _ in nat_dims) + max(0, len(blocks) - 1) * gap
                excess_w = max(0.0, target_row_w - cur_total_w)
                add_each = excess_w / float(len(blocks))
                fixed_ws = [w + add_each for w, _ in nat_dims]
            elif eq_w_row and has_row_cards:
                max_rw = max((w for w, _ in nat_dims), default=0.0)
                fixed_ws = [max_rw] * len(blocks)
            for idx_b, (blk, bx) in enumerate(zip(blocks, raw_boxes)):
                if blk.get("card"):
                    c_opt = dict(blk["card"])
                    if eq_h and target_row_h > 0.0:
                        c_opt["fixed_height"] = target_row_h
                    if fixed_ws[idx_b] is not None:
                        c_opt["fixed_width"] = fixed_ws[idx_b]
                    _wrap_card_around_scene(bx.scene, c_opt, style, bond_len, label_size)
                elif str((_subblock_scene_dict(blk) or {}).get("kind", "")).lower() == "text_card":
                    tw_tc = fixed_ws[idx_b] if fixed_ws[idx_b] is not None else bx.width
                    th_tc = target_row_h if (eq_h and target_row_h > 0.0) else bx.height
                    bx.expand_base_frames(tw_tc, th_tc)
            block_bboxes = layout_row(raw_boxes, gap=gap, align=str(scene_spec.get("align", "center")))
        elif raw_boxes:
            has_col_cards = any(_is_card_block(blk) or _is_nested_row_of_cards(blk) for blk in blocks)
            eq_w_col = bool(scene_spec["equal_width"]) if "equal_width" in scene_spec else has_col_cards
            if eq_w_col:
                nat_ws: List[float] = []
                for blk, bx in zip(blocks, raw_boxes):
                    if _is_nested_row_of_cards(blk):
                        cb_r = bx.card_bbox()
                        nat_ws.append(cb_r[2] - cb_r[0])
                    else:
                        nat_ws.append(_measure_card_nat_dims(bx, blk.get("card"), bond_len)[0])
                target_col_w = max(nat_ws, default=0.0)
                for idx_b, (blk, bx) in enumerate(zip(blocks, raw_boxes)):
                    if blk.get("card"):
                        c_opt = dict(blk["card"])
                        c_opt["fixed_width"] = target_col_w
                        _wrap_card_around_scene(bx.scene, c_opt, style, bond_len, label_size)
                    elif str((_subblock_scene_dict(blk) or {}).get("kind", "")).lower() == "text_card":
                        bx.expand_base_frames(target_col_w, bx.height)
                    elif _is_nested_row_of_cards(blk) and nat_ws[idx_b] < target_col_w - 1e-3:
                        f_off, p_off = blk_offsets[idx_b]
                        sc_re, _, _ = _assemble_subblock(blk, row_target_w=target_col_w, fur_offset=f_off, pyr_offset=p_off)
                        raw_boxes[idx_b] = Box(sc_re, style, meta=blk)
            else:
                for blk, bx in zip(blocks, raw_boxes):
                    if blk.get("card"):
                        _wrap_card_around_scene(bx.scene, blk["card"], style, bond_len, label_size)
            block_bboxes = layout_col(raw_boxes, gap=gap, align=str(scene_spec.get("align", "center")))

        merged = merge_boxes(raw_boxes, style)

        for ba in scene_spec.get("block_arrows", []):
            fi = int(ba.get("from_block", ba.get("from", 0)))
            ti = int(ba.get("to_block", ba.get("to", 1)))
            if not (0 <= fi < len(block_bboxes) and 0 <= ti < len(block_bboxes)):
                continue
            bf, bt = block_bboxes[fi], block_bboxes[ti]
            cf = (0.5 * (bf[0] + bf[2]), 0.5 * (bf[1] + bf[3]))
            ct_b = (0.5 * (bt[0] + bt[2]), 0.5 * (bt[1] + bt[3]))
            if abs(ct_b[0] - cf[0]) >= abs(ct_b[1] - cf[1]):
                if ct_b[0] >= cf[0]:
                    p0 = (bf[2] + 0.25 * bond_len, 0.5 * (cf[1] + ct_b[1]))
                    p1 = (bt[0] - 0.25 * bond_len, 0.5 * (cf[1] + ct_b[1]))
                else:
                    p0 = (bf[0] - 0.25 * bond_len, 0.5 * (cf[1] + ct_b[1]))
                    p1 = (bt[2] + 0.25 * bond_len, 0.5 * (cf[1] + ct_b[1]))
            else:
                if ct_b[1] >= cf[1]:
                    p0 = (0.5 * (cf[0] + ct_b[0]), bf[3] + 0.25 * bond_len)
                    p1 = (0.5 * (cf[0] + ct_b[0]), bt[1] - 0.25 * bond_len)
                else:
                    p0 = (0.5 * (cf[0] + ct_b[0]), bf[1] - 0.25 * bond_len)
                    p1 = (0.5 * (cf[0] + ct_b[0]), bt[3] + 0.25 * bond_len)
            arrs_ba = build_arrow_dicts(ba, p0, p1, style)
            merged.arrows.extend(arrs_ba)
            arr_ba = arrs_ba[0]
            if ba.get("label"):
                merged.captions.append({
                    "text": str(ba["label"]),
                    "x": 0.5 * (p0[0] + p1[0]),
                    "y": 0.5 * (p0[1] + p1[1]) - 0.65 * label_size,
                    "justification": "Center",
                    "color_idx": arr_ba["color_idx"],
                    "size": max(11.0, label_size - 0.5),
                })

        banner_sp = scene_spec.get("top_banner")
        if banner_sp and (merged.molecules or merged.frames or merged.captions):
            mb = _scene_bbox(merged, style, pad=0.0)
            if isinstance(banner_sp, str):
                b_txt, b_sty, b_col, b_sz = banner_sp, "bar", _resolve_color_idx("section_navy", style, 13), label_size + 2.0
            else:
                b_txt = str(banner_sp.get("text", ""))
                b_sty = str(banner_sp.get("style", "bar")).lower()
                b_col = _resolve_color_idx(banner_sp.get("color", "section_navy"), style, 13)
                b_sz = float(banner_sp.get("size", label_size + 2.0))
            if b_txt:
                cx_m = 0.5 * (mb[0] + mb[2])
                if b_sty == "underline":
                    rule_y = mb[1] - 0.65 * bond_len
                    merged.dividers.append({"p1": (mb[0], rule_y), "p2": (mb[2], rule_y), "color_idx": b_col, "line_width": 2.0})
                    merged.captions.append({
                        "text": b_txt, "x": cx_m, "y": rule_y - 0.55 * b_sz,
                        "justification": "Center", "color_idx": b_col, "face": 1, "size": b_sz,
                    })
                else:
                    bh_bar = 1.75 * b_sz
                    by1_bar = mb[1] - 0.70 * bond_len
                    by0_bar = by1_bar - bh_bar
                    merged.frames.append({
                        "kind": "rect", "x0": mb[0], "y0": by0_bar, "x1": mb[2], "y1": by1_bar,
                        "color_idx": b_col, "line_width": 0.0, "fill_solid": True, "z_layer": 1,
                        "rect_type": "RoundEdge Filled", "corner_radius": 500,
                    })
                    merged.captions.append({
                        "text": b_txt, "x": cx_m, "y": 0.5 * (by0_bar + by1_bar) + 0.34 * b_sz,
                        "justification": "Center", "color_idx": 2, "face": 1, "size": b_sz,
                    })

        _apply_annotations(merged, list(intent.annotations or []), style, bond_len, label_size)
        if scene_spec.get("card"):
            _wrap_card_around_scene(merged, scene_spec["card"], style, bond_len, label_size)
        _apply_slide_header(merged, scene_spec.get("slide_header"), style, bond_len, label_size)
        _apply_slide_frame(merged, scene_spec.get("slide_frame"), style, bond_len, label_size)
        return _finalize_scene(merged)

    asms: List[AssembledMolecule] = []
    cur_fur_m, cur_pyr_m = 0, 0
    for idx_m, item_ir in enumerate(irs):
        sliced_m, cur_fur_m, cur_pyr_m = _slice_orientations_for_subset(
            intent.orientations,
            [item_ir],
            [idx_m],
            cur_fur_m,
            cur_pyr_m,
            scaffold_registry,
        )
        mol_intent = DisplayIntent(
            style_pack=intent.style_pack,
            abbreviate=intent.abbreviate,
            balls=list(intent.balls),
            orientations=sliced_m,
            layout_policy=intent.layout_policy,
            highlights=list(intent.highlights),
            annotations=list(intent.annotations),
            face_toward=list(intent.face_toward),
            align_core=intent.align_core,
            scene=intent.scene,
        )
        if idx_m < len(per_mol_intents) and isinstance(per_mol_intents[idx_m], dict) and per_mol_intents[idx_m]:
            mol_intent = _sub_intent(mol_intent, per_mol_intents[idx_m], intent.scene)
        asms.append(assemble_molecule(item_ir, intent=mol_intent, style_override=style, bundle=bundle))

    align_common_cores_across_molecules(irs, asms, scene_spec, intent, bond_len=bond_len)

    pg_anns: List[Dict[str, Any]] = [a for a in (intent.annotations or []) if a.get("kind") == "markush_pg"]
    for idx_m, pmi in enumerate(per_mol_intents):
        if isinstance(pmi, dict):
            for ann in pmi.get("annotations", []) or ():
                if ann.get("kind") == "markush_pg":
                    pg_anns.append({**ann, "mol": ann.get("mol", idx_m)})
    _preattach_markush_pg(asms, pg_anns, style)

    arrows: List[Dict[str, Any]] = []
    captions: List[Dict[str, Any]] = []
    frames: List[Dict[str, Any]] = []
    dividers: List[Dict[str, Any]] = []
    graphics: List[Dict[str, Any]] = []

    if kind == "condition_optimization":
        tbl_cx = 0.0
        tbl_top_y = 0.0
        if len(asms) > 0:
            row_res = _layout_reaction_row(asms, scene_spec, style, bond_len, label_size)
            arrows.extend(row_res["arrows"])
            captions.extend(row_res["captions"])
            min_rx = row_res["min_row_x"]
            tbl_cx = 0.5 * ((min_rx if min_rx is not None else 0.0) + row_res["max_row_x"])
            tbl_top_y = row_res["max_row_y"] + 1.35 * bond_len
        tbl = _build_optimization_table(
            scene_spec,
            style=style,
            bond_len=bond_len,
            label_size=label_size,
            center_x=tbl_cx,
            top_y=tbl_top_y,
        )
        captions.extend(tbl["captions"])
        scene = AssembledScene(
            style=style,
            molecules=asms,
            arrows=arrows,
            captions=captions,
            frames=tbl["frames"],
            dividers=tbl["dividers"],
            graphics=graphics,
        )
        _apply_annotations(scene, list(intent.annotations or []), style, bond_len, label_size)
        _apply_slide_header(scene, scene_spec.get("slide_header"), style, bond_len, label_size)
        _apply_slide_frame(scene, scene_spec.get("slide_frame"), style, bond_len, label_size)
        return _finalize_scene(scene)

    if kind == "three_line_scope":
        scene = _layout_three_line_scope(asms, scene_spec, style, bond_len, label_size, AssembledScene)
        _apply_annotations(scene, list(intent.annotations or []), style, bond_len, label_size)
        if scene_spec.get("card"):
            _wrap_card_around_scene(scene, scene_spec["card"], style, bond_len, label_size)
        _apply_slide_header(scene, scene_spec.get("slide_header"), style, bond_len, label_size)
        _apply_slide_frame(scene, scene_spec.get("slide_frame"), style, bond_len, label_size)
        return _finalize_scene(scene)

    if kind == "catalytic_cycle":
        cyc = _layout_catalytic_cycle(asms, scene_spec, style, bond_len, label_size)
        scene = AssembledScene(
            style=style,
            molecules=asms,
            arrows=cyc["arrows"],
            captions=cyc["captions"],
            frames=cyc["frames"],
            dividers=cyc["dividers"],
            graphics=graphics,
        )
        _apply_annotations(scene, list(intent.annotations or []), style, bond_len, label_size)
        if scene_spec.get("card"):
            _wrap_card_around_scene(scene, scene_spec["card"], style, bond_len, label_size)
        _apply_slide_header(scene, scene_spec.get("slide_header"), style, bond_len, label_size)
        _apply_slide_frame(scene, scene_spec.get("slide_frame"), style, bond_len, label_size)
        return _finalize_scene(scene)

    has_rxn_items = (kind == "reaction" and bool(scene_spec.get("items")))
    if (
        kind == "single"
        or (kind == "scope_grid" and len(asms) <= 1)
        or (kind not in ("reaction", "panel_grid", "scope_grid", "three_line_scope", "text_card", "divergent") and len(asms) <= 1 and not has_rxn_items)
    ):
        if len(asms) == 1:
            b = asms[0].bbox(pad=0.3 * bond_len)
            next_y_s = b[3] + 1.0 * label_size
            if scene_spec.get("titles"):
                t_txt = scene_spec["titles"][0]
                captions.append({
                    "text": t_txt,
                    "x": 0.5 * (b[0] + b[2]),
                    "y": next_y_s,
                    "justification": "Center",
                    "color_idx": 3,
                    "face": 1,
                })
                sp_t = parse_rich_text(t_txt, default_size=label_size, default_face=1, style=style)
                _, th_t = estimate_spans_width_height(sp_t, default_size=label_size)
                next_y_s += th_t + 0.45 * label_size
            if scene_spec.get("subtitles"):
                captions.append({
                    "text": scene_spec["subtitles"][0],
                    "x": 0.5 * (b[0] + b[2]),
                    "y": next_y_s,
                    "justification": "Center",
                    "color_idx": 3,
                })
        scene = AssembledScene(style=style, molecules=asms, arrows=arrows, captions=captions, frames=frames, dividers=dividers, graphics=graphics)
        _apply_annotations(scene, list(intent.annotations or []), style, bond_len, label_size)
        if scene_spec.get("card"):
            _wrap_card_around_scene(scene, scene_spec["card"], style, bond_len, label_size)
        _apply_slide_header(scene, scene_spec.get("slide_header"), style, bond_len, label_size)
        _apply_slide_frame(scene, scene_spec.get("slide_frame"), style, bond_len, label_size)
        return _finalize_scene(scene)

    if kind == "reaction":
        row_res = _layout_reaction_row(asms, scene_spec, style, bond_len, label_size)
        arrows.extend(row_res["arrows"])
        captions.extend(row_res["captions"])
        min_row_x = row_res["min_row_x"]
        min_row_y = row_res["min_row_y"]
        max_row_x = row_res["max_row_x"]
        max_row_y = row_res["max_row_y"]

        tc = scene_spec.get("top_continuum")
        if tc and min_row_x is not None:
            tc_col = _resolve_color_idx(tc.get("color", "section_navy"), style, default=13)
            tc_y = min_row_y - 1.35 * bond_len
            tc_x0, tc_x1 = min_row_x, max_row_x
            arrows.append({
                "tail": (tc_x0, tc_y),
                "head": (tc_x1, tc_y),
                "color_idx": tc_col,
                "head_type": "Full",
                "tail_type": "Full",
                "line_width": 1.8,
            })
            if tc.get("left_label"):
                captions.append({
                    "text": str(tc["left_label"]), "x": tc_x0, "y": tc_y - 0.65 * label_size,
                    "justification": "Left", "color_idx": tc_col, "face": 1, "size": max(11.5, label_size - 0.5),
                })
            if tc.get("center_label"):
                captions.append({
                    "text": str(tc["center_label"]), "x": 0.5 * (tc_x0 + tc_x1), "y": tc_y - 0.65 * label_size,
                    "justification": "Center", "color_idx": tc_col, "face": 1, "size": max(11.5, label_size - 0.5),
                })
            if tc.get("right_label"):
                captions.append({
                    "text": str(tc["right_label"]), "x": tc_x1, "y": tc_y - 0.65 * label_size,
                    "justification": "Right", "color_idx": tc_col, "face": 1, "size": max(11.5, label_size - 0.5),
                })
            if tc.get("note"):
                captions.append({
                    "text": str(tc["note"]), "x": tc_x1, "y": tc_y + 1.25 * label_size,
                    "justification": "Right", "color_idx": _resolve_color_idx(tc.get("note_color", "optimal_red"), style, 19),
                    "size": max(11.0, label_size - 1.5),
                })

        if scene_spec.get("optimization_table"):
            cx_tbl = 0.5 * ((min_row_x or 0.0) + max_row_x)
            tbl = _build_optimization_table(
                scene_spec["optimization_table"],
                style=style,
                bond_len=bond_len,
                label_size=label_size,
                center_x=cx_tbl,
                top_y=max_row_y + 1.35 * bond_len,
            )
            frames.extend(tbl["frames"])
            dividers.extend(tbl["dividers"])
            captions.extend(tbl["captions"])

        scene = AssembledScene(style=style, molecules=asms, arrows=arrows, captions=captions, frames=frames, dividers=dividers, graphics=graphics)
        _apply_annotations(scene, list(intent.annotations or []), style, bond_len, label_size)
        if scene_spec.get("card"):
            _wrap_card_around_scene(scene, scene_spec["card"], style, bond_len, label_size)
        _apply_slide_header(scene, scene_spec.get("slide_header"), style, bond_len, label_size)
        _apply_slide_frame(scene, scene_spec.get("slide_frame"), style, bond_len, label_size)
        return _finalize_scene(scene)

    if kind == "panel_grid":
        rows_spec = list(scene_spec.get("rows", []))
        titles = list(scene_spec.get("titles", []))
        banner_title = scene_spec.get("banner_title", "")
        banner_col = _resolve_color_idx(scene_spec.get("banner_color", "section_navy"), style, default=13)
        frame_col = _resolve_color_idx(scene_spec.get("frame_color", "frame_slate"), style, default=14)

        bboxes = [m.bbox(pad=0.35 * bond_len) for m in asms]
        item_gap = 1.4 * bond_len
        panel_pad_x = 1.1 * bond_len
        header_h = 1.6 * label_size
        caption_h = 1.8 * label_size
        row_pad_y = 0.7 * bond_len

        row_metrics: List[Dict[str, Any]] = []
        for rspec in rows_spec:
            panels = list(rspec.get("panels", []))
            p_widths: List[float] = []
            max_mol_h = 0.0
            for pspec in panels:
                items = [int(i) for i in pspec.get("items", []) if 0 <= int(i) < len(asms)]
                mol_w_sum = sum((bboxes[i][2] - bboxes[i][0]) for i in items) + max(0, len(items) - 1) * item_gap
                hdr_w = max(80.0, len(pspec.get("title", "")) * 0.62 * label_size)
                pw = max(mol_w_sum, hdr_w) + 2.0 * panel_pad_x
                p_widths.append(pw)
                for i in items:
                    max_mol_h = max(max_mol_h, bboxes[i][3] - bboxes[i][1])
            total_row_w = sum(p_widths)
            row_h = header_h + max_mol_h + caption_h + 2.0 * row_pad_y
            row_metrics.append({"panels": panels, "p_widths": p_widths, "total_w": total_row_w, "row_h": row_h, "max_mol_h": max_mol_h})

        outer_w = max((rm["total_w"] for rm in row_metrics), default=400.0)
        frame_x0, frame_x1 = 0.0, outer_w
        top_pad = 1.6 * label_size if banner_title else 0.4 * bond_len
        cur_y = top_pad

        for r_idx, rm in enumerate(row_metrics):
            panels = rm["panels"]
            scale_x = outer_w / rm["total_w"] if rm["total_w"] > 1e-3 else 1.0
            p_widths_scaled = [w * scale_x for w in rm["p_widths"]]
            row_y0 = cur_y
            mol_cy = row_y0 + row_pad_y + header_h + 0.5 * rm["max_mol_h"]
            max_bot_y = mol_cy
            item_positions: List[Tuple[int, float, float, Tuple[float, float, float, float]]] = []
            cur_px = frame_x0
            for pspec, pw in zip(panels, p_widths_scaled):
                items = [int(i) for i in pspec.get("items", []) if 0 <= int(i) < len(asms)]
                if items:
                    sum_w = sum((bboxes[i][2] - bboxes[i][0]) for i in items)
                    avail_w = pw - 2.0 * panel_pad_x
                    eff_gap = max(item_gap, (avail_w - sum_w) / max(1, len(items))) if len(items) > 1 else 0.0
                    block_w = sum_w + max(0, len(items) - 1) * eff_gap
                    item_x = cur_px + 0.5 * (pw - block_w)
                    for i in items:
                        b = bboxes[i]
                        bw = b[2] - b[0]
                        cx_item = item_x + 0.5 * bw
                        dy_tr = mol_cy - 0.5 * (b[1] + b[3])
                        item_positions.append((i, cx_item - 0.5 * (b[0] + b[2]), dy_tr, (b[0], b[1] + dy_tr, b[2], b[3] + dy_tr)))
                        max_bot_y = max(max_bot_y, b[3] + dy_tr)
                        item_x += bw + eff_gap
                cur_px += pw

            cap_y = max_bot_y + 1.25 * label_size
            row_y1 = max(row_y0 + rm["row_h"], cap_y + 0.65 * label_size)
            cur_px = frame_x0
            pos_by_i = {i: (dx_tr, dy_tr, nb) for i, dx_tr, dy_tr, nb in item_positions}
            for p_idx, (pspec, pw) in enumerate(zip(panels, p_widths_scaled)):
                ptitle = pspec.get("title", "")
                if ptitle:
                    captions.append({
                        "text": ptitle,
                        "x": cur_px + 0.75 * panel_pad_x,
                        "y": row_y0 + row_pad_y + 0.85 * label_size,
                        "justification": "Left",
                        "color_idx": banner_col,
                        "face": 3,
                        "size": label_size,
                    })
                items = [int(i) for i in pspec.get("items", []) if 0 <= int(i) < len(asms)]
                for i in items:
                    dx_tr, dy_tr, _ = pos_by_i[i]
                    asms[i].translate(dx_tr, dy_tr)
                    if i < len(titles) and titles[i]:
                        captions.append({
                            "text": titles[i],
                            "x": 0.5 * (bboxes[i][0] + bboxes[i][2]) + dx_tr,
                            "y": cap_y,
                            "justification": "Center",
                            "color_idx": 3,
                            "face": 1,
                            "size": max(12.0, label_size - 1.0),
                        })
                cur_px += pw
                if p_idx < len(panels) - 1:
                    dividers.append({
                        "p1": (cur_px, row_y0 + 0.25 * bond_len),
                        "p2": (cur_px, row_y1 - 0.25 * bond_len),
                        "color_idx": 3,
                        "line_width": 1.4,
                    })

            cur_y = row_y1
            if r_idx < len(row_metrics) - 1:
                dividers.append({
                    "p1": (frame_x0 + 0.35 * bond_len, cur_y),
                    "p2": (frame_x1 - 0.35 * bond_len, cur_y),
                    "color_idx": 3,
                    "line_width": 1.4,
                })

        frame_y0 = 0.0
        frame_y1 = cur_y + 0.3 * bond_len
        if banner_title:
            b_size = label_size + 2.0
            pill_w = max(180.0, len(banner_title) * 0.64 * b_size + 36.0)
            cx_f = 0.5 * (frame_x0 + frame_x1)
            gap_l = max(frame_x0, cx_f - 0.5 * pill_w)
            gap_r = min(frame_x1, cx_f + 0.5 * pill_w)
            for lp1, lp2 in [
                ((frame_x0, frame_y0), (gap_l, frame_y0)),
                ((gap_r, frame_y0), (frame_x1, frame_y0)),
                ((frame_x0, frame_y0), (frame_x0, frame_y1)),
                ((frame_x1, frame_y0), (frame_x1, frame_y1)),
                ((frame_x0, frame_y1), (frame_x1, frame_y1)),
            ]:
                dividers.append({"p1": lp1, "p2": lp2, "color_idx": frame_col, "line_width": 1.6})
            captions.append({
                "text": banner_title,
                "x": cx_f,
                "y": frame_y0 + 0.34 * b_size,
                "justification": "Center",
                "color_idx": banner_col,
                "face": 3,
                "size": b_size,
            })
        else:
            frames.append({
                "kind": "rect",
                "x0": frame_x0,
                "y0": frame_y0,
                "x1": frame_x1,
                "y1": frame_y1,
                "color_idx": frame_col,
                "line_width": 1.6,
                "rect_type": "",
            })
        sc_pg = AssembledScene(style=style, molecules=asms, arrows=arrows, captions=captions, frames=frames, dividers=dividers, graphics=graphics)
        _apply_annotations(sc_pg, list(intent.annotations or []), style, bond_len, label_size)
        _apply_slide_header(sc_pg, scene_spec.get("slide_header"), style, bond_len, label_size)
        _apply_slide_frame(sc_pg, scene_spec.get("slide_frame"), style, bond_len, label_size)
        return _finalize_scene(sc_pg)

    per_row = max(1, int(scene_spec.get("per_row", 4)))
    col_gap = 2.4 * bond_len
    row_gap = 2.8 * bond_len
    titles = list(scene_spec.get("titles", []))
    subtitles = list(scene_spec.get("subtitles", []))
    bboxes = [m.bbox(pad=0.4 * bond_len) for m in asms]
    max_cap_h = 0.0
    for idx_c in range(len(asms)):
        cap_h_i = 0.0
        if idx_c < len(titles) and titles[idx_c]:
            sp_tc = parse_rich_text(titles[idx_c], default_size=label_size, default_face=1, style=style)
            cap_h_i += estimate_spans_width_height(sp_tc, default_size=label_size)[1] + 0.35 * label_size
        if idx_c < len(subtitles) and subtitles[idx_c]:
            sp_sc = parse_rich_text(subtitles[idx_c], default_size=label_size, style=style)
            cap_h_i += estimate_spans_width_height(sp_sc, default_size=label_size)[1] + 0.35 * label_size
        max_cap_h = max(max_cap_h, cap_h_i)
    cell_w = max(b[2] - b[0] for b in bboxes) + col_gap
    cell_h = max(b[3] - b[1] for b in bboxes) + max(row_gap, max_cap_h + 1.8 * label_size)
    for idx, (mol_asm, b) in enumerate(zip(asms, bboxes)):
        row = idx // per_row
        col = idx % per_row
        cx_cell = col * cell_w
        cy_cell = row * cell_h
        mol_asm.translate(cx_cell - 0.5 * (b[0] + b[2]), cy_cell - 0.5 * (b[1] + b[3]))
        nb = mol_asm.bbox(pad=0.35 * bond_len)
        next_y = nb[3] + 1.1 * label_size
        if idx < len(titles) and titles[idx]:
            captions.append({
                "text": titles[idx],
                "x": cx_cell,
                "y": next_y,
                "justification": "Center",
                "color_idx": 3,
                "face": 1,
            })
            sp_t = parse_rich_text(titles[idx], default_size=label_size, default_face=1, style=style)
            _, th = estimate_spans_width_height(sp_t, default_size=label_size)
            next_y += th + 0.35 * label_size
        if idx < len(subtitles) and subtitles[idx]:
            captions.append({
                "text": subtitles[idx],
                "x": cx_cell,
                "y": next_y,
                "justification": "Center",
                "color_idx": 3,
            })

    sc_sg = AssembledScene(style=style, molecules=asms, arrows=arrows, captions=captions, frames=frames, dividers=dividers, graphics=graphics)
    _apply_annotations(sc_sg, list(intent.annotations or []), style, bond_len, label_size)
    if scene_spec.get("card"):
        _wrap_card_around_scene(sc_sg, scene_spec["card"], style, bond_len, label_size)
    _apply_slide_header(sc_sg, scene_spec.get("slide_header"), style, bond_len, label_size)
    _apply_slide_frame(sc_sg, scene_spec.get("slide_frame"), style, bond_len, label_size)
    return _finalize_scene(sc_sg)
