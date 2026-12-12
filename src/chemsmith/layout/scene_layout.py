"""Unified scene assembler supporting all 10 semantic layouts plus composable row/col/grid boxes."""

from __future__ import annotations

import math
import re
from typing import Any, Dict, List, Optional, Sequence, Tuple

from ..core.ir import (
    AtomIR,
    BondIR,
    ChemIR,
    DisplayIntent,
    GroupBoxIR,
    MotifTagIR,
    StereoIR,
    ir_from_smiles,
    normalize_and_validate_scene,
    verify_ir,
)
from ..core.rich_text import estimate_spans_width_height, parse_rich_text
from ..core.sugar_truth import compile_sugar_spec
from ..packs import PackBundle, load_packs
from ..scaffolds import default_scaffold_registry
from .balls import add_wavy_scission_bar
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
    _mol_visual_bbox,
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


def _mol_has_ring(mol: AssembledMolecule) -> bool:
    """Return True if the assembled molecule contains any cycle of size >= 3."""
    nodes = mol.nodes
    if not nodes:
        return False
    adj: Dict[str, List[str]] = {nid: [] for nid in nodes}
    for bd in mol.bonds:
        u, v = bd["b"], bd["e"]
        if u in adj and v in adj:
            adj[u].append(v)
            adj[v].append(u)
    visited: set = set()
    for nid in nodes:
        if nid in visited:
            continue
        stack = [nid]
        v_cnt = 0
        e_deg = 0
        visited.add(nid)
        while stack:
            cur = stack.pop()
            v_cnt += 1
            e_deg += len(adj[cur])
            for nb in adj[cur]:
                if nb not in visited:
                    visited.add(nb)
                    stack.append(nb)
        if (e_deg // 2) >= v_cnt and v_cnt >= 3:
            return True
    return False


def _resolve_scope_item_ir(spec: Any, prefix: str = "sc") -> ChemIR:
    """Resolve a nested SMILES, sugar_spec, or IR dict into a verified ChemIR."""
    if isinstance(spec, ChemIR):
        ir = spec
    elif isinstance(spec, str):
        ir = ir_from_smiles(spec, prefix=prefix)
    elif isinstance(spec, dict):
        if spec.get("ir") is not None:
            raw = spec["ir"]
            if isinstance(raw, ChemIR):
                ir = raw
            else:
                ir = ChemIR(
                    atoms=[AtomIR(**a) for a in raw.get("atoms", [])],
                    bonds=[BondIR(**b) for b in raw.get("bonds", [])],
                    stereo=[StereoIR(**s) for s in raw.get("stereo", [])],
                    groups=[GroupBoxIR(**g) for g in raw.get("groups", [])],
                    motifs=[MotifTagIR(**m) for m in raw.get("motifs", [])],
                    identity=dict(raw.get("identity", {})),
                    issues=list(raw.get("issues", [])),
                    provenance=dict(raw.get("provenance", {})),
                )
        elif spec.get("sugar_spec") is not None:
            ir = compile_sugar_spec(spec["sugar_spec"])
        elif spec.get("smiles"):
            ir = ir_from_smiles(str(spec["smiles"]), prefix=prefix)
        else:
            raise ValueError("Nested item must specify 'smiles', 'sugar_spec', or 'ir'.")
    else:
        raise ValueError(f"Unsupported nested item type: {type(spec).__name__}")
    verify_ir(ir)
    return ir


def _mol_sugar_rings(
    mol: AssembledMolecule,
    scaffold_registry: Any = None,
) -> List[Tuple[str, List[str]]]:
    """Return ordered list of (plugin_name, ring_atom_ids) for drawn pyranose/furanose rings in mol."""
    nodes = mol.nodes
    if not nodes or mol.ir is None:
        return []
    found: List[Tuple[str, List[str]]] = []
    seen: set = set()

    def _roles_for(kind: str) -> Tuple[str, ...]:
        if kind == "pyranose":
            return ("O5", "C1", "C2", "C3", "C4", "C5")
        return ("O4", "C1", "C2", "C3", "C4")

    for mt in getattr(mol.ir, "motifs", ()) or ():
        mk = str(getattr(mt, "kind", "") or "").lower()
        if mk not in ("pyranose", "furanose"):
            continue
        roles = _roles_for(mk)
        amap = getattr(mt, "atom_map", {}) or {}
        rids = [amap[r] for r in roles if r in amap and amap[r] in nodes]
        if len(rids) == len(roles):
            key = frozenset(rids)
            if key not in seen:
                seen.add(key)
                found.append((mk, rids))

    reg = scaffold_registry if scaffold_registry is not None else default_scaffold_registry()
    for _, sm in reg.match_all(mol.ir):
        pk = str(getattr(sm, "plugin_name", "") or "").lower()
        if pk not in ("pyranose", "furanose"):
            continue
        roles = _roles_for(pk)
        amap = getattr(sm, "atom_map", {}) or {}
        rids = [amap[r] for r in roles if r in amap and amap[r] in nodes]
        if len(rids) < len(roles):
            rids = [aid for aid in getattr(sm, "core_atom_ids", ()) if aid in nodes]
        if len(rids) >= 5:
            key = frozenset(rids)
            if key not in seen:
                seen.add(key)
                found.append((pk, rids))
    return found


def _mol_primary_sugar_ring_atoms(
    mol: AssembledMolecule,
    preferred_kind: Optional[str] = None,
    scaffold_registry: Any = None,
) -> Optional[List[str]]:
    """Return atom IDs of the primary drawn pyranose/furanose ring (preferring preferred_kind if set)."""
    rings = _mol_sugar_rings(mol, scaffold_registry=scaffold_registry)
    if not rings:
        return None
    if preferred_kind:
        for pk, rids in rings:
            if pk == preferred_kind:
                return rids
    return rings[0][1]


def _mol_ring_center_y(mol: AssembledMolecule, *, scaffold_registry: Any = None) -> float:
    """Compute vertical center of the molecule's primary sugar/scaffold ring (fallback to 6/5-ring or bbox center)."""
    nodes = mol.nodes
    if not nodes:
        return 0.0
    reg = scaffold_registry if scaffold_registry is not None else default_scaffold_registry()
    sugar_atoms = _mol_primary_sugar_ring_atoms(mol, scaffold_registry=reg)
    if sugar_atoms:
        return sum(float(nodes[a]["y"]) for a in sugar_atoms) / float(len(sugar_atoms))

    if mol.ir is not None:
        for _, sm in reg.match_all(mol.ir):
            pk = str(getattr(sm, "plugin_name", "") or "").lower()
            if pk == "adamantane":
                b = mol.bbox(pad=0.0)
                return 0.5 * (b[1] + b[3])
            core_in = [aid for aid in getattr(sm, "core_atom_ids", ()) if aid in nodes]
            if len(core_in) >= 5:
                return sum(float(nodes[a]["y"]) for a in core_in) / float(len(core_in))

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


def _is_no_go_conn(conn: Dict[str, Any]) -> bool:
    a_style = str(conn.get("style", conn.get("arrow_style", "solid"))).lower()
    return a_style in ("no_go", "no_go_cross") or bool(conn.get("failed")) or bool(conn.get("cross"))


def _layout_reaction_row(
    asms: List[AssembledMolecule],
    scene_spec: Dict[str, Any],
    style: Dict[str, Any],
    bond_len: float,
    label_size: float,
    *,
    intent: Optional[DisplayIntent] = None,
    bundle: Optional[PackBundle] = None,
) -> Dict[str, Any]:
    """Place molecules/text-slots left-to-right (with optional multi-row wrapping) and connectors/captions."""
    connectors = list(scene_spec.get("connectors", []))
    arrow_specs = list(scene_spec.get("arrows", [{}]))
    steps_specs = list(scene_spec.get("steps", []))
    subtitles = list(scene_spec.get("subtitles", []))
    titles = list(scene_spec.get("titles", []))
    gap = float(scene_spec.get("gap_bl", 1.25)) * bond_len

    raw_items = list(scene_spec.get("items", []))
    if not raw_items:
        raw_items = [{"mol": i} for i in range(len(asms))]

    if not raw_items:
        return {
            "arrows": [],
            "captions": [],
            "dividers": [],
            "extra_molecules": [],
            "last_item_cx": 0.0,
            "min_row_x": None,
            "min_row_y": 0.0,
            "max_row_x": 0.0,
            "max_row_y": 0.0,
        }

    # Resolve connector specs between adjacent items
    conn_between: List[Dict[str, Any]] = []
    arrow_idx = 0
    for idx in range(len(raw_items) - 1):
        if connectors and idx < len(connectors):
            conn = dict(connectors[idx])
        else:
            base_arr = dict(arrow_specs[min(arrow_idx, len(arrow_specs) - 1)]) if arrow_specs else {}
            if arrow_idx >= len(arrow_specs):
                base_arr.pop("convergent_branch", None)
            if steps_specs and arrow_idx < len(steps_specs) and isinstance(steps_specs[arrow_idx], dict):
                base_arr = {**base_arr, **steps_specs[arrow_idx]}
            if "failed" not in base_arr and scene_spec.get("failed"):
                base_arr["failed"] = bool(scene_spec["failed"])
            if "cross" not in base_arr and scene_spec.get("cross"):
                base_arr["cross"] = bool(scene_spec["cross"])
            conn = {"kind": "arrow", **base_arr}
            arrow_idx += 1
        conn_between.append(conn)

    # Group items connected by '+' into reactant/product blocks separated by reaction arrows
    blocks: List[List[Tuple[int, Any]]] = [[(0, raw_items[0])]]
    step_arrows: List[Dict[str, Any]] = []
    for idx, conn in enumerate(conn_between):
        if conn.get("kind") == "plus":
            blocks[-1].append((idx + 1, raw_items[idx + 1]))
        else:
            step_arrows.append(conn)
            blocks.append([(idx + 1, raw_items[idx + 1])])

    # Detect shared sugar scaffold across reactant/product blocks so sugar chairs stay level on arrow_y
    # while non-sugar co-reactants (e.g. 1-Adamantanol, Ph2P(O)H) align by their visual bbox center.
    scaffold_registry = default_scaffold_registry()
    sugar_rings_by_mol: Dict[int, List[Tuple[str, List[str]]]] = {
        i: _mol_sugar_rings(m, scaffold_registry=scaffold_registry) for i, m in enumerate(asms)
    }
    block_sugar_kinds: List[set] = []
    n_sugar_mols = 0
    for blk in blocks:
        kinds_b: set = set()
        for i_idx, it_sp in blk:
            if not (isinstance(it_sp, dict) and "text" in it_sp):
                mi_r = int(it_sp.get("mol", i_idx)) if isinstance(it_sp, dict) else int(it_sp)
                sr = sugar_rings_by_mol.get(mi_r, [])
                if sr:
                    n_sugar_mols += 1
                    for sk_name, _ in sr:
                        kinds_b.add(sk_name)
        block_sugar_kinds.append(kinds_b)
    sugar_blocks = [ks for ks in block_sugar_kinds if ks]
    has_shared_sugar = (len(sugar_blocks) >= 2) or (len(blocks) == 1 and n_sugar_mols >= 2)
    preferred_sugar_kind: Optional[str] = None
    if sugar_blocks:
        common_kinds = set.intersection(*sugar_blocks)
        if "pyranose" in common_kinds:
            preferred_sugar_kind = "pyranose"
        elif "furanose" in common_kinds:
            preferred_sugar_kind = "furanose"

    sugar_atoms_by_mol: Dict[int, Optional[List[str]]] = {}
    for i, rings in sugar_rings_by_mol.items():
        if not rings:
            sugar_atoms_by_mol[i] = None
        elif preferred_sugar_kind:
            matched_pref = next((rids for pk, rids in rings if pk == preferred_sugar_kind), None)
            sugar_atoms_by_mol[i] = matched_pref if matched_pref is not None else rings[0][1]
        else:
            sugar_atoms_by_mol[i] = rings[0][1]

    if "align" in scene_spec and scene_spec["align"] is not None:
        align_mode = str(scene_spec["align"]).lower()
    elif has_shared_sugar:
        align_mode = "sugar_center"
    elif str(style.get("name", "")).lower() == "thesis_clean" and any(_mol_has_ring(m) for m in asms):
        align_mode = "ring_center"
    else:
        align_mode = "bbox_center"

    def _item_align_cy(mi_r: int, mol_asm: AssembledMolecule) -> float:
        sr_atoms = sugar_atoms_by_mol.get(mi_r)
        if align_mode in ("sugar_center", "ring_center"):
            if sr_atoms:
                return sum(float(mol_asm.nodes[a]["y"]) for a in sr_atoms) / float(len(sr_atoms))
            if align_mode == "sugar_center" or has_shared_sugar:
                vb_c = _mol_visual_bbox(mol_asm, 0.0, label_size)
                return 0.5 * (vb_c[1] + vb_c[3])
            return _mol_ring_center_y(mol_asm, scaffold_registry=scaffold_registry)
        b_raw = mol_asm.bbox(pad=0.35 * bond_len)
        return 0.5 * (b_raw[1] + b_raw[3])

    num_steps = len(step_arrows)
    plus_gap = 1.35 * bond_len

    # Collect & pre-assemble any convergent vertical T-branches keyed by 0-based step index
    raw_branches_by_step: Dict[int, Dict[str, Any]] = {}
    cb_single = scene_spec.get("convergent_branch")
    if isinstance(cb_single, dict):
        sk = int(cb_single.get("step", cb_single.get("arrow_index", 0)))
        raw_branches_by_step[sk] = cb_single
    elif isinstance(cb_single, list):
        for cb_it in cb_single:
            if isinstance(cb_it, dict):
                sk = int(cb_it.get("step", cb_it.get("arrow_index", 0)))
                raw_branches_by_step[sk] = cb_it
    cb_multi = scene_spec.get("convergent_branches")
    if isinstance(cb_multi, list):
        for cb_it in cb_multi:
            if isinstance(cb_it, dict):
                sk = int(cb_it.get("step", cb_it.get("arrow_index", 0)))
                raw_branches_by_step[sk] = cb_it
    for k_s, s_conn in enumerate(step_arrows):
        if isinstance(s_conn.get("convergent_branch"), dict):
            raw_branches_by_step[k_s] = s_conn["convergent_branch"]

    preassembled_branches: Dict[int, Dict[str, Any]] = {}
    if raw_branches_by_step and num_steps > 0:
        eff_intent = (
            intent
            if intent is not None
            else DisplayIntent(style_pack=str(style.get("name", "standard_acs")))
        )
        eff_bundle = bundle if bundle is not None else load_packs()
        for sk in sorted(raw_branches_by_step):
            if 0 <= sk < num_steps:
                br_info = _preassemble_convergent_branch(
                    raw_branches_by_step[sk],
                    sk,
                    intent=eff_intent,
                    style=style,
                    bundle=eff_bundle,
                    bond_len=bond_len,
                    label_size=label_size,
                    default_gap_bl=float(scene_spec.get("gap_bl", 1.1)),
                )
                if br_info is not None:
                    preassembled_branches[sk] = br_info

    def _measure_item(idx: int, it_spec: Any) -> Dict[str, Any]:
        if isinstance(it_spec, dict) and "text" in it_spec:
            txt_slot = str(it_spec["text"])
            tsz_s = float(it_spec.get("size", label_size))
            tfc_s = int(it_spec.get("face", 1))
            sp_sl = parse_rich_text(txt_slot, default_size=tsz_s, default_face=tfc_s, style=style)
            tw_sl, th_sl = estimate_spans_width_height(sp_sl, default_size=tsz_s)
            w = tw_sl
            rel_min_y = -0.5 * th_sl - 0.15 * bond_len
            rel_max_y = +0.5 * th_sl + 0.15 * bond_len
            cy_ref = 0.0
        else:
            mi_r = int(it_spec.get("mol", idx)) if isinstance(it_spec, dict) else int(it_spec)
            mol_asm = asms[mi_r]
            b = mol_asm.bbox(pad=0.35 * bond_len)
            vb = _mol_visual_bbox(mol_asm, 0.35 * bond_len, label_size)
            cy_ref = _item_align_cy(mi_r, mol_asm)
            w = b[2] - b[0]
            rel_min_y = min(b[1], vb[1]) - cy_ref
            rel_max_y = max(b[3], vb[3]) - cy_ref
        title_txt = titles[idx] if (idx < len(titles) and titles[idx]) else ""
        sub_txt = subtitles[idx] if (idx < len(subtitles) and subtitles[idx]) else ""
        title_h = 0.0
        sub_h = 0.0
        cap_bot = rel_max_y
        next_y_rel = rel_max_y + 1.15 * label_size
        if title_txt:
            sp_t = parse_rich_text(title_txt, default_size=label_size, default_face=1, style=style)
            _, title_h = estimate_spans_width_height(sp_t, default_size=label_size)
            next_y_rel += title_h + 0.35 * label_size
            cap_bot = max(cap_bot, next_y_rel)
        if sub_txt:
            sp_s = parse_rich_text(sub_txt, default_size=label_size, style=style)
            _, sub_h = estimate_spans_width_height(sp_s, default_size=label_size)
            cap_bot = max(cap_bot, next_y_rel + sub_h)
        return {
            "idx": idx,
            "spec": it_spec,
            "w": w,
            "rel_min_y": rel_min_y,
            "rel_max_y": rel_max_y,
            "cap_bot": cap_bot,
            "cy_ref": cy_ref,
            "title": title_txt,
            "title_h": title_h,
            "subtitle": sub_txt,
            "sub_h": sub_h,
        }

    def _measure_block(blk: List[Tuple[int, Any]]) -> Tuple[float, float, float, List[Dict[str, Any]]]:
        items_m = [_measure_item(i_idx, i_sp) for i_idx, i_sp in blk]
        total_w = sum(m["w"] for m in items_m) + max(0, len(items_m) - 1) * plus_gap
        min_y_b = min(m["rel_min_y"] for m in items_m)
        max_y_b = max(m["cap_bot"] for m in items_m)
        return total_w, min_y_b, max_y_b, items_m

    def _measure_arrow(step_k: int, conn: Dict[str, Any]) -> Dict[str, Any]:
        reag = conn.get("reagent", "")
        cond = conn.get("condition", "")
        rw = estimate_spans_width_height(parse_rich_text(reag, default_size=label_size, style=style), label_size)[0] if reag else 0.0
        cw = estimate_spans_width_height(parse_rich_text(cond, default_size=label_size, style=style), label_size)[0] if cond else 0.0
        a_style = str(conn.get("style", conn.get("arrow_style", "solid"))).lower()
        if a_style == "retro":
            a_style = "retrosynthetic"
        is_no_go = _is_no_go_conn(conn)
        min_arrow_len = float(conn.get("length_bl", 3.2)) * bond_len + (16.0 if is_no_go else 0.0)
        lbl_pad_x = 40.0 if is_no_go else 24.0
        arrow_len = max(min_arrow_len, rw + lbl_pad_x, cw + lbl_pad_x)

        br = preassembled_branches.get(step_k)
        stem_x_frac: Optional[float] = None
        reag_zone_side = "center"
        if br is not None:
            cb = br["spec"]
            label_side = str(cb.get("label_side", "auto") or "auto").lower()
            stem_x_frac_raw = cb.get("stem_x_frac")
            stem_gap = max(24.0, 1.0 * bond_len)
            if reag:
                if label_side == "left":
                    stem_x_frac = float(stem_x_frac_raw) if stem_x_frac_raw is not None else 0.74
                    arrow_len = max(
                        arrow_len,
                        rw + 48.0 + stem_gap,
                        (rw + 34.0) / max(0.15, stem_x_frac),
                        28.0 / max(0.15, 1.0 - stem_x_frac),
                    )
                    reag_zone_side = "left"
                else:
                    stem_x_frac = float(stem_x_frac_raw) if stem_x_frac_raw is not None else 0.24
                    arrow_len = max(
                        arrow_len,
                        rw + 48.0 + stem_gap,
                        (rw + 34.0) / max(0.15, 1.0 - stem_x_frac),
                        28.0 / max(0.15, stem_x_frac),
                    )
                    reag_zone_side = "right"
            else:
                stem_x_frac = float(stem_x_frac_raw) if stem_x_frac_raw is not None else 0.5
                reag_zone_side = "center"
            if br["stem_lbl_w"] > 0.0:
                arrow_len = max(
                    arrow_len,
                    (0.40 * bond_len + br["stem_lbl_w"] + 10.0) / max(0.15, 1.0 - stem_x_frac),
                )

        extra_no_go = 7.0 if is_no_go else 0.0
        rel_min_y = -extra_no_go if is_no_go else 0.0
        rel_max_y = extra_no_go if is_no_go else 0.0
        reag_y_rel = None
        cond_y_rel = None
        if reag:
            sp_r = parse_rich_text(reag, default_size=label_size, style=style)
            _, rh_r = estimate_spans_width_height(sp_r, label_size)
            extra_h = max(0.0, rh_r - 0.86 * label_size)
            reag_pad = 0.85 if a_style in ("retrosynthetic", "hollow") else 0.65
            reag_y_rel = -reag_pad * label_size - extra_h - extra_no_go
            rel_min_y = min(rel_min_y, reag_y_rel - 0.72 * label_size)
        if cond:
            sp_c = parse_rich_text(cond, default_size=label_size, style=style)
            _, ch_c = estimate_spans_width_height(sp_c, label_size)
            cond_pad = 1.50 if a_style in ("retrosynthetic", "hollow") else 1.35
            cond_y_rel = +cond_pad * label_size + extra_no_go
            rel_max_y = max(rel_max_y, cond_y_rel - 0.72 * label_size + ch_c)
        return {
            "step_k": step_k,
            "conn": conn,
            "arrow_len": arrow_len,
            "rel_min_y": rel_min_y,
            "rel_max_y": rel_max_y,
            "reag": reag,
            "cond": cond,
            "reag_y_rel": reag_y_rel,
            "cond_y_rel": cond_y_rel,
            "stem_x_frac": stem_x_frac,
            "reag_zone_side": reag_zone_side,
        }

    wrap_after_raw = scene_spec.get("wrap_after")
    wrap_after = int(wrap_after_raw) if wrap_after_raw is not None else None
    if scene_spec.get("max_width_pt") is not None:
        max_width_pt: Optional[float] = float(scene_spec["max_width_pt"])
    elif str(style.get("name", "")).lower() == "thesis_clean" and num_steps >= 2:
        max_width_pt = float(style.get("max_content_width_pt", 520.0))
    else:
        max_width_pt = None
    cont_arrow = bool(scene_spec.get("continuation_arrow", True))

    blk0_w, _, _, _ = _measure_block(blocks[0])
    rows_plan: List[List[Tuple[str, Any]]] = [[("block", blocks[0])]]
    cur_row_w = blk0_w
    blocks_in_row = 1

    for k, arr_conn in enumerate(step_arrows):
        nxt_blk = blocks[k + 1]
        arr_m = _measure_arrow(k, arr_conn)
        nxt_w, _, _, _ = _measure_block(nxt_blk)
        added_w = gap + arr_m["arrow_len"] + gap + nxt_w
        should_wrap = False
        if wrap_after is not None and blocks_in_row >= wrap_after:
            should_wrap = True
        elif max_width_pt is not None and (cur_row_w + added_w) > max_width_pt and blocks_in_row >= 1:
            should_wrap = True
        if should_wrap:
            if cont_arrow:
                rows_plan.append([("arrow", (k, arr_conn)), ("block", nxt_blk)])
                cur_row_w = arr_m["arrow_len"] + gap + nxt_w
            else:
                rows_plan[-1].append(("arrow", (k, arr_conn)))
                rows_plan.append([("block", nxt_blk)])
                cur_row_w = nxt_w
            blocks_in_row = 1
        else:
            rows_plan[-1].extend([("arrow", (k, arr_conn)), ("block", nxt_blk)])
            cur_row_w += added_w
            blocks_in_row += 1

    min_row_x: Optional[float] = None
    min_row_y = 0.0
    max_row_x = 0.0
    max_row_y = 0.0
    arrows: List[Dict[str, Any]] = []
    captions: List[Dict[str, Any]] = []
    dividers: List[Dict[str, Any]] = []
    extra_molecules: List[AssembledMolecule] = []
    last_item_cx = 0.0
    row_gap_y = float(scene_spec.get("row_gap_bl", 1.15)) * bond_len
    prev_row_bot = 0.0

    for r_idx, row_ops in enumerate(rows_plan):
        rel_min_r = 0.0
        rel_max_r = 0.0
        row_elems: List[Tuple[float, float, float]] = []
        row_arrow_x: Dict[int, Tuple[float, Dict[str, Any]]] = {}
        row_items_all: List[Dict[str, Any]] = []
        sim_x = 0.0
        for op_i, (op_kind, op_val) in enumerate(row_ops):
            if op_kind == "block":
                w_b, b_min_y, _, items_m = _measure_block(op_val)
                rel_min_r = min(rel_min_r, b_min_y)
                row_items_all.extend(items_m)
                ix = sim_x
                for sub_j, m in enumerate(items_m):
                    row_elems.append((ix, ix + m["w"], m["rel_min_y"]))
                    ix += m["w"] + (plus_gap if sub_j < len(items_m) - 1 else 0.0)
                sim_x += w_b + gap
            else:
                step_k, arr_conn = op_val
                am = _measure_arrow(step_k, arr_conn)
                rel_min_r = min(rel_min_r, am["rel_min_y"])
                rel_max_r = max(rel_max_r, am["rel_max_y"])
                row_elems.append((sim_x, sim_x + am["arrow_len"], am["rel_min_y"]))
                row_arrow_x[op_i] = (sim_x, am)
                sim_x += am["arrow_len"] + gap

        # Shared horizontal title/subtitle baseline metrics for this row (zero wasted space if untitled)
        row_max_mol_rel_y = max((m["rel_max_y"] for m in row_items_all), default=0.0)
        row_has_title = any(bool(m["title"]) for m in row_items_all)
        row_has_sub = any(bool(m["subtitle"]) for m in row_items_all)
        row_max_title_h = max((m["title_h"] for m in row_items_all if m["title"]), default=0.0)
        row_max_sub_h = max((m["sub_h"] for m in row_items_all if m["subtitle"]), default=0.0)
        row_title_y_rel = row_max_mol_rel_y + 1.15 * label_size
        row_sub_y_rel = (
            row_title_y_rel + row_max_title_h + 0.35 * label_size
            if row_has_title
            else row_max_mol_rel_y + 1.15 * label_size
        )
        if row_has_sub:
            row_cap_bot_rel = max(
                row_max_mol_rel_y,
                row_sub_y_rel - 0.72 * label_size + row_max_sub_h + 0.35 * label_size,
            )
        elif row_has_title:
            row_cap_bot_rel = max(
                row_max_mol_rel_y,
                row_title_y_rel - 0.72 * label_size + row_max_title_h + 0.35 * label_size,
            )
        else:
            row_cap_bot_rel = row_max_mol_rel_y
        rel_max_r = max(rel_max_r, row_cap_bot_rel)

        # Plan vertical clearance for any convergent branches mounted on this row
        row_branch_plans: Dict[int, Dict[str, Any]] = {}
        placed_br_boxes: List[Tuple[float, float, float]] = []
        for op_i, (op_kind, op_val) in enumerate(row_ops):
            if op_kind != "arrow":
                continue
            step_k, arr_conn = op_val
            br = preassembled_branches.get(step_k)
            if br is None:
                continue
            x_tail_sim, am = row_arrow_x[op_i]
            cb = br["spec"]
            s_frac = am["stem_x_frac"] if am["stem_x_frac"] is not None else 0.5
            stem_x = x_tail_sim + s_frac * am["arrow_len"]
            br_x0 = stem_x - br["left_ext"]
            br_x1 = stem_x + br["right_ext"]

            stem_len_bl = float(cb.get("stem_length_bl", 1.85))
            y_br_bot_rel = -(stem_len_bl + 0.22) * bond_len

            if am["reag"]:
                y_br_bot_rel = min(y_br_bot_rel, am["rel_min_y"] - 0.55 * bond_len)

            if br["stem_lbl_h"] > 0.0:
                label_side = str(cb.get("label_side", "auto") or "auto").lower()
                if am["reag"] and label_side != "left":
                    stem_lbl_floor_rel = am["rel_min_y"] - 0.35 * bond_len
                else:
                    stem_lbl_floor_rel = -0.35 * bond_len
                y_br_bot_rel = min(
                    y_br_bot_rel,
                    stem_lbl_floor_rel - br["stem_lbl_h"] - 0.40 * bond_len - 0.22 * bond_len,
                )

            horiz_pad = 0.55 * bond_len
            overlapping_tops = [
                e_min_y
                for (ex0, ex1, e_min_y) in row_elems
                if ex1 >= (br_x0 - horiz_pad) and ex0 <= (br_x1 + horiz_pad)
            ]
            if overlapping_tops:
                y_br_bot_rel = min(y_br_bot_rel, min(overlapping_tops) - 0.85 * bond_len)

            for prev_x0, prev_x1, prev_top_rel in placed_br_boxes:
                if prev_x1 >= (br_x0 - horiz_pad) and prev_x0 <= (br_x1 + horiz_pad):
                    y_br_bot_rel = min(y_br_bot_rel, prev_top_rel - 0.65 * bond_len)

            br_top_rel = y_br_bot_rel - br["height"]
            rel_min_r = min(rel_min_r, br_top_rel)
            placed_br_boxes.append((br_x0, br_x1, br_top_rel))
            row_branch_plans[op_i] = {
                "step_k": step_k,
                "br": br,
                "y_br_bot_rel": y_br_bot_rel,
            }

        row_cy = 0.0 if r_idx == 0 else (prev_row_bot + row_gap_y - rel_min_r)
        cur_x = 0.0
        row_max_y_actual = row_cy
        row_actual_mol_bottom: Optional[float] = None
        row_placed_slots: List[Tuple[int, float, str, str]] = []

        for op_i, (op_kind, op_val) in enumerate(row_ops):
            if op_kind == "block":
                _, _, _, items_m = _measure_block(op_val)
                for sub_j, m in enumerate(items_m):
                    idx = m["idx"]
                    it_spec = m["spec"]
                    if isinstance(it_spec, dict) and "text" in it_spec:
                        txt_slot = str(it_spec["text"])
                        tsz_s = float(it_spec.get("size", label_size))
                        tfc_s = int(it_spec.get("face", 1))
                        tcol_s = _resolve_color_idx(it_spec.get("color", "fg"), style, default=3)
                        sp_sl = parse_rich_text(txt_slot, default_size=tsz_s, default_face=tfc_s, style=style)
                        tw_sl, th_sl = estimate_spans_width_height(sp_sl, default_size=tsz_s)
                        nb = (cur_x, row_cy - 0.5 * th_sl - 0.15 * bond_len, cur_x + tw_sl, row_cy + 0.5 * th_sl + 0.15 * bond_len)
                        item_top_y = nb[1]
                        item_bot_y = nb[3]
                        captions.append({
                            "text": txt_slot,
                            "x": 0.5 * (nb[0] + nb[2]),
                            "y": row_cy - 0.5 * th_sl + 0.72 * tsz_s,
                            "justification": "Center",
                            "color_idx": tcol_s,
                            "face": tfc_s,
                            "size": tsz_s,
                        })
                    else:
                        mi_r = int(it_spec.get("mol", idx)) if isinstance(it_spec, dict) else int(it_spec)
                        mol_asm = asms[mi_r]
                        b = mol_asm.bbox(pad=0.35 * bond_len)
                        cy = _item_align_cy(mi_r, mol_asm)
                        mol_asm.translate(cur_x - b[0], row_cy - cy)
                        nb = mol_asm.bbox(pad=0.35 * bond_len)
                        nvb = _mol_visual_bbox(mol_asm, 0.35 * bond_len, label_size)
                        item_top_y = min(nb[1], nvb[1])
                        item_bot_y = max(nb[3], nvb[3])

                    item_cx = 0.5 * (nb[0] + nb[2])
                    last_item_cx = item_cx
                    if min_row_x is None:
                        min_row_x = nb[0]
                    else:
                        min_row_x = min(min_row_x, nb[0])
                    min_row_y = min(min_row_y, item_top_y)
                    max_row_x = max(max_row_x, nb[2])
                    max_row_y = max(max_row_y, item_bot_y)
                    row_max_y_actual = max(row_max_y_actual, item_bot_y)
                    row_actual_mol_bottom = (
                        item_bot_y if row_actual_mol_bottom is None else max(row_actual_mol_bottom, item_bot_y)
                    )
                    row_placed_slots.append((idx, item_cx, m["title"], m["subtitle"]))

                    if sub_j < len(items_m) - 1:
                        # Plus connector between items inside same block
                        p_conn = conn_between[idx]
                        captions.append({
                            "text": "+",
                            "x": nb[2] + 0.5 * plus_gap,
                            "y": row_cy + 0.35 * label_size,
                            "justification": "Center",
                            "color_idx": _resolve_color_idx(p_conn.get("color", "fg"), style, default=3),
                            "face": 1,
                            "size": label_size + 2.0,
                        })
                        cur_x = nb[2] + plus_gap
                    else:
                        cur_x = nb[2] + gap
            else:
                step_k, arr_conn = op_val
                am = _measure_arrow(step_k, arr_conn)
                x_tail = cur_x
                x_head = x_tail + am["arrow_len"]
                if min_row_x is None:
                    min_row_x = x_tail
                else:
                    min_row_x = min(min_row_x, x_tail)
                arrs_d = build_arrow_dicts(arr_conn, (x_tail, row_cy), (x_head, row_cy), style)
                arrows.extend(arrs_d)

                plan_br = row_branch_plans.get(op_i)
                stem_x_act = (
                    x_tail + (am["stem_x_frac"] if am["stem_x_frac"] is not None else 0.5) * am["arrow_len"]
                    if plan_br is not None
                    else 0.5 * (x_tail + x_head)
                )

                if am["reag"] and am["reag_y_rel"] is not None:
                    reag_y = row_cy + am["reag_y_rel"]
                    if plan_br is not None and am["reag_zone_side"] == "right":
                        reag_x = 0.5 * ((stem_x_act + 14.0) + x_head)
                    elif plan_br is not None and am["reag_zone_side"] == "left":
                        reag_x = 0.5 * (x_tail + (stem_x_act - 14.0))
                    else:
                        reag_x = 0.5 * (x_tail + x_head)
                    captions.append({
                        "text": am["reag"],
                        "x": reag_x,
                        "y": reag_y,
                        "justification": "Center",
                        "color_idx": 3,
                    })
                    min_row_y = min(min_row_y, reag_y - 0.72 * label_size)
                if am["cond"] and am["cond_y_rel"] is not None:
                    cond_y = row_cy + am["cond_y_rel"]
                    captions.append({
                        "text": am["cond"],
                        "x": 0.5 * (x_tail + x_head),
                        "y": cond_y,
                        "justification": "Center",
                        "color_idx": 3,
                    })
                    sp_c = parse_rich_text(am["cond"], default_size=label_size, style=style)
                    _, ch_c = estimate_spans_width_height(sp_c, label_size)
                    max_row_y = max(max_row_y, cond_y - 0.72 * label_size + ch_c)
                    row_max_y_actual = max(row_max_y_actual, cond_y - 0.72 * label_size + ch_c)

                if plan_br is not None:
                    br = plan_br["br"]
                    cb = br["spec"]
                    y_br_bot = row_cy + plan_br["y_br_bot_rel"]
                    bx0, by0, bx1, by1 = br["bbox"]
                    dx_br = stem_x_act - br["anchor_x"]
                    dy_br = y_br_bot - by1
                    _translate_scene(br["scene"], dx_br, dy_br)

                    extra_molecules.extend(br["scene"].molecules)
                    arrows.extend(br["scene"].arrows)
                    captions.extend(br["scene"].captions)
                    dividers.extend(br["scene"].dividers)

                    y_stem_top = y_br_bot + 0.22 * bond_len
                    stem_col = _resolve_color_idx(cb.get("stem_color", arr_conn.get("color", "fg")), style, default=3)
                    stem_lw = float(cb.get("line_width", arr_conn.get("line_width", 1.5)))
                    stem_ht = str(cb.get("stem_head_type") or "")
                    if stem_ht == "":
                        dividers.append({
                            "p1": (stem_x_act, y_stem_top),
                            "p2": (stem_x_act, row_cy),
                            "color_idx": stem_col,
                            "line_width": stem_lw,
                        })
                    else:
                        arrows.append({
                            "tail": (stem_x_act, y_stem_top),
                            "head": (stem_x_act, row_cy - 1.5),
                            "head_type": stem_ht,
                            "color_idx": stem_col,
                            "line_width": stem_lw,
                        })

                    if br["stem_txt"]:
                        label_side = str(cb.get("label_side", "auto") or "auto").lower()
                        if am["reag"] and label_side != "left":
                            floor_y = row_cy + am["rel_min_y"] - 0.35 * bond_len
                        else:
                            floor_y = row_cy - 0.35 * bond_len
                        ceil_y = y_stem_top + 0.25 * bond_len
                        y_center_st = 0.5 * (ceil_y + floor_y)
                        y_st_base = y_center_st - 0.5 * br["stem_lbl_h"] + 0.72 * label_size
                        st_x = stem_x_act + 0.40 * bond_len
                        captions.append({
                            "text": br["stem_txt"],
                            "x": st_x,
                            "y": y_st_base,
                            "justification": "Left",
                            "color_idx": stem_col,
                        })
                        max_row_x = max(max_row_x, st_x + br["stem_lbl_w"])

                    br_tx0 = bx0 + dx_br
                    br_ty0 = by0 + dy_br
                    br_tx1 = bx1 + dx_br
                    br_ty1 = by1 + dy_br
                    min_row_x = min(min_row_x, br_tx0) if min_row_x is not None else br_tx0
                    max_row_x = max(max_row_x, br_tx1)
                    min_row_y = min(min_row_y, br_ty0)
                    max_row_y = max(max_row_y, br_ty1)

                cur_x = x_head + gap
                max_row_x = max(max_row_x, x_head)

        # Emit all row titles & subtitles on shared horizontal baselines below the lowest molecule in the row
        if (row_has_title or row_has_sub) and row_placed_slots:
            base_mol_bot = row_actual_mol_bottom if row_actual_mol_bottom is not None else row_cy
            y_title_shared = base_mol_bot + 1.15 * label_size
            y_sub_shared = (
                y_title_shared + row_max_title_h + 0.35 * label_size
                if row_has_title
                else y_title_shared
            )
            for _, item_cx, t_txt, s_txt in row_placed_slots:
                if t_txt:
                    captions.append({
                        "text": t_txt,
                        "x": item_cx,
                        "y": y_title_shared,
                        "justification": "Center",
                        "color_idx": 3,
                        "face": 1,
                    })
                    sp_t = parse_rich_text(t_txt, default_size=label_size, default_face=1, style=style)
                    _, th_t = estimate_spans_width_height(sp_t, default_size=label_size)
                    t_bot = y_title_shared - 0.72 * label_size + th_t + 0.35 * label_size
                    max_row_y = max(max_row_y, t_bot)
                    row_max_y_actual = max(row_max_y_actual, t_bot)
                if s_txt:
                    captions.append({
                        "text": s_txt,
                        "x": item_cx,
                        "y": y_sub_shared,
                        "justification": "Center",
                        "color_idx": 3,
                    })
                    sp_s = parse_rich_text(s_txt, default_size=label_size, style=style)
                    _, sh_s = estimate_spans_width_height(sp_s, default_size=label_size)
                    s_bot = y_sub_shared - 0.72 * label_size + sh_s + 0.35 * label_size
                    max_row_y = max(max_row_y, s_bot)
                    row_max_y_actual = max(row_max_y_actual, s_bot)

        prev_row_bot = max(row_max_y_actual, row_cy + rel_max_r)

    return {
        "arrows": arrows,
        "captions": captions,
        "dividers": dividers,
        "extra_molecules": extra_molecules,
        "last_item_cx": last_item_cx,
        "min_row_x": min_row_x,
        "min_row_y": min_row_y,
        "max_row_x": max_row_x,
        "max_row_y": max_row_y,
    }


def _extract_nested_captions(items: Sequence[Any], titles: List[str], subs: List[str]) -> Tuple[List[str], List[str]]:
    out_t = list(titles)
    out_s = list(subs)
    for idx, it in enumerate(items):
        t_val = ""
        s_val = ""
        if isinstance(it, dict):
            t_val = str(it.get("title") or "")
            sub_v = it.get("subtitle")
            yld_v = it.get("yield")
            if sub_v is not None and str(sub_v) and yld_v is not None and str(yld_v):
                s_val = f"{sub_v} ({yld_v})"
            elif sub_v is not None and str(sub_v):
                s_val = str(sub_v)
            elif yld_v is not None and str(yld_v):
                s_val = str(yld_v)
        if idx >= len(out_t):
            out_t.append(t_val)
        elif not out_t[idx] and t_val:
            out_t[idx] = t_val
        if idx >= len(out_s):
            out_s.append(s_val)
        elif not out_s[idx] and s_val:
            out_s[idx] = s_val
    return out_t, out_s


def _assemble_nested_mol_list(
    raw_specs: Sequence[Any],
    *,
    intent: DisplayIntent,
    style: Dict[str, Any],
    bundle: PackBundle,
    prefix: str,
    per_mol_intents: Optional[List[Any]] = None,
) -> Tuple[List[ChemIR], List[AssembledMolecule]]:
    irs_out: List[ChemIR] = []
    asms_out: List[AssembledMolecule] = []
    pmis = list(per_mol_intents or [])
    for idx, sp in enumerate(raw_specs):
        ir_i = _resolve_scope_item_ir(sp, prefix=f"{prefix}{idx + 1}_")
        mi = DisplayIntent(
            style_pack=intent.style_pack,
            abbreviate=intent.abbreviate,
            balls=[],
            orientations={},
            layout_policy=intent.layout_policy,
            highlights=[],
            annotations=[],
            face_toward=[],
            align_core=intent.align_core,
            scene=intent.scene,
        )
        if idx < len(pmis) and isinstance(pmis[idx], dict) and pmis[idx]:
            mi = _sub_intent(mi, pmis[idx], intent.scene)
        irs_out.append(ir_i)
        asms_out.append(assemble_molecule(ir_i, intent=mi, style_override=style, bundle=bundle))
    return irs_out, asms_out


def _preassemble_convergent_branch(
    cb: Dict[str, Any],
    step_k: int,
    *,
    intent: DisplayIntent,
    style: Dict[str, Any],
    bundle: PackBundle,
    bond_len: float,
    label_size: float,
    default_gap_bl: float = 1.1,
) -> Optional[Dict[str, Any]]:
    """Pre-assemble a convergent branch (1-species reagent or full horizontal reaction) in local coordinates."""
    cb_eff = dict(cb)
    cb_eff.pop("convergent_branch", None)
    cb_eff.pop("convergent_branches", None)
    cb_eff.pop("steps", None)
    if "gap_bl" not in cb_eff or cb_eff["gap_bl"] is None:
        cb_eff["gap_bl"] = default_gap_bl

    raw_br_items = list(cb_eff.get("items") or [])
    reac_l: List[Any] = []
    prod_l: List[Any] = []
    used_reac_prod = False

    if not raw_br_items:
        smi_raw = cb_eff.get("smiles")
        if smi_raw is not None:
            if isinstance(smi_raw, str):
                raw_br_items = [{"smiles": smi_raw}]
            else:
                raw_br_items = [
                    {"smiles": it} if isinstance(it, str) else dict(it)
                    for it in smi_raw
                ]
        elif cb_eff.get("reactants") or cb_eff.get("products"):
            used_reac_prod = True
            reac_l = list(cb_eff.get("reactants") or [])
            prod_l = list(cb_eff.get("products") or [])
            raw_br_items = [
                {"smiles": it} if isinstance(it, str) else dict(it)
                for it in reac_l + prod_l
            ]
            if "connectors" not in cb_eff and reac_l and prod_l:
                conns: List[Dict[str, Any]] = [{"kind": "plus"} for _ in range(max(0, len(reac_l) - 1))]
                arr_base = dict((cb_eff.get("arrows") or [{}])[0]) if cb_eff.get("arrows") else {}
                for k_a in ("reagent", "condition"):
                    if k_a in cb_eff and cb_eff[k_a] and k_a not in arr_base:
                        arr_base[k_a] = cb_eff[k_a]
                conns.append({"kind": "arrow", **arr_base})
                conns.extend({"kind": "plus"} for _ in range(max(0, len(prod_l) - 1)))
                cb_eff["connectors"] = conns

    if not raw_br_items:
        return None

    if "connectors" not in cb_eff and len(raw_br_items) >= 2 and (cb_eff.get("reagent") or cb_eff.get("condition")):
        arr_list = [dict(a) for a in (cb_eff.get("arrows") or [{}])]
        for k_a in ("reagent", "condition"):
            if k_a in cb_eff and cb_eff[k_a] and k_a not in arr_list[0]:
                arr_list[0][k_a] = cb_eff[k_a]
        cb_eff["arrows"] = arr_list

    def _as_str_list(v: Any) -> List[str]:
        if v is None:
            return []
        if isinstance(v, str):
            return [v]
        return [str(x) if x is not None else "" for x in v]

    r_lbls = _as_str_list(cb_eff.get("reactant_labels"))
    p_lbls = _as_str_list(cb_eff.get("product_labels"))
    lbl_titles = [""] * len(raw_br_items)
    if used_reac_prod:
        for i in range(min(len(r_lbls), len(reac_l))):
            lbl_titles[i] = r_lbls[i]
        for j in range(min(len(p_lbls), len(prod_l))):
            lbl_titles[len(reac_l) + j] = p_lbls[j]
    else:
        for i in range(min(len(r_lbls), len(raw_br_items))):
            lbl_titles[i] = r_lbls[i]
        if p_lbls:
            start_p = max(0, len(raw_br_items) - len(p_lbls))
            for j, pl in enumerate(p_lbls):
                if start_p + j < len(lbl_titles) and pl:
                    lbl_titles[start_p + j] = pl

    base_titles = _as_str_list(cb_eff.get("titles"))
    merged_titles: List[str] = []
    for idx in range(len(raw_br_items)):
        t_val = base_titles[idx] if idx < len(base_titles) and base_titles[idx] else lbl_titles[idx]
        merged_titles.append(t_val)
    if len(base_titles) > len(merged_titles):
        merged_titles.extend(base_titles[len(merged_titles):])

    br_titles, br_subs = _extract_nested_captions(
        raw_br_items,
        merged_titles,
        _as_str_list(cb_eff.get("subtitles")),
    )
    cb_eff["titles"] = br_titles
    cb_eff["subtitles"] = br_subs

    mol_item_specs = [it for it in raw_br_items if not (isinstance(it, dict) and "text" in it)]
    _, br_asms = _assemble_nested_mol_list(
        mol_item_specs,
        intent=intent,
        style=style,
        bundle=bundle,
        prefix=f"cb{step_k}_",
        per_mol_intents=cb_eff.get("per_molecule_intents"),
    )

    mol_seq = 0
    remapped_items: List[Any] = []
    for it in raw_br_items:
        if isinstance(it, dict) and "text" in it:
            remapped_items.append(it)
        else:
            remapped_items.append({"mol": mol_seq})
            mol_seq += 1
    cb_eff["items"] = remapped_items
    cb_eff["max_width_pt"] = 1e9

    br_res = _layout_reaction_row(br_asms, cb_eff, style, bond_len, label_size)
    br_arrows = list(br_res["arrows"])
    br_captions = list(br_res["captions"])
    br_dividers = list(br_res.get("dividers", []))

    tmp_br = AssembledScene(
        style=style,
        molecules=br_asms,
        arrows=br_arrows,
        captions=br_captions,
        dividers=br_dividers,
    )
    bx0, by0, bx1, by1 = _scene_bbox(tmp_br, style, pad=0.0)

    has_multi = bool(br_arrows) or len(br_asms) >= 2 or len(remapped_items) >= 2
    if has_multi:
        last_it = remapped_items[-1]
        if isinstance(last_it, dict) and "mol" in last_it:
            lb = br_asms[int(last_it["mol"])].bbox(pad=0.0)
            br_anchor_x = 0.5 * (lb[0] + lb[2])
        else:
            br_anchor_x = float(br_res.get("last_item_cx", 0.5 * (bx0 + bx1)))
    else:
        if len(br_asms) == 1:
            b0 = br_asms[0].bbox(pad=0.0)
            br_anchor_x = 0.5 * (b0[0] + b0[2])
        else:
            br_anchor_x = 0.5 * (bx0 + bx1)

    stem_reag = str(cb.get("stem_reagent") or "")
    stem_cond = str(cb.get("stem_condition") or "")
    stem_parts = [p for p in (stem_reag, stem_cond) if p]
    stem_txt = "\n".join(stem_parts)
    if stem_txt:
        sp_st = parse_rich_text(stem_txt, default_size=label_size, style=style)
        stem_lbl_w, stem_lbl_h = estimate_spans_width_height(sp_st, default_size=label_size)
    else:
        stem_lbl_w, stem_lbl_h = 0.0, 0.0

    return {
        "spec": cb,
        "scene": tmp_br,
        "bbox": (bx0, by0, bx1, by1),
        "anchor_x": br_anchor_x,
        "width": bx1 - bx0,
        "height": by1 - by0,
        "left_ext": br_anchor_x - bx0,
        "right_ext": bx1 - br_anchor_x,
        "stem_txt": stem_txt,
        "stem_lbl_w": stem_lbl_w,
        "stem_lbl_h": stem_lbl_h,
    }


def _place_borderless_mol_grid(
    mols: List[AssembledMolecule],
    titles: List[str],
    subtitles: List[str],
    *,
    per_row: int,
    start_y: float,
    col_gap: float,
    row_gap: float,
    style: Dict[str, Any],
    bond_len: float,
    cap_sz: float,
    captions_out: List[Dict[str, Any]],
    col_spans: Optional[Sequence[int]] = None,
    extra_slot_dims: Optional[Tuple[float, float]] = None,
) -> Dict[str, Any]:
    """Place a centered borderless molecule grid returning width, bottom_y, and optional trailing slot center."""
    if not mols:
        if extra_slot_dims is None:
            return {"width": 0.0, "bottom_y": start_y, "trailing_slot": None}
        return {
            "width": extra_slot_dims[0],
            "bottom_y": start_y + extra_slot_dims[1],
            "trailing_slot": (0.0, start_y + 0.5 * extra_slot_dims[1]),
        }

    bboxes = [m.bbox(pad=0.35 * bond_len) for m in mols]
    mol_widths = [b[2] - b[0] for b in bboxes]
    sorted_mw = sorted(mol_widths)
    n_mw = len(sorted_mw)
    med_w = (
        0.5 * (sorted_mw[n_mw // 2 - 1] + sorted_mw[n_mw // 2])
        if n_mw % 2 == 0
        else sorted_mw[n_mw // 2]
    )

    item_ws: List[float] = []
    spans: List[int] = []
    for idx in range(len(mols)):
        lbl_w = 0.0
        if idx < len(titles) and titles[idx]:
            sp_t = parse_rich_text(titles[idx], default_size=cap_sz, default_face=1, style=style)
            lbl_w = max(lbl_w, estimate_spans_width_height(sp_t, default_size=cap_sz)[0])
        if idx < len(subtitles) and subtitles[idx]:
            sp_s = parse_rich_text(subtitles[idx], default_size=cap_sz, style=style)
            lbl_w = max(lbl_w, estimate_spans_width_height(sp_s, default_size=cap_sz)[0])
        item_ws.append(max(mol_widths[idx], lbl_w + 8.0))

        if col_spans is not None and idx < len(col_spans) and col_spans[idx] is not None:
            sp_i = max(1, min(per_row, int(col_spans[idx])))
        elif per_row >= 3 and med_w > 1e-6 and mol_widths[idx] > 1.35 * med_w:
            sp_i = min(per_row, 2)
        else:
            sp_i = 1
        spans.append(sp_i)

    # Pack rows sequentially left-to-right wrapping whenever col_cursor + span > per_row
    rows_packed: List[List[Tuple[int, int, int]]] = []
    cur_row_items: List[Tuple[int, int, int]] = []
    col_cursor = 0
    for idx, sp_i in enumerate(spans):
        if cur_row_items and col_cursor + sp_i > per_row:
            rows_packed.append(cur_row_items)
            cur_row_items = []
            col_cursor = 0
        cur_row_items.append((idx, col_cursor, sp_i))
        col_cursor += sp_i
    if cur_row_items:
        rows_packed.append(cur_row_items)

    n_cols_mols = max((cs + sp for row in rows_packed for _, cs, sp in row), default=1)
    fallback_col_w = max(med_w, 3.2 * bond_len)
    col_ws: List[float] = []
    for c in range(per_row):
        w1 = max(
            (item_ws[idx_m] for row in rows_packed for idx_m, cs, sp in row if sp == 1 and cs == c),
            default=0.0,
        )
        col_ws.append(w1 if w1 > 0.0 else fallback_col_w)

    # Proportionally widen spanned columns only if item_w exceeds spanned width
    for row in rows_packed:
        for idx_m, cs, sp in row:
            if sp >= 2:
                spanned_w = sum(col_ws[c] for c in range(cs, cs + sp)) + (sp - 1) * col_gap
                if item_ws[idx_m] > spanned_w:
                    deficit = item_ws[idx_m] - spanned_w
                    base_sum = sum(col_ws[c] for c in range(cs, cs + sp))
                    for c in range(cs, cs + sp):
                        share = (col_ws[c] / base_sum) if base_sum > 1e-6 else (1.0 / sp)
                        col_ws[c] += deficit * share

    last_row = rows_packed[-1]
    last_used_cols = last_row[-1][1] + last_row[-1][2]
    rem_cols = per_row - last_used_cols
    avail_rem_w = (
        sum(col_ws[c] for c in range(last_used_cols, per_row)) + max(0, rem_cols - 1) * col_gap
        if rem_cols >= 1
        else 0.0
    )
    fits_inline = (
        extra_slot_dims is not None
        and rem_cols >= 1
        and extra_slot_dims[0] <= avail_rem_w + 0.35 * col_gap
    )

    active_cols = per_row if fits_inline else n_cols_mols
    total_grid_w = sum(col_ws[:active_cols]) + max(0, active_cols - 1) * col_gap
    col_x0: List[float] = []
    col_x1: List[float] = []
    acc_x = -0.5 * total_grid_w
    for c in range(active_cols):
        col_x0.append(acc_x)
        col_x1.append(acc_x + col_ws[c])
        acc_x += col_ws[c] + col_gap

    cur_y = start_y
    trailing_slot: Optional[Tuple[float, float]] = None
    min_x_used = col_x0[0] if col_x0 else 0.0
    max_x_used = col_x1[-1] if col_x1 else 0.0
    for r_idx, row_items in enumerate(rows_packed):
        has_extra_here = fits_inline and (r_idx == len(rows_packed) - 1)
        row_mols_only_h = max((bboxes[idx_m][3] - bboxes[idx_m][1] for idx_m, _, _ in row_items), default=0.0)
        row_mol_h = max(row_mols_only_h, extra_slot_dims[1]) if (has_extra_here and extra_slot_dims is not None) else row_mols_only_h

        cy_row = cur_y + 0.5 * row_mol_h
        row_bot = cy_row + 0.5 * row_mol_h

        row_placed_grid: List[Tuple[int, float, float]] = []
        row_max_nb3 = cy_row + 0.5 * row_mols_only_h
        row_has_grid_title = False
        row_max_grid_th = 0.0
        for idx_m, cs, sp in row_items:
            mol_asm = mols[idx_m]
            b = bboxes[idx_m]
            cx_cell = 0.5 * (col_x0[cs] + col_x1[cs + sp - 1])
            mol_asm.translate(cx_cell - 0.5 * (b[0] + b[2]), cy_row - 0.5 * (b[1] + b[3]))
            nb = mol_asm.bbox(pad=0.35 * bond_len)
            nvb = _mol_visual_bbox(mol_asm, 0.35 * bond_len, cap_sz)
            bot_m = max(nb[3], nvb[3])
            min_x_used = min(min_x_used, nb[0])
            max_x_used = max(max_x_used, nb[2])
            row_max_nb3 = max(row_max_nb3, bot_m)
            row_bot = max(row_bot, bot_m)
            if idx_m < len(titles) and titles[idx_m]:
                row_has_grid_title = True
                sp_t = parse_rich_text(titles[idx_m], default_size=cap_sz, default_face=1, style=style)
                _, th = estimate_spans_width_height(sp_t, default_size=cap_sz)
                row_max_grid_th = max(row_max_grid_th, th)
            row_placed_grid.append((idx_m, cx_cell, bot_m))

        y_grid_title = row_max_nb3 + 1.05 * cap_sz
        y_grid_sub = (y_grid_title + row_max_grid_th + 0.25 * cap_sz) if row_has_grid_title else y_grid_title
        for idx_m, cx_cell, _ in row_placed_grid:
            if idx_m < len(titles) and titles[idx_m]:
                captions_out.append({
                    "text": titles[idx_m],
                    "x": cx_cell,
                    "y": y_grid_title,
                    "justification": "Center",
                    "color_idx": 3,
                    "face": 1,
                    "size": cap_sz,
                })
                sp_t = parse_rich_text(titles[idx_m], default_size=cap_sz, default_face=1, style=style)
                _, th = estimate_spans_width_height(sp_t, default_size=cap_sz)
                row_bot = max(row_bot, y_grid_title + th + 0.25 * cap_sz)
            if idx_m < len(subtitles) and subtitles[idx_m]:
                captions_out.append({
                    "text": subtitles[idx_m],
                    "x": cx_cell,
                    "y": y_grid_sub,
                    "justification": "Center",
                    "color_idx": 3,
                    "size": cap_sz,
                })
                sp_s = parse_rich_text(subtitles[idx_m], default_size=cap_sz, style=style)
                _, sh = estimate_spans_width_height(sp_s, default_size=cap_sz)
                row_bot = max(row_bot, y_grid_sub + sh)

        if has_extra_here and extra_slot_dims is not None:
            cx_slot = 0.5 * (col_x0[last_used_cols] + col_x1[per_row - 1])
            trailing_slot = (cx_slot, cy_row)
            min_x_used = min(min_x_used, cx_slot - 0.5 * extra_slot_dims[0])
            max_x_used = max(max_x_used, cx_slot + 0.5 * extra_slot_dims[0])
            row_bot = max(row_bot, cy_row + 0.5 * extra_slot_dims[1])

        cur_y = row_bot + (row_gap if r_idx < len(rows_packed) - 1 else 0.0)

    grid_w = max(total_grid_w, max_x_used - min_x_used)
    return {"width": grid_w, "bottom_y": cur_y, "trailing_slot": trailing_slot}


def _layout_minimal_scope_grid(
    asms: List[AssembledMolecule],
    *,
    scene_spec: Dict[str, Any],
    intent: DisplayIntent,
    style: Dict[str, Any],
    bundle: PackBundle,
    bond_len: float,
    label_size: float,
) -> AssembledScene:
    """Minimalist pure B&W borderless substrate scope with top scheme, legend, and unsuccessful substrates."""
    all_mols: List[AssembledMolecule] = []
    arrows: List[Dict[str, Any]] = []
    captions: List[Dict[str, Any]] = []
    frames: List[Dict[str, Any]] = []
    dividers: List[Dict[str, Any]] = []

    cap_sz = float(style.get("caption_size", max(12.0, label_size - 1.5)))
    per_row = max(1, int(scene_spec.get("per_row", 3 if str(style.get("name", "")).lower() == "thesis_clean" else 4)))
    col_gap = float(scene_spec.get("col_gap_bl", 1.7)) * bond_len
    row_gap = float(scene_spec.get("row_gap_bl", 1.25)) * bond_len

    # 1. Optional top_reaction / header_reaction
    top_spec_raw = scene_spec.get("top_reaction") or scene_spec.get("header_reaction")
    top_asms: List[AssembledMolecule] = []
    top_arrows: List[Dict[str, Any]] = []
    top_captions: List[Dict[str, Any]] = []
    top_w = 0.0
    top_min_y = 0.0
    top_max_y = 0.0
    if isinstance(top_spec_raw, dict):
        top_eff = dict(top_spec_raw)
        raw_top_items = list(top_eff.get("items", []))
        if not raw_top_items and (top_eff.get("reactants") or top_eff.get("products") or top_eff.get("smiles")):
            if top_eff.get("smiles"):
                raw_top_items = [
                    {"smiles": it} if isinstance(it, str) else dict(it)
                    for it in top_eff["smiles"]
                ]
            else:
                reac_l = list(top_eff.get("reactants", []))
                prod_l = list(top_eff.get("products", []))
                raw_top_items = [{"smiles": it} if isinstance(it, str) else dict(it) for it in reac_l + prod_l]
                if "connectors" not in top_eff and reac_l and prod_l:
                    conns: List[Dict[str, Any]] = [{"kind": "plus"} for _ in range(max(0, len(reac_l) - 1))]
                    arr_base = dict((top_eff.get("arrows") or [{}])[0]) if top_eff.get("arrows") else {}
                    for k_a in ("reagent", "condition", "failed", "cross"):
                        if k_a in top_eff and k_a not in arr_base:
                            arr_base[k_a] = top_eff[k_a]
                    conns.append({"kind": "arrow", **arr_base})
                    conns.extend({"kind": "plus"} for _ in range(max(0, len(prod_l) - 1)))
                    top_eff["connectors"] = conns

        mol_item_specs = [it for it in raw_top_items if not (isinstance(it, dict) and "text" in it)]
        _, top_asms = _assemble_nested_mol_list(
            mol_item_specs,
            intent=intent,
            style=style,
            bundle=bundle,
            prefix="top_",
            per_mol_intents=top_eff.get("per_molecule_intents"),
        )
        t_titles, t_subs = _extract_nested_captions(
            raw_top_items,
            list(top_eff.get("titles", [])),
            list(top_eff.get("subtitles", [])),
        )
        top_eff["titles"] = t_titles
        top_eff["subtitles"] = t_subs
        # Remap item indices if text slots were mixed in
        mol_seq = 0
        remapped_items: List[Any] = []
        for it in raw_top_items:
            if isinstance(it, dict) and "text" in it:
                remapped_items.append(it)
            else:
                remapped_items.append({"mol": mol_seq})
                mol_seq += 1
        top_eff["items"] = remapped_items
        if top_asms or remapped_items:
            row_res = _layout_reaction_row(top_asms, top_eff, style, bond_len, label_size)
            top_arrows = row_res["arrows"]
            top_captions = row_res["captions"]
            tmp_top = AssembledScene(style=style, molecules=top_asms, arrows=top_arrows, captions=top_captions)
            tb = _scene_bbox(tmp_top, style, pad=0.0)
            cx_top = 0.5 * (tb[0] + tb[2])
            _translate_scene(tmp_top, -cx_top, -tb[1])
            tb2 = _scene_bbox(tmp_top, style, pad=0.0)
            top_w = tb2[2] - tb2[0]
            top_min_y = tb2[1]
            top_max_y = tb2[3]
            all_mols.extend(top_asms)

    # 2. Optional legend box (e.g. G = [*]-substituent with suppressed '*' and perpendicular Wavy bar)
    leg_spec = scene_spec.get("legend") or scene_spec.get("legend_box")
    leg_asm: Optional[AssembledMolecule] = None
    leg_label = ""
    leg_box_w = 0.0
    leg_box_h = 0.0
    leg_lw = 0.9
    leg_lbl_w = 0.0
    if isinstance(leg_spec, dict):
        leg_src = leg_spec if any(k in leg_spec for k in ("smiles", "ir", "sugar_spec")) else (
            (leg_spec.get("items") or [None])[0]
        )
        if leg_src is not None:
            leg_ir = _resolve_scope_item_ir(leg_src, prefix="leg_")
            leg_intent = DisplayIntent(
                style_pack=intent.style_pack,
                abbreviate=intent.abbreviate,
                scene=intent.scene,
            )
            leg_asm = assemble_molecule(leg_ir, intent=leg_intent, style_override=style, bundle=bundle)
            if leg_ir.has_non_closed_shell_features():
                leg_asm.skip_identity_gate = True
            cut_col = _resolve_color_idx(leg_spec.get("cut_color", "fg"), style, default=3)
            for nid, nd in list(leg_asm.nodes.items()):
                is_true_wildcard = (
                    nd.get("symbol") == "*"
                    or (
                        int(nd.get("element", 6)) == 0
                        and nd.get("node_type") not in ("Fragment", "Nickname")
                        and not str(nd.get("custom_text") or "").strip("* ")
                    )
                )
                if is_true_wildcard:
                    nd["node_type"] = "GenericNickname"
                    nd["element"] = 0
                    nd["suppress_label"] = True
                    nd["custom_text"] = None
                    inc_bds = [bd for bd in leg_asm.bonds if nid in (bd["b"], bd["e"])]
                    nbrs = [(bd["e"] if bd["b"] == nid else bd["b"]) for bd in inc_bds]
                    if len(nbrs) == 1:
                        root_id = nbrs[0]
                        if root_id in leg_asm.nodes:
                            p_rt = leg_asm.nodes[root_id]
                            dx_s = float(nd["x"]) - float(p_rt["x"])
                            dy_s = float(nd["y"]) - float(p_rt["y"])
                            ln_s = math.hypot(dx_s, dy_s)
                            if ln_s > 1e-6:
                                tgt_len = 0.75 * bond_len
                                nd["x"] = float(p_rt["x"]) + (dx_s / ln_s) * tgt_len
                                nd["y"] = float(p_rt["y"]) + (dy_s / ln_s) * tgt_len
                        is_stereo_root = any(
                            st.kind == "tetrahedral"
                            and st.atoms
                            and st.atoms[0] == root_id
                            and (st.value in ("R", "S") or st.params.get("parity") in ("CW", "CCW"))
                            for st in leg_ir.stereo
                        )
                        if not is_stereo_root:
                            inc_bds[0]["display"] = ""
                        add_wavy_scission_bar(
                            leg_asm, root_id, nid, bond_len,
                            color_idx=cut_col, line_width=1.4, at_tip=True, w_half_bl=0.32,
                        )
                    elif nbrs:
                        add_wavy_scission_bar(
                            leg_asm, nbrs[0], nid, bond_len,
                            color_idx=cut_col, line_width=1.4, at_tip=True, w_half_bl=0.32,
                        )
            lb = leg_asm.bbox(pad=0.20 * bond_len)
            leg_label = str(leg_spec.get("label", leg_spec.get("prefix", "G =")))
            sp_leg = parse_rich_text(leg_label, default_size=cap_sz, default_face=1, style=style)
            leg_lbl_w, leg_lbl_h = estimate_spans_width_height(sp_leg, default_size=cap_sz)
            leg_box_w = 10.0 + (leg_lbl_w + 8.0 if leg_label else 0.0) + (lb[2] - lb[0]) + 10.0
            leg_box_h = max(lb[3] - lb[1], leg_lbl_h) + 16.0
            leg_lw = float(leg_spec.get("line_width", 0.9))

    # 3. Optional unsuccessful_items
    uns_raw = scene_spec.get("unsuccessful_items") or scene_spec.get("unsuccessful")
    uns_asms: List[AssembledMolecule] = []
    uns_titles: List[str] = []
    uns_subs: List[str] = []
    uns_per_row = per_row
    uns_hdr_lbl: Optional[str] = None
    if uns_raw:
        if isinstance(uns_raw, dict):
            u_items = list(uns_raw.get("items", []))
            uns_titles, uns_subs = _extract_nested_captions(
                u_items,
                list(uns_raw.get("titles", scene_spec.get("unsuccessful_titles", []))),
                list(uns_raw.get("subtitles", scene_spec.get("unsuccessful_subtitles", []))),
            )
            uns_per_row = max(1, int(uns_raw.get("per_row", per_row)))
            uns_hdr_lbl = uns_raw.get("label") or uns_raw.get("title")
        else:
            u_items = list(uns_raw)
            uns_titles, uns_subs = _extract_nested_captions(
                u_items,
                list(scene_spec.get("unsuccessful_titles", [])),
                list(scene_spec.get("unsuccessful_subtitles", [])),
            )
        if u_items:
            _, uns_asms = _assemble_nested_mol_list(
                u_items,
                intent=intent,
                style=style,
                bundle=bundle,
                prefix="uns_",
            )
            all_mols.extend(uns_asms)

    # 4. Layout vertical flow
    cur_y = top_max_y if top_asms or top_arrows or top_captions else 0.0
    arrows.extend(top_arrows)
    captions.extend(top_captions)

    show_div = bool(scene_spec.get("show_divider", bool(top_spec_raw)))
    div_idx_top: Optional[int] = None
    if show_div:
        cur_y += 0.55 * bond_len
        div_lbl = scene_spec.get("divider_label")
        if div_lbl:
            captions.append({
                "text": str(div_lbl),
                "x": 0.0,
                "y": cur_y + 0.65 * cap_sz,
                "justification": "Center",
                "color_idx": 3,
                "face": 1,
                "size": cap_sz,
            })
            cur_y += 1.15 * cap_sz
        div_idx_top = len(dividers)
        dividers.append({"p1": (-100.0, cur_y), "p2": (100.0, cur_y), "color_idx": 3, "line_width": 1.4})
        cur_y += 0.65 * bond_len

    # Main scope grid
    all_mols.extend(asms)
    titles = list(scene_spec.get("titles", []))
    subtitles = list(scene_spec.get("subtitles", []))

    leg_pos = str(leg_spec.get("position") or "").strip().lower() if isinstance(leg_spec, dict) else ""
    can_inline_legend = (
        leg_asm is not None
        and isinstance(leg_spec, dict)
        and leg_pos in ("", "auto", "inline")
        and (leg_spec.get("inline") is not False)
    )
    grid_res = _place_borderless_mol_grid(
        asms,
        titles,
        subtitles,
        per_row=per_row,
        start_y=cur_y,
        col_gap=col_gap,
        row_gap=row_gap,
        style=style,
        bond_len=bond_len,
        cap_sz=cap_sz,
        captions_out=captions,
        col_spans=scene_spec.get("col_spans"),
        extra_slot_dims=(leg_box_w, leg_box_h) if can_inline_legend else None,
    )
    grid_w = grid_res["width"]
    cur_y = grid_res["bottom_y"]

    if leg_asm is not None:
        all_mols.append(leg_asm)
        slot_pt = grid_res.get("trailing_slot") if can_inline_legend else None
        if slot_pt is not None:
            bx0 = slot_pt[0] - 0.5 * leg_box_w
            by0 = slot_pt[1] - 0.5 * leg_box_h
        else:
            cur_y += 0.45 * bond_len
            bx0 = -0.5 * leg_box_w
            by0 = cur_y
            cur_y += leg_box_h
        bx1 = bx0 + leg_box_w
        by1 = by0 + leg_box_h
        frames.append({
            "kind": "rect",
            "x0": bx0,
            "y0": by0,
            "x1": bx1,
            "y1": by1,
            "color_idx": 3,
            "line_width": leg_lw,
            "rect_type": "RoundEdge",
            "corner_radius": 450,
            "z_layer": 0,
        })
        if leg_label:
            captions.append({
                "text": leg_label,
                "x": bx0 + 10.0,
                "y": 0.5 * (by0 + by1) + 0.34 * cap_sz,
                "justification": "Left",
                "color_idx": 3,
                "face": 1,
                "size": cap_sz,
            })
        lb_now = leg_asm.bbox(pad=0.20 * bond_len)
        mol_left = bx0 + 10.0 + (leg_lbl_w + 8.0 if leg_label else 0.0)
        leg_asm.translate(mol_left - lb_now[0], 0.5 * (by0 + by1) - 0.5 * (lb_now[1] + lb_now[3]))

    # Unsuccessful items section
    uns_w = 0.0
    div_idx_uns: Optional[int] = None
    if uns_asms:
        cur_y += 0.55 * bond_len
        div_idx_uns = len(dividers)
        dividers.append({
            "p1": (-100.0, cur_y),
            "p2": (100.0, cur_y),
            "color_idx": 3,
            "line_width": 1.0,
            "line_type": "Dashed",
        })
        cur_y += 0.60 * bond_len
        if uns_hdr_lbl:
            captions.append({
                "text": str(uns_hdr_lbl),
                "x": 0.0,
                "y": cur_y + 0.65 * cap_sz,
                "justification": "Center",
                "color_idx": 3,
                "face": 1,
                "size": cap_sz,
            })
            cur_y += 1.25 * cap_sz
        uns_res = _place_borderless_mol_grid(
            uns_asms,
            uns_titles,
            uns_subs,
            per_row=uns_per_row,
            start_y=cur_y,
            col_gap=col_gap,
            row_gap=row_gap,
            style=style,
            bond_len=bond_len,
            cap_sz=cap_sz,
            captions_out=captions,
        )
        uns_w = uns_res["width"]
        cur_y = uns_res["bottom_y"]

    # Bottom rule
    show_bot = bool(scene_spec.get("show_bottom_rule", bool(top_spec_raw or uns_asms)))
    div_idx_bot: Optional[int] = None
    if show_bot:
        cur_y += 0.45 * bond_len
        div_idx_bot = len(dividers)
        dividers.append({"p1": (-100.0, cur_y), "p2": (100.0, cur_y), "color_idx": 3, "line_width": 1.4})

    # Stretch all full-width horizontal rules uniformly to actual content span
    rule_w = max(top_w, grid_w, uns_w, leg_box_w, 240.0) + 16.0
    x_left = -0.5 * rule_w
    x_right = +0.5 * rule_w
    for d_i in (div_idx_top, div_idx_uns, div_idx_bot):
        if d_i is not None:
            y_d = dividers[d_i]["p1"][1]
            dividers[d_i]["p1"] = (x_left, y_d)
            dividers[d_i]["p2"] = (x_right, y_d)

    footnote = scene_spec.get("footnote")
    if footnote:
        fn_sz = max(10.0, cap_sz - 1.5)
        captions.append({
            "text": str(footnote),
            "x": x_left + 4.0,
            "y": cur_y + 1.25 * fn_sz,
            "justification": "Left",
            "color_idx": 3,
            "size": fn_sz,
        })

    return AssembledScene(
        style=style,
        molecules=all_mols,
        arrows=arrows,
        captions=captions,
        frames=frames,
        dividers=dividers,
    )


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
        sc.meta["tight_canvas"] = bool(scene_spec.get("tight_canvas", style.get("tight_canvas", False)))
        sc.meta["canvas_pad_pt"] = float(scene_spec.get("canvas_pad_pt", style.get("canvas_pad_pt", 14.0)))
        sc.meta["has_slide_frame"] = bool(scene_spec.get("slide_frame"))
        if flatten_affiliated:
            _flatten_affiliated_molecules(sc)
        return sc

    if kind == "text_card":
        sc_tc = _build_text_card(scene_spec, style, bond_len, label_size, AssembledScene)
        _apply_annotations(sc_tc, list(intent.annotations or []), style, bond_len, label_size)
        _apply_slide_header(sc_tc, scene_spec.get("slide_header"), style, bond_len, label_size)
        _apply_slide_frame(sc_tc, scene_spec.get("slide_frame"), style, bond_len, label_size)
        return _finalize_scene(sc_tc)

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
            if _is_no_go_conn(arr_sp):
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
        rxn_w = 0.0
        eff_table_spec = {**scene_spec, **(scene_spec.get("optimization_table") or {})}
        is_three_line = str(eff_table_spec.get("table_style", style.get("default_table_style", "card"))).lower() == "three_line"
        if len(asms) > 0:
            row_res = _layout_reaction_row(
                asms,
                scene_spec,
                style,
                bond_len,
                label_size,
                intent=intent,
                bundle=bundle,
            )
            arrows.extend(row_res["arrows"])
            captions.extend(row_res["captions"])
            dividers.extend(row_res.get("dividers", []))
            if row_res.get("extra_molecules"):
                asms = list(asms) + list(row_res["extra_molecules"])
            min_rx = row_res["min_row_x"]
            rxn_w = row_res["max_row_x"] - (min_rx if min_rx is not None else 0.0)
            tbl_cx = 0.5 * ((min_rx if min_rx is not None else 0.0) + row_res["max_row_x"])
            tbl_top_y = row_res["max_row_y"] + (0.90 if is_three_line else 1.35) * bond_len
        if rxn_w > 0.0:
            eff_table_spec["_reaction_width_pt"] = rxn_w
        tbl = _build_optimization_table(
            eff_table_spec,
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
            dividers=dividers + tbl["dividers"],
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
    has_scope_extras = (
        kind == "scope_grid"
        and any(
            scene_spec.get(k)
            for k in (
                "top_reaction",
                "header_reaction",
                "legend",
                "legend_box",
                "unsuccessful_items",
                "unsuccessful",
                "show_divider",
                "show_bottom_rule",
            )
        )
    )
    is_minimal_scope = (
        kind == "scope_grid"
        and (
            str(scene_spec.get("scope_style", "")).lower() == "minimal_rule"
            or (
                scene_spec.get("scope_style") is None
                and (
                    str(style.get("default_scope_style", "")).lower() == "minimal_rule"
                    or has_scope_extras
                )
            )
        )
    )
    if (
        kind == "single"
        or (kind == "scope_grid" and len(asms) <= 1 and not has_scope_extras and not is_minimal_scope)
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
        row_res = _layout_reaction_row(
            asms,
            scene_spec,
            style,
            bond_len,
            label_size,
            intent=intent,
            bundle=bundle,
        )
        arrows.extend(row_res["arrows"])
        captions.extend(row_res["captions"])
        dividers.extend(row_res.get("dividers", []))
        if row_res.get("extra_molecules"):
            asms = list(asms) + list(row_res["extra_molecules"])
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

    if is_minimal_scope:
        sc_sg = _layout_minimal_scope_grid(
            asms,
            scene_spec=scene_spec,
            intent=intent,
            style=style,
            bundle=bundle,
            bond_len=bond_len,
            label_size=label_size,
        )
        _apply_annotations(sc_sg, list(intent.annotations or []), style, bond_len, label_size)
        if scene_spec.get("card"):
            _wrap_card_around_scene(sc_sg, scene_spec["card"], style, bond_len, label_size)
        _apply_slide_header(sc_sg, scene_spec.get("slide_header"), style, bond_len, label_size)
        _apply_slide_frame(sc_sg, scene_spec.get("slide_frame"), style, bond_len, label_size)
        return _finalize_scene(sc_sg)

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
    n_rows_sg = math.ceil(len(asms) / float(per_row)) if asms else 0
    for row in range(n_rows_sg):
        row_start = row * per_row
        row_end = min(len(asms), row_start + per_row)
        cy_cell = row * cell_h
        row_max_bot = cy_cell
        row_has_t = False
        row_max_th = 0.0
        row_cells: List[Tuple[int, float]] = []
        for idx in range(row_start, row_end):
            col = idx % per_row
            cx_cell = col * cell_w
            mol_asm = asms[idx]
            b = bboxes[idx]
            mol_asm.translate(cx_cell - 0.5 * (b[0] + b[2]), cy_cell - 0.5 * (b[1] + b[3]))
            nb = mol_asm.bbox(pad=0.35 * bond_len)
            nvb = _mol_visual_bbox(mol_asm, 0.35 * bond_len, label_size)
            row_max_bot = max(row_max_bot, nb[3], nvb[3])
            if idx < len(titles) and titles[idx]:
                row_has_t = True
                sp_t = parse_rich_text(titles[idx], default_size=label_size, default_face=1, style=style)
                _, th = estimate_spans_width_height(sp_t, default_size=label_size)
                row_max_th = max(row_max_th, th)
            row_cells.append((idx, cx_cell))
        y_title_sg = row_max_bot + 1.1 * label_size
        y_sub_sg = (y_title_sg + row_max_th + 0.35 * label_size) if row_has_t else y_title_sg
        for idx, cx_cell in row_cells:
            if idx < len(titles) and titles[idx]:
                captions.append({
                    "text": titles[idx],
                    "x": cx_cell,
                    "y": y_title_sg,
                    "justification": "Center",
                    "color_idx": 3,
                    "face": 1,
                })
            if idx < len(subtitles) and subtitles[idx]:
                captions.append({
                    "text": subtitles[idx],
                    "x": cx_cell,
                    "y": y_sub_sg,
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
