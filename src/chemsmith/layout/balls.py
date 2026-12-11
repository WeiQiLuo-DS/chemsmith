"""Sugar-ball & schematic substituent replacement layout."""

from __future__ import annotations

import math
from typing import Any, Dict, List, Optional, Set, Tuple

from ..core.ir import AtomIR, BondIR, ChemIR, DisplayIntent, StereoIR
from ..packs import PackBundle
from ..superatom import AbbreviationRegistry
from .models import (
    AssembledMolecule,
    BoxGraphic,
    SphereGraphic,
    _expand_subgraph_selector,
    _resolve_color_idx,
)


def _build_sub_ir(
    ir: ChemIR,
    keep_ids: Set[str],
    cut_bridge_map: Optional[Dict[str, str]] = None,
    stub_element: str = "Cl",
) -> ChemIR:
    """Extract a ChemIR induced subgraph cleanly (optionally turning cut attachment neighbor into a proxy element)."""
    atoms = [a for a in ir.atoms if a.id in keep_ids]
    bonds: List[BondIR] = []
    for b in ir.bonds:
        if b.a in keep_ids and b.b in keep_ids:
            bonds.append(b)
    rev_bridge: Dict[str, str] = {}
    if cut_bridge_map:
        for dummy_id, attach_id in cut_bridge_map.items():
            atoms.append(AtomIR(id=dummy_id, element=stub_element, label=None, role="attachment_stub"))
            bonds.append(BondIR(id=f"stub_{dummy_id}", a=dummy_id, b=attach_id, order=1.0))
            # Map original neighbor (first atom outside keep_ids adjacent to attach_id) -> dummy_id so StereoIR nbr_order stays exact!
            for b in ir.bonds:
                if b.a == attach_id and b.b not in keep_ids:
                    rev_bridge[b.b] = dummy_id
                elif b.b == attach_id and b.a not in keep_ids:
                    rev_bridge[b.a] = dummy_id

    stereo: List[StereoIR] = []
    for st in ir.stereo:
        if not (st.atoms and st.atoms[0] in keep_ids):
            continue
        new_atoms = [rev_bridge.get(a, a) for a in st.atoms]
        new_params = dict(st.params)
        if "nbr_order" in new_params:
            new_params["nbr_order"] = [rev_bridge.get(a, a) for a in new_params["nbr_order"]]
        if "nbr_order" in new_params or rev_bridge:
            stereo.append(StereoIR(kind=st.kind, atoms=new_atoms, value=st.value, source=st.source, params=new_params))
        else:
            stereo.append(st)
    motifs = []
    for m in ir.motifs:
        if all(v in keep_ids for k, v in m.atom_map.items() if k in ("O5", "C1", "C2", "C3", "C4", "C5", "O4", "O6")):
            motifs.append(m)
    return ChemIR(atoms=atoms, bonds=bonds, stereo=stereo, motifs=motifs)




def add_wavy_scission_bar(
    mol_asm: AssembledMolecule,
    root_id: str,
    stub_id: str,
    bond_len: float,
    *,
    color_idx: int = 3,
    line_width: float = 1.6,
    at_tip: bool = False,
    w_half_bl: float = 0.34,
) -> None:
    """Suppress dummy attachment label and place a perpendicular wavy scission bar across or at the tip of the stub bond."""
    if root_id not in mol_asm.nodes or stub_id not in mol_asm.nodes:
        return
    p_root = mol_asm.nodes[root_id]
    p_st = mol_asm.nodes[stub_id]
    p_st["suppress_label"] = True
    p_st["custom_text"] = None
    if at_tip:
        mx_w, my_w = float(p_st["x"]), float(p_st["y"])
    else:
        mx_w = 0.5 * (p_root["x"] + p_st["x"])
        my_w = 0.5 * (p_root["y"] + p_st["y"])
    vx_w = p_st["x"] - p_root["x"]
    vy_w = p_st["y"] - p_root["y"]
    ln_w = math.hypot(vx_w, vy_w) or 1.0
    px_w, py_w = -vy_w / ln_w, vx_w / ln_w
    w_half = float(w_half_bl) * bond_len
    mol_asm.extra_lines.append({
        "p1": (mx_w - px_w * w_half, my_w - py_w * w_half),
        "p2": (mx_w + px_w * w_half, my_w + py_w * w_half),
        "line_type": "Wavy",
        "color_idx": color_idx,
        "line_width": line_width,
    })


def _assemble_with_balls(
    ir: ChemIR,
    intent: DisplayIntent,
    style: Dict[str, Any],
    bundle: PackBundle,
    abbr_registry: AbbreviationRegistry,
    scaffold_registry,
) -> AssembledMolecule:
    from .mol_assembler import _assemble_core

    bond_len = float(style["bond_length"])
    label_size = float(style["label_size"])

    all_ball_atoms: Set[str] = set()
    ball_specs: List[Dict[str, Any]] = []
    adj = {a.id: ir.neighbor_ids(a.id) for a in ir.atoms}

    for bspec in intent.balls:
        sub_ids = _expand_subgraph_selector(list(bspec.get("subgraph_atoms", bspec.get("atoms", []))), ir)
        if not sub_ids:
            continue
        # Find the single crossing bond between main graph and sub_ids
        cuts: List[Tuple[str, str]] = []
        for aid in sub_ids:
            for nb in adj[aid]:
                if nb not in sub_ids:
                    cuts.append((nb, aid))
        if len(cuts) != 1:
            raise ValueError(f"Ball replacement requires exactly 1 connecting bond, got {cuts} for {bspec}")
        main_attach_id, ball_root_id = cuts[0]
        all_ball_atoms |= sub_ids
        ball_specs.append({
            **bspec,
            "sub_ids": sub_ids,
            "main_attach_id": main_attach_id,
            "ball_root_id": ball_root_id,
        })

    # 1. Assemble main molecule WITHOUT the ball subgraphs (replacing each ball root temporarily with dummy 'R' atom so geometry knows exit bond)
    main_keep = {a.id for a in ir.atoms if a.id not in all_ball_atoms}
    # Use a plain Carbon/Oxygen proxy atom during main layout? No! We want main_attach_id (e.g. glycosidic O on acc.C2) to keep its exact position AND exit vector toward placeholder ball!
    main_atoms = [a for a in ir.atoms if a.id in main_keep]
    # Add placeholder anchor node for each ball so main assembly places its 1.0 BL bond vector!
    placeholder_ids: Dict[str, Dict[str, Any]] = {}
    main_bonds = [b for b in ir.bonds if b.a in main_keep and b.b in main_keep]
    for idx, binfo in enumerate(ball_specs):
        ph_id = f"__ball_ph_{idx + 1}"
        main_atoms.append(AtomIR(id=ph_id, element="C", role="ball_placeholder"))
        main_bonds.append(BondIR(id=f"__ball_b_{idx + 1}", a=binfo["main_attach_id"], b=ph_id, order=1.0))
        binfo["placeholder_id"] = ph_id
        placeholder_ids[ph_id] = binfo

    main_stereo = [st for st in ir.stereo if all(a in main_keep for a in st.atoms[:1])]
    main_motifs = [
        m for m in ir.motifs
        if all(v in main_keep for k, v in m.atom_map.items() if k in ("O5", "C1", "C2", "C3", "C4", "C5", "O4", "O6"))
    ]
    main_ir = ChemIR(atoms=main_atoms, bonds=main_bonds, stereo=main_stereo, motifs=main_motifs)
    # Prevent superatom folding from collapsing the main_attach + __ball_ph_N placeholder into "OMe"!
    ph_expand = list(intent.abbreviate.get("expand", []))
    for binfo in ball_specs:
        ph_expand.extend([binfo["main_attach_id"], binfo["placeholder_id"]])
    main_intent = DisplayIntent(
        style_pack=intent.style_pack,
        abbreviate={**intent.abbreviate, "expand": ph_expand},
        balls=[],
        orientations=intent.orientations,
        highlights=intent.highlights,
        scene=intent.scene,
        layout_policy=intent.layout_policy,
    )
    main_asm = _assemble_core(main_ir, main_intent, style, abbr_registry, scaffold_registry, bond_len, label_size)

    # 2. Replace each placeholder node with a shaded Orbital sphere!
    spheres: List[SphereGraphic] = []
    boxes: List[BoxGraphic] = []
    main_asm.ir = ir  # keep original full ChemIR

    stitch_records: List[Dict[str, Any]] = []
    legend_asms: List[AssembledMolecule] = []
    visible_ball_items: List[Tuple[AssembledMolecule, SphereGraphic, Dict[str, Any], Dict[str, Any]]] = []
    hidden_legends: Dict[str, AssembledMolecule] = {}

    for idx, binfo in enumerate(ball_specs):
        ph_id = binfo["placeholder_id"]
        ph_node = main_asm.nodes.pop(ph_id)
        attach_id = binfo["main_attach_id"]
        attach_node = main_asm.nodes[attach_id]
        dx = ph_node["x"] - attach_node["x"]
        dy = ph_node["y"] - attach_node["y"]
        d = math.hypot(dx, dy) or 1.0
        radius = 0.62 * bond_len
        cx = attach_node["x"] + (dx / d) * (1.20 * bond_len)
        cy = attach_node["y"] + (dy / d) * (1.20 * bond_len)

        link_style = binfo.get("link_style", "")
        link_col = _resolve_color_idx(binfo.get("link_color", "accent_purple" if "violet" in link_style or "purple" in link_style else "fg"), style)
        main_asm.bonds = [b for b in main_asm.bonds if ph_id not in (b["b"], b["e"])]
        if attach_node.get("element") == 8 and not attach_node.get("custom_text"):
            attach_node["explicit_label"] = "O"

        ball_color = _resolve_color_idx(binfo.get("color", "ball_pink"), style, default=9)
        sp = SphereGraphic(
            label=binfo.get("label", "Sugar"),
            cx=cx,
            cy=cy,
            radius=radius,
            color_idx=ball_color,
            text_color_idx=3,
            attach_atom_id=attach_id,
            display_link="Bold" if "bold" in link_style.lower() else "",
            link_color_idx=link_col,
        )
        spheres.append(sp)

        # Always build donor_asm so Gate 1 can verify shared/hidden legend balls independently!
        stub_id = f"__legend_stub_{idx + 1}"
        donor_ir = _build_sub_ir(ir, binfo["sub_ids"], cut_bridge_map={stub_id: binfo["ball_root_id"]}, stub_element="Cl")
        donor_intent = DisplayIntent(
            style_pack=intent.style_pack,
            abbreviate={**intent.abbreviate, "expand": list(intent.abbreviate.get("expand", [])) + [stub_id, binfo["ball_root_id"]]},
            balls=[],
            orientations=intent.orientations,
            highlights=intent.highlights,
            scene=intent.scene,
        )
        donor_asm = _assemble_core(donor_ir, donor_intent, style, abbr_registry, scaffold_registry, bond_len, label_size)
        cut_style = str(binfo.get("cut_style", "R")).lower()
        if stub_id in donor_asm.nodes:
            donor_asm.nodes[stub_id]["node_type"] = "GenericNickname"
            donor_asm.nodes[stub_id]["element"] = 0
            donor_asm.nodes[stub_id]["custom_text"] = "R"
            donor_asm.nodes[stub_id]["legend_stub_for"] = binfo["ball_root_id"]
            if cut_style == "wavy" and binfo["ball_root_id"] in donor_asm.nodes:
                add_wavy_scission_bar(
                    donor_asm,
                    binfo["ball_root_id"],
                    stub_id,
                    bond_len,
                    color_idx=_resolve_color_idx(binfo.get("cut_color", "accent_blue"), style, default=4),
                    line_width=1.6,
                )

        has_inline_legend = bool(binfo.get("legend_box", True))
        st_rec = {
            "label": sp.label,
            "main_attach_id": attach_id,
            "ball_root_id": binfo["ball_root_id"],
            "stub_id": stub_id,
            "sub_atom_ids": sorted(binfo["sub_ids"]),
            "has_inline_legend": has_inline_legend,
        }
        stitch_records.append(st_rec)
        if has_inline_legend:
            legend_asms.append(donor_asm)
            visible_ball_items.append((donor_asm, sp, st_rec, binfo))
        else:
            hidden_legends[sp.label] = donor_asm

    # Place visible legend boxes cleanly above-left or right of the main molecule!
    main_asm.spheres = spheres
    main_box = main_asm.bbox(pad=0.6 * bond_len)
    cur_right_limit = main_box[0] - 0.8 * bond_len
    cur_left_limit = main_box[2] + 1.0 * bond_len
    for donor_asm, sp, st_rec, bspec in visible_ball_items:
        db = donor_asm.bbox(pad=0.65 * bond_len)
        dw = db[2] - db[0]
        dh = db[3] - db[1]
        icon_pad_left = 3.0 * bond_len
        box_w = dw + icon_pad_left
        box_h = max(dh, 2.4 * bond_len)
        side = str(bspec.get("legend_side", "left")).lower()
        if side == "right":
            bx0 = cur_left_limit
            bx1 = bx0 + box_w
            by0 = 0.5 * (main_box[1] + main_box[3]) - 0.5 * box_h
            by1 = by0 + box_h
            cur_left_limit = bx1 + 0.6 * bond_len
        else:
            bx1 = cur_right_limit
            bx0 = bx1 - box_w
            by0 = main_box[1] - 0.5 * bond_len
            by1 = by0 + box_h
            cur_right_limit = bx0 - 0.6 * bond_len

        dx = (bx0 + icon_pad_left) - db[0]
        dy = (by0 + 0.5 * (box_h - dh)) - db[1]
        donor_asm.translate(dx, dy)

        mini_cx = bx0 + 0.85 * bond_len
        mini_cy = 0.5 * (by0 + by1)
        box_col = _resolve_color_idx(bspec.get("box_color", "fg"), style, default=3)
        leg_sym = str(bspec.get("legend_symbol", "="))
        boxes.append(
            BoxGraphic(
                x0=bx0,
                y0=by0,
                x1=bx1,
                y1=by1,
                caption=leg_sym,
                caption_xy=(mini_cx + 0.88 * bond_len, mini_cy + 0.35 * label_size),
                rounded=True,
                color_idx=box_col,
            )
        )
        spheres.append(
            SphereGraphic(
                label=sp.label,
                cx=mini_cx,
                cy=mini_cy,
                radius=0.52 * bond_len,
                color_idx=sp.color_idx,
                text_color_idx=3,
                attach_atom_id="",
            )
        )

        for nid, nd in donor_asm.nodes.items():
            nd["legend_group"] = sp.label
            main_asm.nodes[nid] = nd
        for bd in donor_asm.bonds:
            bd["legend_group"] = sp.label
            main_asm.bonds.append(bd)
        main_asm.extra_lines.extend(donor_asm.extra_lines)

    main_asm.spheres = spheres
    main_asm.boxes = boxes
    main_asm.ball_stitch_info = {"balls": stitch_records, "hidden_legends": hidden_legends}
    return main_asm


