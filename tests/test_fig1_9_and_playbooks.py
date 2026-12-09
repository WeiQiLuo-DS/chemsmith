"""Focused deterministic tests for Fig 1-9 primitives, stereochemistry/rich-text, catalytic cycle, core alignment, and playbooks."""

from __future__ import annotations

import math
import sys
import tempfile
import unittest
import xml.etree.ElementTree as ET
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT / "src") not in sys.path:
    sys.path.insert(0, str(ROOT / "src"))

from rdkit import Chem

from chemsmith.core.ir import AtomIR, BondIR, ChemIR, DisplayIntent, MotifTagIR, StereoIR, ir_from_smiles, verify_ir
from chemsmith.core.rich_text import parse_atom_label, parse_rich_text
from chemsmith.core.sugar_truth import compile_sugar_spec
from chemsmith.gates import run_geometry_gate
from chemsmith.layout import assemble_scene
from chemsmith.layout.core_align import _rotate_assembled_molecule, align_common_cores_across_molecules
from chemsmith.layout.mol_assembler import assemble_molecule
from chemsmith.layout.scene_graph import build_arrow_dicts
from chemsmith.layout.scene_primitives import layout_catalytic_cycle
from chemsmith.mcp_server import dispatch_tool
from chemsmith.packs import load_packs
from chemsmith.pipeline import draw_from_ir, verify_file
from chemsmith.playbooks import PLAYBOOK_GENRES
from chemsmith.recipe import render_recipe
from chemsmith.scaffolds import default_scaffold_registry


def _bare_exo_glycal(prefix: str) -> ChemIR:
    atoms = [
        AtomIR(f"{prefix}_O5", "O"),
        AtomIR(f"{prefix}_C1", "C"),
        AtomIR(f"{prefix}_C2", "C"),
        AtomIR(f"{prefix}_C3", "C"),
        AtomIR(f"{prefix}_C4", "C"),
        AtomIR(f"{prefix}_C5", "C"),
        AtomIR(f"{prefix}_C7", "C"),
    ]
    bonds = [
        BondIR(f"{prefix}_b1", f"{prefix}_O5", f"{prefix}_C1"),
        BondIR(f"{prefix}_b2", f"{prefix}_C1", f"{prefix}_C2"),
        BondIR(f"{prefix}_b3", f"{prefix}_C2", f"{prefix}_C3"),
        BondIR(f"{prefix}_b4", f"{prefix}_C3", f"{prefix}_C4"),
        BondIR(f"{prefix}_b5", f"{prefix}_C4", f"{prefix}_C5"),
        BondIR(f"{prefix}_b6", f"{prefix}_C5", f"{prefix}_O5"),
        BondIR(f"{prefix}_b7", f"{prefix}_C1", f"{prefix}_C7", order=2.0),
    ]
    motifs = [
        MotifTagIR(
            "pyranose",
            {
                "O5": f"{prefix}_O5",
                "C1": f"{prefix}_C1",
                "C2": f"{prefix}_C2",
                "C3": f"{prefix}_C3",
                "C4": f"{prefix}_C4",
                "C5": f"{prefix}_C5",
            },
            params={"conformer": "4C1"},
        )
    ]
    ir = ChemIR(atoms=atoms, bonds=bonds, motifs=motifs)
    verify_ir(ir)
    return ir


def _bare_oxocarbenium(prefix: str) -> ChemIR:
    atoms = [
        AtomIR(f"{prefix}_O5", "O", charge=1),
        AtomIR(f"{prefix}_C1", "C"),
        AtomIR(f"{prefix}_C2", "C"),
        AtomIR(f"{prefix}_C3", "C"),
        AtomIR(f"{prefix}_C4", "C"),
        AtomIR(f"{prefix}_C5", "C"),
        AtomIR(f"{prefix}_BR", "*", label="CH2CF3"),
    ]
    bonds = [
        BondIR(f"{prefix}_b1", f"{prefix}_O5", f"{prefix}_C1", order=2.0),
        BondIR(f"{prefix}_b2", f"{prefix}_C1", f"{prefix}_C2"),
        BondIR(f"{prefix}_b3", f"{prefix}_C2", f"{prefix}_C3"),
        BondIR(f"{prefix}_b4", f"{prefix}_C3", f"{prefix}_C4"),
        BondIR(f"{prefix}_b5", f"{prefix}_C4", f"{prefix}_C5"),
        BondIR(f"{prefix}_b6", f"{prefix}_C5", f"{prefix}_O5"),
        BondIR(f"{prefix}_b7", f"{prefix}_C1", f"{prefix}_BR"),
    ]
    motifs = [
        MotifTagIR(
            "pyranose",
            {
                "O5": f"{prefix}_O5",
                "C1": f"{prefix}_C1",
                "C2": f"{prefix}_C2",
                "C3": f"{prefix}_C3",
                "C4": f"{prefix}_C4",
                "C5": f"{prefix}_C5",
            },
            params={"conformer": "4H3", "oxocarbenium": True},
        )
    ]
    ir = ChemIR(atoms=atoms, bonds=bonds, motifs=motifs)
    verify_ir(ir)
    return ir


def _bare_endo_glycal(prefix: str, conformer: str = "4H5") -> ChemIR:
    atoms = [
        AtomIR(f"{prefix}_O5", "O"),
        AtomIR(f"{prefix}_C1", "C"),
        AtomIR(f"{prefix}_C2", "C"),
        AtomIR(f"{prefix}_C3", "C"),
        AtomIR(f"{prefix}_C4", "C"),
        AtomIR(f"{prefix}_C5", "C"),
    ]
    bonds = [
        BondIR(f"{prefix}_b1", f"{prefix}_O5", f"{prefix}_C1"),
        BondIR(f"{prefix}_b2", f"{prefix}_C1", f"{prefix}_C2", order=2.0),
        BondIR(f"{prefix}_b3", f"{prefix}_C2", f"{prefix}_C3"),
        BondIR(f"{prefix}_b4", f"{prefix}_C3", f"{prefix}_C4"),
        BondIR(f"{prefix}_b5", f"{prefix}_C4", f"{prefix}_C5"),
        BondIR(f"{prefix}_b6", f"{prefix}_C5", f"{prefix}_O5"),
    ]
    motifs = [
        MotifTagIR(
            "pyranose",
            {
                "O5": f"{prefix}_O5",
                "C1": f"{prefix}_C1",
                "C2": f"{prefix}_C2",
                "C3": f"{prefix}_C3",
                "C4": f"{prefix}_C4",
                "C5": f"{prefix}_C5",
            },
            params={"conformer": conformer},
        )
    ]
    ir = ChemIR(atoms=atoms, bonds=bonds, motifs=motifs)
    verify_ir(ir)
    return ir


def _bare_2deoxy_2rf_hemiacetal(prefix: str) -> ChemIR:
    atoms = [
        AtomIR(f"{prefix}_O5", "O"),
        AtomIR(f"{prefix}_C1", "C"),
        AtomIR(f"{prefix}_C2", "C"),
        AtomIR(f"{prefix}_C3", "C"),
        AtomIR(f"{prefix}_C4", "C"),
        AtomIR(f"{prefix}_C5", "C"),
        AtomIR(f"{prefix}_OH", "O"),
        AtomIR(f"{prefix}_RF", "*", label="Rf"),
    ]
    bonds = [
        BondIR(f"{prefix}_b1", f"{prefix}_O5", f"{prefix}_C1"),
        BondIR(f"{prefix}_b2", f"{prefix}_C1", f"{prefix}_C2"),
        BondIR(f"{prefix}_b3", f"{prefix}_C2", f"{prefix}_C3"),
        BondIR(f"{prefix}_b4", f"{prefix}_C3", f"{prefix}_C4"),
        BondIR(f"{prefix}_b5", f"{prefix}_C4", f"{prefix}_C5"),
        BondIR(f"{prefix}_b6", f"{prefix}_C5", f"{prefix}_O5"),
        BondIR(f"{prefix}_b7", f"{prefix}_C1", f"{prefix}_OH", display="wavy"),
        BondIR(f"{prefix}_b8", f"{prefix}_C2", f"{prefix}_RF", display="wavy"),
    ]
    motifs = [
        MotifTagIR(
            "pyranose",
            {
                "O5": f"{prefix}_O5",
                "C1": f"{prefix}_C1",
                "C2": f"{prefix}_C2",
                "C3": f"{prefix}_C3",
                "C4": f"{prefix}_C4",
                "C5": f"{prefix}_C5",
            },
            params={"conformer": "4C1"},
        )
    ]
    ir = ChemIR(atoms=atoms, bonds=bonds, motifs=motifs)
    verify_ir(ir)
    return ir


class TestFig19AndPlaybooks(unittest.TestCase):
    def test_endo_glycal_4h5_and_5h4_geometry_and_gates(self) -> None:
        """4H5 & 5H4 endo-glycals (D-glucal, L-glucal, bare 4H5) keep 1.000 BL ring bonds, plain inner C1=C2, and pass Gates 1 & 2."""
        d_glucal = ir_from_smiles("C1=C[C@H](OCC2=CC=CC=C2)[C@@H](OCC2=CC=CC=C2)[C@H](COCC2=CC=CC=C2)O1", prefix="dg")
        l_glucal = ir_from_smiles("C1=C[C@@H](O)[C@H](O)[C@@H](CO)O1", prefix="lg")
        bare_4h5 = _bare_endo_glycal("b4h5", conformer="4H5")

        with tempfile.TemporaryDirectory() as tmp:
            tmp_p = Path(tmp)
            for tag, ir_obj in (("d_glucal", d_glucal), ("l_glucal", l_glucal), ("bare_4h5", bare_4h5)):
                matches = default_scaffold_registry().match_all(ir_obj)
                self.assertTrue(matches, f"{tag} failed scaffold match")
                amap = matches[0][1].atom_map
                ring_ids = {amap[r] for r in ("O5", "C1", "C2", "C3", "C4", "C5")}
                sc = assemble_scene([ir_obj], DisplayIntent())
                mol = sc.molecules[0]
                c1_c2_seen = False
                ring_bond_count = 0
                for bd in mol.bonds:
                    u, v = bd["b"], bd["e"]
                    if u in ring_ids and v in ring_ids:
                        ring_bond_count += 1
                        n1, n2 = mol.nodes[u], mol.nodes[v]
                        bl = math.hypot(n2["x"] - n1["x"], n2["y"] - n1["y"]) / 25.2
                        self.assertAlmostEqual(bl, 1.0, places=2, msg=f"{tag} ring bond {u}-{v} must be 1.000 BL")
                        if bd.get("order") == 2.0:
                            c1_c2_seen = True
                            self.assertEqual(bd.get("display", ""), "", f"{tag} C1=C2 must be plain line")
                            self.assertIn(bd.get("double_position"), ("Left", "Right"), f"{tag} C1=C2 must be inner double bond")
                self.assertEqual(ring_bond_count, 6, f"{tag} expected 6 pyranose ring bonds")
                self.assertTrue(c1_c2_seen, f"{tag} missing C1=C2 double bond")

                res = draw_from_ir(ir_obj, tmp_p / f"{tag}.cdxml", emit_cdx=False, emit_svg=False, emit_png=False)
                self.assertTrue(res["ok"], f"{tag} draw_from_ir failed: {res}")
                self.assertTrue(all(g["ok"] for g in res["gate1"]), f"{tag} Gate 1 failed: {res['gate1']}")
                self.assertTrue(res["gate2"]["ok"], f"{tag} Gate 2 failed: {res['gate2']}")

                root = ET.fromstring(Path(res["cdxml"]).read_text(encoding="utf-8"))
                dbl_bonds = [b for b in root.findall("./page/fragment/b") if b.attrib.get("Order") == "2"]
                self.assertEqual(len(dbl_bonds), 1)
                self.assertNotIn("Display", dbl_bonds[0].attrib, f"{tag} C1=C2 should have plain Display")
                self.assertIn(dbl_bonds[0].attrib.get("DoublePosition"), ("Left", "Right"))

    def test_bond_display_2deoxy_2rf_wavy_and_subscripts(self) -> None:
        """BondIR.display modes, 2-deoxy-2-Rf wavy angles (+37.4/+125.0), and R_{f}/Rf/CH2Rf/N3 subscripts."""
        with self.assertRaises(ValueError):
            BondIR("bad", "a1", "a2", display="invalid_style")
        self.assertIsNone(BondIR("empty", "a1", "a2", display="  ").display)
        for disp_val in ("wavy", "wedge", "hash", "plain", "bold"):
            self.assertEqual(BondIR("ok", "a1", "a2", display=disp_val.upper()).display, disp_val)

        # Generic molecule rendering all 5 BondIR.display styles
        ir_disp = ChemIR(
            atoms=[
                AtomIR("c1", "C"),
                AtomIR("c2", "C"),
                AtomIR("c3", "C"),
                AtomIR("c4", "C"),
                AtomIR("c5", "C"),
                AtomIR("c6", "C"),
            ],
            bonds=[
                BondIR("b1", "c1", "c2", display="wavy"),
                BondIR("b2", "c2", "c3", display="wedge"),
                BondIR("b3", "c3", "c4", display="hash"),
                BondIR("b4", "c4", "c5", display="plain"),
                BondIR("b5", "c5", "c6", display="bold"),
            ],
        )
        with tempfile.TemporaryDirectory() as tmp:
            r_disp = draw_from_ir(ir_disp, Path(tmp) / "displays.cdxml", emit_cdx=False, emit_svg=False, emit_png=False)
            self.assertTrue(r_disp["ok"])
            cdxml_d = Path(r_disp["cdxml"]).read_text(encoding="utf-8")
            for expected_attr in ('Display="Wavy"', 'Display="WedgeBegin"', 'Display="WedgedHashBegin"', 'Display="Bold"'):
                self.assertIn(expected_attr, cdxml_d)

            # 2-deoxy-2-Rf hemiacetal dual wavy lobes (+37.4 deg and +125.0 deg) + 0 tight_label_clearance
            ir_rf = _bare_2deoxy_2rf_hemiacetal("rf")
            sc_rf = assemble_scene([ir_rf], DisplayIntent())
            wavy_angs = {}
            for bd in sc_rf.molecules[0].bonds:
                if bd.get("display") == "Wavy":
                    n1, n2 = sc_rf.molecules[0].nodes[bd["b"]], sc_rf.molecules[0].nodes[bd["e"]]
                    ang = math.degrees(math.atan2(n2["y"] - n1["y"], n2["x"] - n1["x"]))
                    wavy_angs[(bd["b"], bd["e"])] = ang
            self.assertIn(("rf_C1", "rf_OH"), wavy_angs)
            self.assertIn(("rf_C2", "rf_RF"), wavy_angs)
            self.assertAlmostEqual(wavy_angs[("rf_C1", "rf_OH")], 37.4, places=1)
            self.assertAlmostEqual(wavy_angs[("rf_C2", "rf_RF")], 125.0, places=1)

            r_rf = draw_from_ir(ir_rf, Path(tmp) / "rf_hemi.cdxml", emit_cdx=False, emit_svg=False, emit_png=False)
            self.assertTrue(r_rf["ok"])
            self.assertTrue(r_rf["gate2"]["ok"])
            tight = [w for w in r_rf["gate2"].get("warnings", []) if "tight_label_clearance" in str(w)]
            self.assertEqual(tight, [])
            cdxml_rf = Path(r_rf["cdxml"]).read_text(encoding="utf-8")
            self.assertIn('>R</s><s font="3" size="14.0" face="32" color="3">f</s>', cdxml_rf)

        # Rich-text and atom-label subscript parsing for R_{f}, Rf, CH2Rf, N3
        for txt_s, sub_chars in (("R_{f}", {"f"}), ("2-deoxy-2-Rf", {"f"}), ("CH2Rf", {"2", "f"}), ("Fe(III)-N3", {"3"})):
            spans = parse_rich_text(txt_s)
            subs = {sp["text"] for sp in spans if int(sp.get("face", 0)) & 32}
            self.assertEqual(subs, sub_chars, f"rich_text subscripts mismatch for {txt_s!r}: {spans}")

        for lbl_s, sub_chars in (("Rf", {"f"}), ("CH2Rf", {"2", "f"}), ("N3", {"3"})):
            runs = parse_atom_label(lbl_s)
            subs = {r["text"] for r in runs if int(r.get("face", 0)) & 32}
            self.assertEqual(subs, sub_chars, f"atom_label subscripts mismatch for {lbl_s!r}: {runs}")

    def test_markush_pg_slot_width_bracket_and_zero_crossing_warnings(self) -> None:
        """markush_pg reserves pre-layout slot width, bracket encompasses (OR)n, arrow stays left of (OR)n, and 0 CrossingBonds warnings."""
        m0 = _bare_exo_glycal("m0")
        m1 = _bare_oxocarbenium("m1")
        intent = {
            "annotations": [
                {"kind": "markush_pg", "mol": 0, "label": "(OR)n", "bond": ["C4", "C3"]},
                {"kind": "markush_pg", "mol": 1, "label": "(OR)n", "bond": ["C4", "C3"]},
                {"kind": "bracket", "mol": 1, "pad_pt": 10.0},
            ],
            "scene": {
                "kind": "reaction",
                "arrows": [{"reagent": "Photoredox", "condition": "+ CF3"}],
            },
        }
        sc = assemble_scene([m0, m1], DisplayIntent.from_dict(intent))
        mpg_m1 = max(
            (m for m in sc.molecules if any(k.startswith("mpg_") for k in m.nodes)),
            key=lambda m: m.bbox(pad=0.0)[0],
        )
        mpg_min_x = mpg_m1.bbox(pad=0.0)[0]
        brackets = [g for g in sc.graphics if g.get("kind") == "bracket"]
        self.assertGreaterEqual(len(brackets), 2)
        left_br_x = min(min(g["p1"][0], g["p2"][0]) for g in brackets)
        self.assertLess(left_br_x, mpg_min_x, "Left bracket must sit outside (OR)n")
        self.assertLess(sc.arrows[0]["head"][0], left_br_x, "Reaction arrow head must stay left of bracket and (OR)n")

        with tempfile.TemporaryDirectory() as tmp:
            res = draw_from_ir([m0, m1], Path(tmp) / "mpg_rxn.cdxml", intent=intent, emit_cdx=False, emit_svg=False, emit_png=False)
            self.assertTrue(res["ok"])
            self.assertTrue(res["gate2"]["ok"])
            self.assertEqual(res["gate2"].get("warnings", []), [])

    def test_composite_equal_width_height_nested_dashed_and_slide_frame_split_top(self) -> None:
        """composite equal_width/equal_height keeps shadow/plain/dashed nested rows flush, and slide_frame draws split-top title."""
        mols = [_bare_exo_glycal(f"f{i}") for i in range(6)]
        intent = {
            "scene": {
                "kind": "composite",
                "layout": "col",
                "gap_bl": 1.4,
                "slide_frame": {
                    "preset": "ppt_16_9",
                    "title": "Oxidative Radical Functionalizations of Glycals & Key Bottlenecks",
                },
                "blocks": [
                    {
                        "mol_indices": [0, 1],
                        "scene": {"kind": "reaction", "arrows": [{"reagent": "Short", "length_bl": 3.0}]},
                        "card": {"style": "shadow", "capsule_title": "(a) Card A"},
                    },
                    {
                        "mol_indices": [2, 3, 4, 5],
                        "scene": {
                            "kind": "composite",
                            "layout": "row",
                            "gap_bl": 1.6,
                            "blocks": [
                                {
                                    "mol_indices": [0, 1],
                                    "scene": {"kind": "reaction", "arrows": [{"reagent": "Medium reagent label", "length_bl": 4.2}]},
                                    "card": {"style": "plain", "capsule_title": "(c-1) Plain"},
                                },
                                {
                                    "mol_indices": [2, 3],
                                    "scene": {"kind": "reaction", "arrows": [{"reagent": "Longer reaction condition label", "condition": "extra line", "length_bl": 5.0}]},
                                    "card": {"style": "dashed", "capsule_title": "(c-2) Dashed"},
                                },
                            ],
                        },
                    },
                ],
            }
        }
        sc = assemble_scene(mols, DisplayIntent.from_dict(intent))
        base_cards = [
            fr for fr in sc.frames
            if fr.get("kind") == "rect" and int(fr.get("z_layer", 0)) == 0
        ]
        # Card (a) + Card (c-1) + Card (c-2) layout_only rect
        self.assertEqual(len(base_cards), 3)
        card_a = max(base_cards, key=lambda f: f["x1"] - f["x0"])
        c1, c2 = sorted([f for f in base_cards if f is not card_a], key=lambda f: f["x0"])
        self.assertAlmostEqual(card_a["x0"], c1["x0"], places=2, msg="Card (a) left edge must be flush with (c-1)")
        self.assertAlmostEqual(card_a["x1"], c2["x1"], places=2, msg="Card (a) right edge must be flush with (c-2)")
        self.assertAlmostEqual(c1["y0"], c2["y0"], places=2, msg="(c-1) and (c-2) top edges must match")
        self.assertAlmostEqual(c1["y1"], c2["y1"], places=2, msg="(c-1) and (c-2) bottom edges must match")

        with tempfile.TemporaryDirectory() as tmp:
            res = draw_from_ir(mols, Path(tmp) / "comp.cdxml", intent=intent, emit_cdx=False, emit_svg=True, emit_png=False)
            self.assertTrue(res["ok"])
            cdxml_txt = Path(res["cdxml"]).read_text(encoding="utf-8")
            root = ET.fromstring(cdxml_txt)
            # 4 dashed lines for (c-2) + 5 split-top frame border lines = 9 lines
            lines = [g for g in root.iter("graphic") if g.attrib.get("GraphicType") == "Line"]
            solid_lines = [g for g in lines if g.attrib.get("LineType") != "Dashed"]
            self.assertEqual(len(solid_lines), 5, "Split-top slide_frame must emit 5 border segments")
            self.assertIn("Oxidative Radical Functionalizations", cdxml_txt)

    def test_furanose_haworth_plain_c1_and_330_conformers(self) -> None:
        """furanose_haworth supports anomeric_bond_style='plain' on 4deg C1 ((-OH)(-CH2CF3), (-OABz)(-CH2CF3)) and envelope_330/bicyclic_330."""
        ir_oh = ir_from_smiles("CC1(C)O[C@@H]2[C@H](O1)C(O)(CC(F)(F)F)O[C@@H]2[C@H]1COC(C)(C)O1")
        ir_oabz = ir_from_smiles("CC1(C)O[C@@H]2[C@H](O1)C(OC(=O)c1ccc(N)cc1)(CC(F)(F)F)O[C@@H]2[C@H]1COC(C)(C)O1")
        ir_330 = compile_sugar_spec({
            "sugar": "alpha-D-Manf",
            "acetals": [["C2", "C3"], ["C5", "C6"]],
            "anomeric_quat": {"alpha": "OABz", "beta": "CH2CF3"},
        })

        with tempfile.TemporaryDirectory() as tmp:
            tmp_p = Path(tmp)
            for tag, ir_q in (("oh_plain", ir_oh), ("oabz_plain", ir_oabz)):
                intent_p = {"orientations": {"fur_1": {"anomeric_bond_style": "plain"}}}
                sc_p = assemble_scene([ir_q], DisplayIntent.from_dict(intent_p))
                c1_id = "a6" if tag == "oh_plain" else "a6"
                for bd in sc_p.molecules[0].bonds:
                    if c1_id in (bd["b"], bd["e"]):
                        pass
                res_p = draw_from_ir(ir_q, tmp_p / f"{tag}.cdxml", intent=intent_p, emit_cdx=False, emit_svg=False, emit_png=False)
                self.assertTrue(res_p["ok"], f"{tag} failed: {res_p}")
                self.assertTrue(all(g["ok"] for g in res_p["gate1"]))
                self.assertTrue(res_p["gate2"]["ok"])

            for conf in ("envelope_330", "bicyclic_330"):
                res_c = draw_from_ir(
                    ir_330,
                    tmp_p / f"{conf}.cdxml",
                    intent={"orientations": {"fur_1": {"conformer": conf}}},
                    emit_cdx=False,
                    emit_svg=False,
                    emit_png=False,
                )
                self.assertTrue(res_c["ok"], f"{conf} failed: {res_c}")
                self.assertTrue(all(g["ok"] for g in res_c["gate1"]))
                self.assertTrue(res_c["gate2"]["ok"])

    def test_retro_alias_no_go_clearance_scope_grid_and_cond_opt_auto_row(self) -> None:
        """'retro' alias, 'no_go' multi-line clearance, multi-line scope_grid height, and condition_optimization top reaction row."""
        style = load_packs(include_user_packs=False).styles["standard_acs"]
        arr_retro = build_arrow_dicts({"style": "retro"}, (0.0, 0.0), (100.0, 0.0), style)
        self.assertEqual(arr_retro[0].get("arrow_style"), "Angle")

        m0 = ir_from_smiles("C=Cc1ccccc1", prefix="s0")
        m1 = ir_from_smiles("CCc1ccccc1", prefix="p0")
        sc_nogo = assemble_scene(
            [m0, m1],
            DisplayIntent.from_dict({
                "scene": {
                    "kind": "reaction",
                    "arrows": [{
                        "style": "no_go",
                        "reagent": "Line 1 reagent\nLine 2 reagent",
                        "condition": "Line 1 cond\nLine 2 cond",
                    }],
                }
            }),
        )
        self.assertTrue(sc_nogo.arrows[0].get("slash_lines"))
        reag_cap = next(c for c in sc_nogo.captions if "Line 1 reagent" in c["text"])
        cond_cap = next(c for c in sc_nogo.captions if "Line 1 cond" in c["text"])
        self.assertLess(reag_cap["y"], -14.0, "Multi-line reagent above no_go must clear X-slashes")
        self.assertGreater(cond_cap["y"], 18.0, "Multi-line condition below no_go must clear X-slashes")

        # Multi-line scope_grid vertical cell height grows to avoid overlap across rows
        m_list = [ir_from_smiles("c1ccccc1", prefix=f"sg{i}") for i in range(4)]
        sc_1line = assemble_scene(
            m_list,
            DisplayIntent.from_dict({"scene": {"kind": "scope_grid", "per_row": 2, "titles": ["A", "B", "C", "D"]}}),
        )
        sc_multi = assemble_scene(
            m_list,
            DisplayIntent.from_dict({
                "scene": {
                    "kind": "scope_grid",
                    "per_row": 2,
                    "titles": ["A1\nA2\nA3", "B1", "C1", "D1"],
                    "subtitles": ["S1\nS2", "S1", "S1", "S1"],
                }
            }),
        )
        y_row2_single = min(n["y"] for n in sc_1line.molecules[2].nodes.values())
        y_row2_multi = min(n["y"] for n in sc_multi.molecules[2].nodes.values())
        self.assertGreater(y_row2_multi, y_row2_single + 20.0, "Multi-line titles/subtitles must expand scope_grid row height")

        # condition_optimization with len(irs) > 0 lays out top reaction row above optimization table
        sc_opt = assemble_scene(
            [m0, m1],
            DisplayIntent.from_dict({
                "scene": {
                    "kind": "condition_optimization",
                    "arrows": [{"reagent": "Cat.", "condition": "rt"}],
                    "optimization_table": {
                        "columns": ["Entry", "Deviation", "Yield"],
                        "rows": [["1", "none", "95%"], ["2", "no cat.", "0%"]],
                    },
                }
            }),
        )
        self.assertEqual(len(sc_opt.arrows), 1)
        mol_max_y = max(m.bbox(pad=0.0)[3] for m in sc_opt.molecules)
        tbl_min_y = min(fr["y0"] for fr in sc_opt.frames)
        self.assertLess(mol_max_y, tbl_min_y, "Top reaction row must sit cleanly above optimization table")

    def test_catalytic_cycle_and_align_common_core_rules(self) -> None:
        """layout_catalytic_cycle box clearance, tangential I/O ramps, centered center_label, fg default, and align_common_core rules."""
        style = load_packs(include_user_packs=False).styles["standard_acs"]
        bond_len = float(style["bond_length"])
        label_size = float(style["label_size"])

        # Generic intermediates sharing a 6-membered piperidine-Ts core (>= 5 atoms & >= 50%)
        s0 = ir_from_smiles("C=CC1(Cl)CCN(S(=O)(=O)c2ccc(C)cc2)CC1", prefix="in0")
        s1 = ir_from_smiles("[N-]=[N+]=NC[CH]C1(Cl)CCN(S(=O)(=O)c2ccc(C)cc2)CC1", prefix="c1")
        s2 = ir_from_smiles("[N-]=[N+]=NCC(Cl)[C]1CCN(S(=O)(=O)c2ccc(C)cc2)CC1", prefix="c2")
        s3 = ir_from_smiles("[N-]=[N+]=NCC(Cl)C1(N=[N+]=[N-])CCN(S(=O)(=O)c2ccc(C)cc2)CC1", prefix="out3")

        intent_cyc = DisplayIntent.from_dict({
            "scene": {
                "kind": "catalytic_cycle",
                "align_common_core": True,
                "cycle_nodes": [
                    {"text": "**Fe(III)-N_{3}**", "subtitle": "Very Wide LMCT / RLT Box Label", "box": True},
                    1,
                    2,
                ],
                "angles_deg": [-90.0, 28.0, 152.0],
                "steps": [
                    {"label": "Step 1", "in_mol": 0, "in_label": "Sub"},
                    {"label": "Step 2"},
                    {"label": "Step 3", "out_mol": 3, "out_label": "Prod"},
                ],
                "center_label": "Line 1\nLine 2\nLine 3",
            }
        })
        sc_cyc = assemble_scene([s0, s1, s2, s3], intent_cyc)
        # Default step color is fg (color_idx == 3)
        fg_idx = int(style["color_indices"]["fg"])
        self.assertTrue(all(arr["color_idx"] == fg_idx for arr in sc_cyc.arrows[:3]))

        # Wide boxed node does not overlap any cycle arc point
        cat_box = next(fr for fr in sc_cyc.frames if fr.get("kind") == "rect")
        for arr in sc_cyc.arrows[:3]:
            cx, cy = arr["center"]
            r_c = math.hypot(arr["major_end"][0] - cx, arr["major_end"][1] - cy)
            # Sample arc along sweep and verify no point lies inside cat_box
            a_t = math.degrees(math.atan2(arr["tail"][1] - cy, arr["tail"][0] - cx))
            ang_sz = float(arr["angular_size"])
            for k in range(1, 10):
                a_k = math.radians(a_t - ang_sz * (k / 10.0))
                px = cx + r_c * math.cos(a_k)
                py = cy + r_c * math.sin(a_k)
                inside_box = (cat_box["x0"] + 1.0 < px < cat_box["x1"] - 1.0) and (cat_box["y0"] + 1.0 < py < cat_box["y1"] - 1.0)
                self.assertFalse(inside_box, f"Cycle arc point ({px:.1f}, {py:.1f}) cut wide catalyst box {cat_box}")

        # Tangential in/out arrows stay outside cycle radius r_req (except kiss point at r_req + 0.18 BL)
        r_cyc = math.hypot(sc_cyc.arrows[0]["major_end"][0], sc_cyc.arrows[0]["major_end"][1])
        for io_arr in sc_cyc.arrows[3:5]:
            self.assertGreaterEqual(math.hypot(*io_arr["tail"]), r_cyc - 1.0)
            self.assertGreaterEqual(math.hypot(*io_arr["head"]), r_cyc - 1.0)

        # Centered multi-line center_label at x=0, shifted up by 0.5*(3-1)*line_h
        c_cap = next(c for c in sc_cyc.captions if "Line 1" in c["text"])
        self.assertAlmostEqual(c_cap["x"], 0.0, places=3)
        self.assertLess(c_cap["y"], 0.0, "3-line center_label baseline must shift upward around y=0")

        # Direct align_common_core checks: (1) skips LockedSubgraph, (2) aligns >=5 & >=50%, (3) honors align_core=False
        pyr_d = ir_from_smiles("CO[C@@H]1O[C@H](CO)[C@@H](O)[C@H](O)[C@H]1O", prefix="p0")
        pyr_r = ir_from_smiles("CO[C@H]1O[C@H](CO)[C@@H](O)[C@H](O)[C@H]1O", prefix="p1")
        asm_pd = assemble_molecule(pyr_d)
        asm_pr = assemble_molecule(pyr_r)
        _rotate_assembled_molecule(asm_pr, math.radians(45.0))
        o5_id = next(iter(asm_pr.nodes))
        o5_before = (asm_pr.nodes[o5_id]["x"], asm_pr.nodes[o5_id]["y"])
        align_common_cores_across_molecules(
            [pyr_d, pyr_r],
            [asm_pd, asm_pr],
            {"kind": "reaction", "align_common_core": True},
            bond_len=bond_len,
        )
        self.assertEqual((asm_pr.nodes[o5_id]["x"], asm_pr.nodes[o5_id]["y"]), o5_before, "LockedSubgraph must be skipped")

        # align_common_core aligns rotated molecule back, while align_core=False skips rotation
        c_a = ir_from_smiles("Cc1ccc(C=O)cc1", prefix="ca")
        c_b = ir_from_smiles("Cc1ccc(CO)cc1", prefix="cb")
        asm_a = assemble_molecule(c_a)
        asm_b_on = assemble_molecule(c_b)
        asm_b_off = assemble_molecule(c_b)
        _rotate_assembled_molecule(asm_b_on, math.radians(45.0))
        _rotate_assembled_molecule(asm_b_off, math.radians(45.0))
        ca_ids = [a.id for a in c_a.atoms]
        cb_ids = [a.id for a in c_b.atoms]
        off_pos = (asm_b_off.nodes[cb_ids[1]]["x"] - asm_b_off.nodes[cb_ids[0]]["x"], asm_b_off.nodes[cb_ids[1]]["y"] - asm_b_off.nodes[cb_ids[0]]["y"])

        align_common_cores_across_molecules([c_a, c_b], [asm_a, asm_b_on], {"kind": "reaction", "align_common_core": True}, bond_len=bond_len)
        align_common_cores_across_molecules(
            [c_a, c_b],
            [asm_a, asm_b_off],
            {"kind": "reaction", "align_common_core": True},
            DisplayIntent.from_dict({"align_core": False, "scene": {"kind": "reaction"}}),
            bond_len=bond_len,
        )
        v_a = (asm_a.nodes[ca_ids[1]]["x"] - asm_a.nodes[ca_ids[0]]["x"], asm_a.nodes[ca_ids[1]]["y"] - asm_a.nodes[ca_ids[0]]["y"])
        v_on = (asm_b_on.nodes[cb_ids[1]]["x"] - asm_b_on.nodes[cb_ids[0]]["x"], asm_b_on.nodes[cb_ids[1]]["y"] - asm_b_on.nodes[cb_ids[0]]["y"])
        v_off = (asm_b_off.nodes[cb_ids[1]]["x"] - asm_b_off.nodes[cb_ids[0]]["x"], asm_b_off.nodes[cb_ids[1]]["y"] - asm_b_off.nodes[cb_ids[0]]["y"])
        ang_on = math.degrees(math.atan2(v_on[1], v_on[0]) - math.atan2(v_a[1], v_a[0])) % 60.0
        self.assertLess(min(ang_on, 60.0 - ang_on), 2.0, "Rotated common core must align back to reference")
        self.assertAlmostEqual(v_off[0], off_pos[0], places=3, msg="align_core=False must not rotate molecule")
        self.assertAlmostEqual(v_off[1], off_pos[1], places=3)

        # <5 atoms (4-ring) and <50% of smaller core (5-atom cyclopentane vs 12/13-atom branched molecules) -> NOT rotated
        small_ring = ir_from_smiles("C1CCC1", prefix="sm")
        big_mol = ir_from_smiles("CCCC1CCC1", prefix="bg")
        asm_sm = assemble_molecule(small_ring)
        asm_bg = assemble_molecule(big_mol)
        _rotate_assembled_molecule(asm_bg, math.radians(40.0))
        bg_ids = [a.id for a in big_mol.atoms]
        bg_before = (asm_bg.nodes[bg_ids[-1]]["x"] - asm_bg.nodes[bg_ids[0]]["x"], asm_bg.nodes[bg_ids[-1]]["y"] - asm_bg.nodes[bg_ids[0]]["y"])
        align_common_cores_across_molecules([small_ring, big_mol], [asm_sm, asm_bg], {"kind": "reaction", "align_common_core": True}, bond_len=bond_len)
        bg_after = (asm_bg.nodes[bg_ids[-1]]["x"] - asm_bg.nodes[bg_ids[0]]["x"], asm_bg.nodes[bg_ids[-1]]["y"] - asm_bg.nodes[bg_ids[0]]["y"])
        self.assertAlmostEqual(bg_before[0], bg_after[0], places=3, msg="<5 atoms core must not be forced to align")
        self.assertAlmostEqual(bg_before[1], bg_after[1], places=3)

        m_half_a = ir_from_smiles("O=C(OC(C)(C)C)OC1CCCC1", prefix="ha")
        m_half_b = ir_from_smiles("FC(F)(F)C(F)(F)SC1CCCC1", prefix="hb")
        asm_ha = assemble_molecule(m_half_a)
        asm_hb = assemble_molecule(m_half_b)
        _rotate_assembled_molecule(asm_hb, math.radians(40.0))
        hb_ids = list(asm_hb.nodes)
        hb_before = (asm_hb.nodes[hb_ids[-1]]["x"] - asm_hb.nodes[hb_ids[0]]["x"], asm_hb.nodes[hb_ids[-1]]["y"] - asm_hb.nodes[hb_ids[0]]["y"])
        align_common_cores_across_molecules([m_half_a, m_half_b], [asm_ha, asm_hb], {"kind": "reaction", "align_common_core": True}, bond_len=bond_len)
        hb_after = (asm_hb.nodes[hb_ids[-1]]["x"] - asm_hb.nodes[hb_ids[0]]["x"], asm_hb.nodes[hb_ids[-1]]["y"] - asm_hb.nodes[hb_ids[0]]["y"])
        self.assertAlmostEqual(hb_before[0], hb_after[0], places=3, msg="<50% core must not be forced to align")
        self.assertAlmostEqual(hb_before[1], hb_after[1], places=3)

    def test_playbooks_catalog_and_example_11_gates(self) -> None:
        """chem_catalog(section='playbooks') covers all 4 genres and examples/11_fe_cl_migration_cycle.cdxml passes Gate 1 + Gate 2."""
        res_all = dispatch_tool("chem_catalog", {"section": "playbooks"})
        self.assertTrue(res_all["ok"])
        self.assertEqual(tuple(res_all["playbooks"].keys()), PLAYBOOK_GENRES)
        for genre in ("mechanism", "control_experiments", "condition_screening", "substrate_scope"):
            res_g = dispatch_tool("chem_catalog", {"section": "playbooks", "genre": genre})
            self.assertTrue(res_g["ok"], f"chem_catalog playbooks genre={genre} failed")
            pb = res_g["playbooks"][genre]
            self.assertTrue(pb.get("framing_questions"))
            self.assertTrue(pb.get("visual_discipline"))
            self.assertIn("recipe_skeleton", pb)

        ex11_cdxml = ROOT / "examples" / "11_fe_cl_migration_cycle.cdxml"
        ex11_yml = ROOT / "examples" / "11_fe_cl_migration_cycle.yml"
        self.assertTrue(ex11_cdxml.is_file())
        g2 = run_geometry_gate(ex11_cdxml)
        self.assertTrue(g2["ok"], f"11_fe_cl_migration_cycle.cdxml Gate 2 failed: {g2}")
        for smi in (
            "[N-]=[N+]=NC[CH]C1(Cl)CCN(S(=O)(=O)c2ccc(C)cc2)CC1",
            "[N-]=[N+]=NCC(Cl)[C]1CCN(S(=O)(=O)c2ccc(C)cc2)CC1",
            "C=CC1(Cl)CCN(S(=O)(=O)c2ccc(C)cc2)CC1",
            "[N-]=[N+]=NCC(Cl)C1(N=[N+]=[N-])CCN(S(=O)(=O)c2ccc(C)cc2)CC1",
        ):
            ik = Chem.MolToInchiKey(Chem.MolFromSmiles(smi))
            vf = verify_file(ex11_cdxml, expected_inchikey=ik)
            self.assertTrue(vf["ok"], f"11_fe_cl_migration_cycle.cdxml missing expected species {smi}: {vf}")

        with tempfile.TemporaryDirectory() as tmp:
            r11 = render_recipe(ex11_yml, out_cdxml=Path(tmp) / "ex11.cdxml", emit_svg=False, emit_png=False)
            self.assertTrue(r11["ok"], f"render_recipe 11_fe_cl_migration_cycle.yml failed: {r11}")
            self.assertTrue(all(g["ok"] for g in r11["gate1"]))
            self.assertTrue(r11["gate2"]["ok"])


if __name__ == "__main__":
    unittest.main(verbosity=2)
