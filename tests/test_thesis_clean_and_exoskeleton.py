"""Tests for thesis_clean academic layout suite, circular arc geometry, and dsh-exoskeleton bridge."""

from __future__ import annotations

import sys
import tempfile
import unittest
import xml.etree.ElementTree as ET
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT / "src") not in sys.path:
    sys.path.insert(0, str(ROOT / "src"))

from chemsmith.canvas import VArc, VLine, cdxml_to_vector_doc
from chemsmith.canvas.vector_doc import compute_circular_arc_draw
from chemsmith.core import DisplayIntent, ir_from_smiles
from chemsmith.core.ir import normalize_style_pack_value
from chemsmith.gates.geometry_gate import run_geometry_gate
from chemsmith.packs import load_packs
from chemsmith.pipeline import draw_from_ir, preview_file, verify_file
from chemsmith.recipe import render_recipe


class TestThesisCleanAndExoskeleton(unittest.TestCase):
    def test_thesis_clean_preset_aliases_halos_and_tight_canvas(self) -> None:
        bundle = load_packs(include_user_packs=False)
        self.assertIn("thesis_clean", bundle.styles)
        self.assertEqual(normalize_style_pack_value("academic_thesis"), "thesis_clean")
        self.assertEqual(normalize_style_pack_value("manuscript_clean"), "thesis_clean")

        ir = ir_from_smiles("CO[C@@H]1O[C@H](CO)[C@@H](O)[C@H](O)[C@H]1O")
        with tempfile.TemporaryDirectory() as tmp:
            p_no_halo = Path(tmp) / "tight_no_halo.cdxml"
            res_nh = draw_from_ir(
                ir,
                p_no_halo,
                intent={
                    "style_pack": "thesis_clean",
                    "highlights": [{"atoms": ["a3"], "style": "halo", "color": "highlight_peach"}],
                },
                emit_svg=True,
                emit_png=True,
            )
            self.assertTrue(res_nh["ok"], res_nh)
            txt_nh = p_no_halo.read_text(encoding="utf-8")
            self.assertNotIn("Times New Roman", txt_nh)
            self.assertIn('ChainAngle="120"', txt_nh)
            self.assertIn('LabelFace="96"', txt_nh)
            self.assertIn('CaptionSize="12.0"', txt_nh)

            root_nh = ET.fromstring(txt_nh)
            page_nh = root_nh.find("page")
            self.assertIsNotNone(page_nh)
            self.assertEqual(page_nh.attrib.get("DrawingSpace"), "pages")
            pw = float(page_nh.attrib["Width"])
            ph = float(page_nh.attrib["Height"])
            self.assertLess(pw, 540.0)
            self.assertLess(ph, 720.0)

            ovals_nh = [
                g for g in root_nh.iter("graphic") if g.attrib.get("GraphicType") == "Oval"
            ]
            self.assertEqual(len(ovals_nh), 0)

            prev = preview_file(
                p_no_halo,
                out_svg=Path(tmp) / "prev.svg",
                out_png=Path(tmp) / "prev.png",
            )
            self.assertTrue(prev["ok"])
            svg_root = ET.fromstring(Path(prev["svg"]).read_text(encoding="utf-8"))
            svg_w = float(svg_root.attrib["width"])
            svg_h = float(svg_root.attrib["height"])
            self.assertLess(svg_w, 540.0)
            self.assertLess(svg_h, 720.0)
            self.assertAlmostEqual(svg_w, pw, delta=20.0)
            self.assertAlmostEqual(svg_h, ph, delta=20.0)

            p_halo = Path(tmp) / "tight_allow_halo.cdxml"
            res_h = draw_from_ir(
                ir,
                p_halo,
                intent={
                    "style_pack": "thesis_clean",
                    "highlights": [{"atoms": ["a3"], "style": "halo", "color": "highlight_peach"}],
                    "scene": {"allow_halos": True},
                },
                emit_svg=True,
                emit_png=False,
            )
            self.assertTrue(res_h["ok"], res_h)
            root_h = ET.fromstring(p_halo.read_text(encoding="utf-8"))
            ovals_h = [
                g for g in root_h.iter("graphic") if g.attrib.get("GraphicType") == "Oval"
            ]
            self.assertGreaterEqual(len(ovals_h), 1)

    def test_three_line_condition_optimization_table(self) -> None:
        base_items = [
            {"smiles": "O[C@H]1[C@H](O)[C@@H](CO)O[C@@H](Br)[C@@H]1O"},
            {"smiles": "O[C@H]1[C@H](O)[C@@H](CO)O[C@@H](c2ccc(F)cc2)[C@@H]1O"},
        ]
        rows = [
            ["1", "NiBr2·glyme, dtbbpy, K3PO4, DME", "41%"],
            ["2", "Ni(cod)2, bpy, Na2CO3, THF", "56%"],
            ["3", "NiCl2·dme, phen, Cs2CO3, dioxane", "68%"],
            ["4", "NiBr2·glyme, dOMe-bpy, KF, DMA", "79%"],
            ["5", "NiBr2·glyme, **L4**, K3PO4, DME", "93%"],
        ]
        recipe_flat = {
            "style_pack": "thesis_clean",
            "items": base_items,
            "scene": {
                "kind": "condition_optimization",
                "gap_bl": 0.9,
                "connectors": [
                    {"kind": "arrow", "reagent": "4-FC6H4-Bpin, [Ni]", "condition": "Base, DME, rt, 12 h", "length_bl": 2.8},
                ],
                "titles": ["**1** (0.1 mmol)", "**2**"],
                "table_style": "three_line",
                "columns": ["Entry", "Conditions", "Yield^{[a]}"],
                "rows": rows,
                "highlight_yield_rows": [5],
                "best_yield_color": "thesis_yield_navy",
                "footnote": "[a] Yields were determined by ^{19}F NMR using PhCF3 as internal standard.",
            },
        }
        recipe_nested = {
            "style_pack": "thesis_clean",
            "items": base_items,
            "scene": {
                "kind": "condition_optimization",
                "gap_bl": 0.9,
                "connectors": [
                    {"kind": "arrow", "reagent": "4-FC6H4-Bpin, [Ni]", "condition": "Base, DME, rt, 12 h", "length_bl": 2.8},
                ],
                "optimization_table": {
                    "table_style": "three_line",
                    "columns": ["Entry", "Conditions", "Yield^{[a]}"],
                    "rows": rows,
                    "highlight_yield_rows": [5],
                    "best_yield_color": "thesis_yield_navy",
                    "footnote": "[a] Yields were determined by ^{19}F NMR using PhCF3 as internal standard.",
                },
            },
        }
        with tempfile.TemporaryDirectory() as tmp:
            for tag, rec in (("flat", recipe_flat), ("nested", recipe_nested)):
                cdxml_p = Path(tmp) / f"opt_{tag}.cdxml"
                res = render_recipe(rec, out_cdxml=cdxml_p, emit_svg=True, emit_png=True)
                self.assertTrue(res["ok"], f"{tag} failed: {res}")
                self.assertTrue(res["gate2"]["ok"])
                self.assertTrue(all(g["ok"] for g in res["gate1"]))

                root = ET.fromstring(cdxml_p.read_text(encoding="utf-8"))
                page = root.find("page")
                self.assertLessEqual(float(page.attrib["Width"]), 560.0)
                self.assertNotIn("Times New Roman", cdxml_p.read_text(encoding="utf-8"))

                rects = [g for g in page.findall("graphic") if g.attrib.get("GraphicType") == "Rectangle"]
                self.assertEqual(rects, [], "three_line table must have 0 box/fill rectangles")

                lines = [g for g in page.findall("graphic") if g.attrib.get("GraphicType") == "Line"]
                self.assertEqual(len(lines), 3)
                self.assertEqual([ln.attrib.get("color") for ln in lines], ["3", "3", "3"])
                self.assertEqual([ln.attrib.get("LineWidth") for ln in lines], ["1.60", "1.00", "1.60"])

                # Verify #004080 is at color index 25 (24th child of colortable -> index 2 + 23 = 25)
                colors = root.find("colortable").findall("color")
                col_25 = colors[25 - 2]
                self.assertAlmostEqual(float(col_25.attrib["r"]), 0.0, places=2)
                self.assertAlmostEqual(float(col_25.attrib["g"]), 0x40 / 255.0, places=2)
                self.assertAlmostEqual(float(col_25.attrib["b"]), 0x80 / 255.0, places=2)

                yield_spans = []
                entry5_spans = []
                cond5_spans = []
                sup_19_found = False
                for t in page.findall("t"):
                    full_txt = "".join(s.text or "" for s in t.findall("s"))
                    for s in t.findall("s"):
                        if (s.text or "") == "19" and s.attrib.get("face") == "64":
                            sup_19_found = True
                    if full_txt == "93%":
                        yield_spans.extend(t.findall("s"))
                    elif full_txt == "5":
                        entry5_spans.extend(t.findall("s"))
                    elif "NiBr2" in full_txt and "L4" in full_txt:
                        cond5_spans.extend(t.findall("s"))
                self.assertTrue(sup_19_found, "Expected ^{19} superscript span in 19F NMR footnote")
                self.assertTrue(yield_spans)
                self.assertTrue(all(s.attrib.get("color") == "25" and s.attrib.get("face") == "1" for s in yield_spans))
                self.assertTrue(entry5_spans and all(s.attrib.get("color") == "3" for s in entry5_spans))
                self.assertTrue(cond5_spans and all(s.attrib.get("color") == "3" for s in cond5_spans))

    def test_wrapped_reaction_and_nogo_cross_roundtrip(self) -> None:
        recipe = {
            "style_pack": "thesis_clean",
            "items": [
                {"smiles": "O[C@H]1[C@H](O)[C@@H](CO)O[C@@H](O)[C@@H]1O"},
                {"smiles": "CO[C@@H]1O[C@H](CO)[C@@H](O)[C@H](O)[C@H]1O"},
                {"smiles": "CO[C@@H]1O[C@H](CO)[C@@H](OCc2ccccc2)[C@H](OCc2ccccc2)[C@H]1O"},
                {"smiles": "CO[C@@H]1O[C@H](CO)[C@@H](OCc2ccccc2)[C@H](OCc2ccccc2)[C@H]1F"},
                {"smiles": "CO[C@@H]1O[C@H](CO)[C@@H](OCc2ccccc2)[C@H](OCc2ccccc2)[C@H]1N"},
            ],
            "scene": {
                "kind": "reaction",
                "wrap_after": 2,
                "max_width_pt": 500.0,
                "continuation_arrow": True,
                "steps": [
                    {"reagent": "MeOH, H^{+}", "condition": "65 °C, 4 h"},
                    {"reagent": "BnBr, NaH", "condition": "DMF, 84%"},
                    {"reagent": "DAST, CH2Cl2", "condition": "78%"},
                    {"reagent": "NH3, MeOH", "condition": "N.R.", "failed": True, "arrow_style": "no_go"},
                ],
                "titles": ["**3a**", "**3b**", "**3c**", "**3d**", "**3e**"],
            },
        }
        with tempfile.TemporaryDirectory() as tmp:
            cdxml_p = Path(tmp) / "wrapped_nogo.cdxml"
            res = render_recipe(recipe, out_cdxml=cdxml_p, emit_svg=True, emit_png=True)
            self.assertTrue(res["ok"], res)
            self.assertTrue(res["gate2"]["ok"])
            self.assertTrue(all(g["ok"] for g in res["gate1"]))

            root = ET.fromstring(cdxml_p.read_text(encoding="utf-8"))
            page = root.find("page")
            arrows = page.findall("arrow")
            self.assertEqual(len(arrows), 4)
            # Row 2 starts with a leading continuation arrow near the left margin (smaller x than row 1 arrow)
            row1_arr_x = float(arrows[0].attrib["Tail3D"].split()[0])
            row2_arr_x = float(arrows[1].attrib["Tail3D"].split()[0])
            row1_arr_y = float(arrows[0].attrib["Tail3D"].split()[1])
            row2_arr_y = float(arrows[1].attrib["Tail3D"].split()[1])
            self.assertGreater(row2_arr_y, row1_arr_y + 40.0)
            self.assertLess(row2_arr_x, row1_arr_x)

            nogo_arrows = [a for a in arrows if a.attrib.get("NoGo") == "Cross"]
            self.assertEqual(
                nogo_arrows,
                [],
                "Failed arrows should emit portable geometric cross lines without duplicate NoGo='Cross'",
            )
            line_graphics = [g for g in page.findall("graphic") if g.attrib.get("GraphicType") == "Line"]
            self.assertEqual(len(line_graphics), 2, "Expected 2 crisp geometric cross strokes on failed arrow")
            self.assertTrue(all(g.attrib.get("LineWidth") == "1.60" for g in line_graphics))

            vdoc = cdxml_to_vector_doc(cdxml_p)
            cross_lines = [it for it in vdoc.items if isinstance(it, VLine) and abs(it.width - 1.60) < 1e-3]
            self.assertEqual(len(cross_lines), 2)

            # External CDXML files using native <arrow NoGo="Cross"/> must still synthesize 2 VLine strokes
            ext_nogo_p = Path(tmp) / "external_nogo_cross.cdxml"
            ext_nogo_p.write_text(
                '<?xml version="1.0" encoding="UTF-8"?>\n'
                '<CDXML BondLength="24.0" LabelSize="12.0" LineWidth="1.20" BoldWidth="3.20">\n'
                '  <colortable><color r="1" g="1" b="1"/><color r="0" g="0" b="0"/></colortable>\n'
                '  <page id="1" Width="200" Height="100">\n'
                '    <arrow id="2" Z="2" Tail3D="40 50 0" Head3D="140 50 0" '
                'ArrowheadHead="Full" ArrowheadType="Solid" HeadSize="1000" NoGo="Cross" color="3"/>\n'
                '  </page>\n'
                '</CDXML>\n',
                encoding="utf-8",
            )
            ext_vdoc = cdxml_to_vector_doc(ext_nogo_p)
            ext_cross_lines = [it for it in ext_vdoc.items if isinstance(it, VLine) and abs(it.z - 51.0) < 1e-3]
            self.assertEqual(len(ext_cross_lines), 2)
            self.assertTrue(all(ln.width >= 1.8 for ln in ext_cross_lines))

    def test_minimal_scope_grid_with_legend_and_unsuccessful(self) -> None:
        recipe = {
            "style_pack": "thesis_clean",
            "items": [
                {"smiles": "Fc1ccc(C2COCC2)cc1"},
                {"smiles": "COc1ccc(C2COCC2)cc1"},
                {"smiles": "CC(=O)c1ccc(C2COCC2)cc1"},
                {"smiles": "FC(F)(F)c1ccc(C2COCC2)cc1"},
                {"smiles": "Cc1cccc(C2COCC2)c1"},
                {"smiles": "Clc1ccc(C2COCC2)cn1"},
            ],
            "scene": {
                "kind": "scope_grid",
                "top_reaction": {
                    "reactants": ["BrC1COCC1", {"text": "Ar–B(OH)_{2}"}],
                    "products": ["c1ccc(C2COCC2)cc1"],
                    "reagent": "NiBr2 (5 mol%), **L4**",
                    "condition": "K3PO4, DME, rt",
                },
                "show_divider": True,
                "per_row": 3,
                "titles": [
                    "**5a**, 92%",
                    "**5b**, 95% (98%^{[a]})",
                    "**5c**, 86%",
                    "**5d**, 89%",
                    "**5e**, 81%",
                    "**5f**, 77%",
                ],
                "legend": {
                    "label": "G =",
                    "smiles": "[*]c1nc2ccccc2[nH]1",
                },
                "unsuccessful_items": [
                    {"smiles": "O=[N+]([O-])c1ccc(C2COCC2)cc1", "title": "**5g**, N.D."},
                    {"smiles": "Nc1ccc(C2COCC2)cc1", "title": "**5h**, messy"},
                ],
                "footnote": "[a] Isolated yield on 1.0 mmol scale.",
            },
        }
        with tempfile.TemporaryDirectory() as tmp:
            cdxml_p = Path(tmp) / "scope.cdxml"
            res = render_recipe(recipe, out_cdxml=cdxml_p, emit_svg=True, emit_png=True)
            self.assertTrue(res["ok"], res)
            self.assertTrue(res["gate2"]["ok"])
            # 2 top reaction + 6 main scope + 2 unsuccessful = 10 verifiable closed-shell molecules; [*] stub is skipped cleanly
            self.assertEqual(len(res["gate1"]), 10)
            self.assertTrue(all(g["ok"] for g in res["gate1"]))

            root = ET.fromstring(cdxml_p.read_text(encoding="utf-8"))
            page = root.find("page")
            lines = [g for g in page.findall("graphic") if g.attrib.get("GraphicType") == "Line"]
            solid_rules = [ln for ln in lines if not ln.attrib.get("LineType") and ln.attrib.get("color") == "3"]
            dashed_rules = [ln for ln in lines if ln.attrib.get("LineType") == "Dashed"]
            wavy_bars = [ln for ln in lines if ln.attrib.get("LineType") == "Wavy"]
            self.assertGreaterEqual(len(solid_rules), 2)
            self.assertEqual(len(dashed_rules), 1)
            self.assertEqual(len(wavy_bars), 1)

            rects = [g for g in page.findall("graphic") if g.attrib.get("GraphicType") == "Rectangle"]
            self.assertEqual(len(rects), 1)
            self.assertEqual(rects[0].attrib.get("RectangleType"), "RoundEdge")

            fn_caps = [t for t in page.findall("t") if "Isolated yield" in "".join(s.text or "" for s in t.findall("s"))]
            self.assertEqual(len(fn_caps), 1)
            self.assertEqual(fn_caps[0].attrib.get("Justification"), "Left")

    def test_clean_arc_catalytic_cycle_svg_and_gate2_arc_checks(self) -> None:
        recipe = {
            "style_pack": "thesis_clean",
            "items": [
                {"smiles": "O[C@H]1[C@H](O)[C@@H](CO)O[C@@H](c2ccccc2)[C@@H]1O"},
                {"smiles": "O[C@H]1[C@H](O)[C@@H](CO)O[C](c2ccccc2)[C@@H]1O"},
            ],
            "scene": {
                "kind": "catalytic_cycle",
                "cycle_style": "clean_arc",
                "cycle_nodes": [
                    {"text": "**PC**", "subtitle": "Ru(bpy)3^{2+}", "box": True},
                    0,
                    1,
                ],
                "angles_deg": [-90.0, 30.0, 150.0],
                "titles": ["**Int-A**", "**Int-B**"],
                "steps": [
                    {"label": "hν / SET", "in_label": "Substrate"},
                    {"label": "HAT / C-C"},
                    {"label": "Oxidation", "out_label": "Product"},
                ],
                "center_label": "*Oxidative*\n*quenching*",
            },
        }
        with tempfile.TemporaryDirectory() as tmp:
            cdxml_p = Path(tmp) / "cycle.cdxml"
            res = render_recipe(recipe, out_cdxml=cdxml_p, emit_svg=True, emit_png=True)
            self.assertTrue(res["ok"], res)
            self.assertTrue(verify_file(cdxml_p)["ok"])

            cdxml_txt = cdxml_p.read_text(encoding="utf-8")
            self.assertNotIn('FillType="Solid"', cdxml_txt)

            svg_txt = Path(res["svg"]).read_text(encoding="utf-8")
            svg_root = ET.fromstring(svg_txt)
            arc_paths = [
                el for el in svg_root.iter() if el.tag.endswith("path") and " A " in el.attrib.get("d", "")
            ]
            self.assertGreaterEqual(len(arc_paths), 3)

            vdoc = cdxml_to_vector_doc(cdxml_p)
            varcs = [it for it in vdoc.items if isinstance(it, VArc) and it.radius is not None]
            self.assertGreaterEqual(len(varcs), 3)
            arc_geom = compute_circular_arc_draw(varcs[0])
            self.assertIsNotNone(arc_geom)
            self.assertNotEqual(
                (round(arc_geom["x_trim"], 2), round(arc_geom["y_trim"], 2)),
                (round(arc_geom["head_pt"][0], 2), round(arc_geom["head_pt"][1], 2)),
            )

            # Negative Gate 2 check 1: arc_radius_inconsistent
            bad_rad_p = Path(tmp) / "bad_arc_radius.cdxml"
            root_rad = ET.fromstring(cdxml_txt)
            first_arc = next(a for a in root_rad.find("page").findall("arrow") if "AngularSize" in a.attrib)
            hx, hy = [float(v) for v in first_arc.attrib["Head3D"].split()[:2]]
            first_arc.attrib["Head3D"] = f"{hx + 35.0:.2f} {hy + 35.0:.2f} 0"
            bad_rad_p.write_text(ET.tostring(root_rad, encoding="unicode"), encoding="utf-8")
            g2_rad = run_geometry_gate(bad_rad_p)
            self.assertFalse(g2_rad["ok"])
            self.assertIn("arc_radius_inconsistent", {e["code"] for e in g2_rad["errors"]})

            # Negative Gate 2 check 2: arc_label_overlap
            bad_lbl_p = Path(tmp) / "bad_arc_label.cdxml"
            root_lbl = ET.fromstring(cdxml_txt)
            page_lbl = root_lbl.find("page")
            arc_el = next(a for a in page_lbl.findall("arrow") if "AngularSize" in a.attrib and "MajorAxisEnd3D" in a.attrib)
            cx_a, cy_a = [float(v) for v in arc_el.attrib["Center3D"].split()[:2]]
            tx_a, ty_a = [float(v) for v in arc_el.attrib["Tail3D"].split()[:2]]
            hx_a, hy_a = [float(v) for v in arc_el.attrib["Head3D"].split()[:2]]
            import math
            t0 = math.atan2(ty_a - cy_a, tx_a - cx_a)
            t1 = math.atan2(hy_a - cy_a, hx_a - cx_a)
            r_a = math.hypot(tx_a - cx_a, ty_a - cy_a)
            ang_v = float(arc_el.attrib["AngularSize"])
            if ang_v < 0:
                dt = (t1 - t0) % (2.0 * math.pi)
                t_mid = t0 + 0.5 * dt
            else:
                dt = (t0 - t1) % (2.0 * math.pi)
                t_mid = t0 - 0.5 * dt
            mx_arc = cx_a + r_a * math.cos(t_mid)
            my_arc = cy_a + r_a * math.sin(t_mid)
            frag = ET.SubElement(page_lbl, "fragment", {"id": "9990"})
            nd_el = ET.SubElement(frag, "n", {"id": "9991", "p": f"{mx_arc:.2f} {my_arc:.2f}", "Element": "8", "NumHydrogens": "1"})
            t_el = ET.SubElement(nd_el, "t", {"p": f"{mx_arc:.2f} {my_arc:.2f}", "Justification": "Center"})
            s_el = ET.SubElement(t_el, "s", {"font": "3", "size": "14.0", "color": "3"})
            s_el.text = "OH"
            bad_lbl_p.write_text(ET.tostring(root_lbl, encoding="unicode"), encoding="utf-8")
            g2_lbl = run_geometry_gate(bad_lbl_p)
            self.assertFalse(g2_lbl["ok"])
            self.assertIn("arc_label_overlap", {e["code"] for e in g2_lbl["errors"]})

    def test_dsh_exoskeleton_bridge_present_and_exports_expected_symbols(self) -> None:
        bridge = ROOT / "dsh-bundle" / "chemsmith-exoskeleton.mjs"
        self.assertTrue(bridge.is_file())
        txt = bridge.read_text(encoding="utf-8")
        self.assertIn("worker.chem", txt)
        self.assertIn("wb_chem_verify", txt)
        self.assertIn("wb_chem_notebook_archive", txt)
        self.assertIn("mcp__chemsmith__chem_stoich", txt)
        self.assertIn("roleToolGrants", txt)

    def test_v031_legend_cf3_superatom_and_flush_tip_wavy_bar(self) -> None:
        recipe = {
            "style_pack": "thesis_clean",
            "items": [
                {"smiles": "COc1ccc(O[C@@H]2O[C@H](CO)[C@@H](O)[C@H](O)[C@H]2O)cc1"},
            ],
            "scene": {
                "kind": "scope_grid",
                "per_row": 2,
                "titles": ["**1a**, 90%"],
                "legend": {
                    "label": "Man =",
                    "smiles": "CC1(C)OC[C@@H](O1)[C@H]2O[C@](O[*])(CC(F)(F)F)[C@@H]3OC(C)(C)O[C@H]23",
                },
            },
        }
        with tempfile.TemporaryDirectory() as tmp:
            cdxml_p = Path(tmp) / "legend_cf3.cdxml"
            res = render_recipe(recipe, out_cdxml=cdxml_p, emit_svg=True, emit_png=False)
            self.assertTrue(res["ok"], res)
            self.assertTrue(res["gate2"]["ok"], res["gate2"])

            root = ET.fromstring(cdxml_p.read_text(encoding="utf-8"))
            page = root.find("page")
            self.assertIsNotNone(page)

            # CF3 superatom text preserved (not turned into wavy bar or generic wildcard)
            all_texts = [
                "".join(s.text or "" for s in t.findall("s"))
                for t in page.iter("t")
            ]
            self.assertTrue(
                any("CF" in txt and "3" in txt for txt in all_texts),
                f"Expected CH2CF3/CF3 superatom text in CDXML, got: {all_texts}",
            )

            # Exactly 1 wavy scission bar placed flush at the tip (t=1.0) of a 0.75 * BL plain bond
            wavy_lines = [
                g for g in page.findall("graphic")
                if g.attrib.get("GraphicType") == "Line" and g.attrib.get("LineType") == "Wavy"
            ]
            self.assertEqual(len(wavy_lines), 1)
            wx1, wy1, wx2, wy2 = [float(v) for v in wavy_lines[0].attrib["BoundingBox"].split()]
            w_mid = (0.5 * (wx1 + wx2), 0.5 * (wy1 + wy2))

            bond_len = float(root.attrib["BondLength"])
            tip_bond_len = None
            for frag in page.iter("fragment"):
                nodes_by_id = {
                    n.attrib["id"]: n for n in frag.findall("n")
                }
                for b in frag.findall("b"):
                    n_b = nodes_by_id.get(b.attrib.get("B", ""))
                    n_e = nodes_by_id.get(b.attrib.get("E", ""))
                    if n_b is None or n_e is None:
                        continue
                    pb = tuple(float(v) for v in n_b.attrib["p"].split()[:2])
                    pe = tuple(float(v) for v in n_e.attrib["p"].split()[:2])
                    if (
                        abs(pe[0] - w_mid[0]) < 1.0 and abs(pe[1] - w_mid[1]) < 1.0
                    ) or (
                        abs(pb[0] - w_mid[0]) < 1.0 and abs(pb[1] - w_mid[1]) < 1.0
                    ):
                        self.assertEqual(b.attrib.get("Display", ""), "")
                        tip_bond_len = ((pe[0] - pb[0]) ** 2 + (pe[1] - pb[1]) ** 2) ** 0.5
            self.assertIsNotNone(tip_bond_len, "Expected wavy bar midpoint flush at terminal stub tip (t=1.0)")
            self.assertAlmostEqual(tip_bond_len, 0.75 * bond_len, delta=0.8)

    def test_v031_manp_c2_axial_up_clearance_and_crossing_bonds(self) -> None:
        manp_smiles = "Cc1ccc(S[C@H]2O[C@H](COCc3ccccc3)[C@@H](OCc4ccccc4)[C@H](OCc5ccccc5)[C@@H]2OCc6ccccc6)cc1"
        ir = ir_from_smiles(manp_smiles, prefix="manp")
        with tempfile.TemporaryDirectory() as tmp:
            cdxml_p = Path(tmp) / "manp.cdxml"
            res = draw_from_ir(
                ir,
                cdxml_p,
                intent={"style_pack": "thesis_clean"},
                emit_svg=True,
                emit_png=False,
            )
            self.assertTrue(res["ok"], res)
            self.assertTrue(all(g["ok"] for g in res["gate1"]), res["gate1"])
            self.assertTrue(res["gate2"]["ok"], res["gate2"])
            self.assertEqual(res["gate2"].get("warnings", []), [], res["gate2"])

            root = ET.fromstring(cdxml_p.read_text(encoding="utf-8"))
            page = root.find("page")
            bonds = list(page.iter("b"))
            crossing_bds = [b for b in bonds if b.attrib.get("CrossingBonds")]
            self.assertGreaterEqual(len(crossing_bds), 2)

            bond_len = float(root.attrib["BondLength"])
            nodes_by_id = {n.attrib["id"]: n for n in page.iter("n")}
            max_cross_len_bl = 0.0
            for b in crossing_bds:
                nb = nodes_by_id[b.attrib["B"]]
                ne = nodes_by_id[b.attrib["E"]]
                pb = [float(v) for v in nb.attrib["p"].split()[:2]]
                pe = [float(v) for v in ne.attrib["p"].split()[:2]]
                bl_val = (((pe[0] - pb[0]) ** 2 + (pe[1] - pb[1]) ** 2) ** 0.5) / bond_len
                max_cross_len_bl = max(max_cross_len_bl, bl_val)
            self.assertGreaterEqual(max_cross_len_bl, 1.25)

    def test_v031_wide_condition_opt_table_aligns_with_reaction(self) -> None:
        recipe = {
            "style_pack": "thesis_clean",
            "items": [
                {"smiles": "CC1(C)OC[C@@H](O1)[C@H]2OC(=C)[C@@H]3OC(C)(C)O[C@H]23"},
                {"smiles": "CC1(C)OC[C@@H](O1)[C@H]2O[C@](O)(CC(F)(F)F)[C@@H]3OC(C)(C)O[C@H]23"},
            ],
            "scene": {
                "kind": "condition_optimization",
                "gap_bl": 0.9,
                "connectors": [
                    {
                        "kind": "arrow",
                        "reagent": "CuI (20 mol%), CF_{3}SO_{2}Na (4.0 equiv.), *t*-BuOOH (5.0 equiv.)",
                        "condition": "Acetone / H_{2}O, 0 °C to r.t., 30 min",
                    },
                ],
                "table_style": "three_line",
                "columns": ["Entry", "Conditions", "Yield^{[a]}"],
                "rows": [
                    ["1", "CuI, Acetone/H_{2}O, r.t.", "42%"],
                    ["2", "CuI, Acetone/H_{2}O, 0 °C to r.t.", "91%"],
                ],
                "highlight_yield_rows": [2],
                "footnote": "[a] Determined by ^{19}F NMR.",
            },
        }
        with tempfile.TemporaryDirectory() as tmp:
            cdxml_p = Path(tmp) / "wide_opt.cdxml"
            res = render_recipe(recipe, out_cdxml=cdxml_p, emit_svg=True, emit_png=False)
            self.assertTrue(res["ok"], res)
            self.assertTrue(res["gate2"]["ok"], res["gate2"])

            root = ET.fromstring(cdxml_p.read_text(encoding="utf-8"))
            page = root.find("page")
            lines = [g for g in page.findall("graphic") if g.attrib.get("GraphicType") == "Line"]
            self.assertEqual(len(lines), 3)
            top_rule_y = float(lines[0].attrib["BoundingBox"].split()[1])
            rxn_xs = []
            for n in page.iter("n"):
                x, y = [float(v) for v in n.attrib["p"].split()[:2]]
                if y < top_rule_y:
                    rxn_xs.append(x)
            for t in page.findall("t"):
                if "p" in t.attrib:
                    x, y = [float(v) for v in t.attrib["p"].split()[:2]]
                    if y < top_rule_y:
                        rxn_xs.append(x)
            reaction_w = max(rxn_xs) - min(rxn_xs)
            bb0 = [float(v) for v in lines[0].attrib["BoundingBox"].split()]
            table_w = abs(bb0[2] - bb0[0])
            self.assertGreater(reaction_w, 520.0)
            self.assertGreaterEqual(table_w, 0.94 * reaction_w)

    def test_v031_scope_grid_auto_col_span2_and_inline_legend_width(self) -> None:
        from chemsmith.packs import load_packs
        from chemsmith.layout import assemble_molecule

        steroid_smiles = "C[C@H](CCCC(C)C)[C@H]1CC[C@@H]2[C@@]1(CC[C@H]3[C@H]2CC=C4[C@@]3(CC[C@@H](C4)O[C@H]5O[C@H](CO)[C@@H](O)[C@H](O)[C@H]5O)C)C"
        items = [
            {"smiles": "Cc1ccc(S[C@H]2O[C@H](COCc3ccccc3)[C@@H](OCc4ccccc4)[C@H](OCc5ccccc5)[C@@H]2OCc6ccccc6)cc1"},
            {"smiles": "COc1ccc(O[C@@H]2O[C@H](CO)[C@@H](O)[C@H](O)[C@H]2O)cc1"},
            {"smiles": "FC(F)(F)c1ccc(-c2ccc(O[C@@H]3O[C@H](CO)[C@@H](O)[C@H](O)[C@H]3O)cc2)cc1"},
            {"smiles": steroid_smiles},
        ]
        bundle = load_packs(include_user_packs=False)
        style = bundle.styles["thesis_clean"]
        intent = DisplayIntent(style_pack="thesis_clean")
        max_mol_w = max(
            (lambda b: b[2] - b[0])(
                assemble_molecule(ir_from_smiles(it["smiles"]), intent=intent, style_override=style, bundle=bundle).bbox(
                    pad=0.35 * 24.0
                )
            )
            for it in items
        )
        recipe = {
            "style_pack": "thesis_clean",
            "items": items,
            "scene": {
                "kind": "scope_grid",
                "per_row": 3,
                "titles": ["**3a**", "**3b**", "**3c**", "**3d**"],
                "legend": {
                    "label": "Man =",
                    "smiles": "CC1(C)OC[C@@H](O1)[C@H]2O[C@](O[*])(CC(F)(F)F)[C@@H]3OC(C)(C)O[C@H]23",
                },
            },
        }
        with tempfile.TemporaryDirectory() as tmp:
            cdxml_p = Path(tmp) / "span2_inline.cdxml"
            res = render_recipe(recipe, out_cdxml=cdxml_p, emit_svg=True, emit_png=False)
            self.assertTrue(res["ok"], res)
            self.assertTrue(res["gate2"]["ok"], res["gate2"])

            root = ET.fromstring(cdxml_p.read_text(encoding="utf-8"))
            page = root.find("page")
            total_w = float(page.attrib["Width"])
            self.assertLess(total_w, 0.85 * (3.0 * max_mol_w))

            # Legend box is inline beside the 2-span steroid (top y of RoundEdge rect overlaps steroid vertical span)
            rects = [
                g for g in page.findall("graphic")
                if g.attrib.get("GraphicType") == "Rectangle" and g.attrib.get("RectangleType") == "RoundEdge"
            ]
            self.assertEqual(len(rects), 1)
            rx0, ry0, rx1, ry1 = [float(v) for v in rects[0].attrib["BoundingBox"].split()]
            self.assertGreater(rx0, 0.45 * total_w)

    def test_v031_stoich_engine_mcp_catalog_and_lab_notebook_playbook(self) -> None:
        from chemsmith.mcp_server import dispatch_tool
        from chemsmith.stoich import compute_stoichiometry

        st_res = compute_stoichiometry(
            [
                {"name": "PhBr", "smiles": "Brc1ccccc1", "role": "limiting", "mmol": 2.0, "density_g_ml": 1.495},
                {"name": "Styrene", "smiles": "C=Cc1ccccc1", "role": "reactant", "equiv": 1.5, "purity": 0.99},
                {"name": "Pd(OAc)2", "mw": 224.51, "formula": "C4H6O4Pd", "role": "catalyst", "mol_pct": 5.0},
                {"name": "DMF", "smiles": "CN(C)C=O", "role": "solvent", "molarity_m": 0.5, "density_g_ml": 0.944},
                {"name": "Stilbene", "smiles": "c1ccc(/C=C/c2ccccc2)cc1", "role": "product", "actual_mass_mg": 306.4},
            ]
        )
        self.assertTrue(st_res["ok"], st_res)
        self.assertAlmostEqual(st_res["limiting_mmol"], 2.0, places=3)
        by_name = {r["name"]: r for r in st_res["entries"]}
        self.assertEqual(by_name["PhBr"]["formula"], "C6H5Br")
        self.assertAlmostEqual(by_name["PhBr"]["mw"], 157.01, places=1)
        self.assertAlmostEqual(by_name["PhBr"]["mass_mg"], 314.02, places=1)
        self.assertAlmostEqual(by_name["Styrene"]["mmol"], 3.0, places=3)
        self.assertAlmostEqual(by_name["Pd(OAc)2"]["mmol"], 0.1, places=3)
        self.assertAlmostEqual(by_name["DMF"]["volume_ml"], 4.0, places=2)
        self.assertAlmostEqual(by_name["Stilbene"]["theoretical_mmol"], 2.0, places=3)
        self.assertAlmostEqual(by_name["Stilbene"]["yield_pct"], 85.0, places=1)
        self.assertIn("| Name | Role | Formula |", st_res["markdown_table"])

        # Error handling checks
        self.assertFalse(compute_stoichiometry([])["ok"])
        self.assertFalse(compute_stoichiometry([{"smiles": "INVALID((", "role": "limiting"}])["ok"])
        self.assertFalse(compute_stoichiometry([{"smiles": "c1ccccc1", "role": "bad_role"}])["ok"])

        # MCP dispatch_tool("chem_stoich", ...) + typo validation
        mcp_ok = dispatch_tool(
            "chem_stoich",
            {
                "entries": [
                    {"name": "A", "smiles": "c1ccccc1", "role": "limiting", "mmol": 1.0},
                    {"name": "B", "smiles": "Cc1ccccc1", "role": "product", "actual_mass_mg": 46.07},
                ]
            },
        )
        self.assertTrue(mcp_ok["ok"], mcp_ok)
        self.assertAlmostEqual(mcp_ok["entries"][1]["yield_pct"], 50.0, places=1)

        mcp_typo = dispatch_tool("chem_stoich", {"entries": [], "bad_param": 1})
        self.assertFalse(mcp_typo["ok"])

        # Playbook genre="lab_notebook"
        pb = dispatch_tool("chem_catalog", {"section": "playbooks", "genre": "lab_notebook"})
        self.assertTrue(pb["ok"], pb)
        self.assertIn("lab_notebook", pb.get("playbooks", {}))
        nb_pb = pb["playbooks"]["lab_notebook"]
        self.assertIn("channel_a_mobile_dsh", nb_pb.get("channels", {}))
        self.assertIn("channel_b_standalone_desktop", nb_pb.get("channels", {}))


if __name__ == "__main__":
    unittest.main(verbosity=2)
