"""Wave 2 unit tests: composite grids, text cards, divergent branching, continuum, catalytic cycles I/O, and 3-line scope."""

from __future__ import annotations

import sys
import unittest
import xml.etree.ElementTree as ET
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT / "src"))

from chemsmith.pipeline import compile_sugar_spec, draw_from_ir, ir_from_smiles

OUT_DIR = Path(__file__).resolve().parent / "_out"


class TestWave2SceneLayouts(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        OUT_DIR.mkdir(parents=True, exist_ok=True)

    def _assert_clean_scene(self, res: dict, name: str) -> ET.Element:
        self.assertTrue(res["ok"], f"{name} failed: g1={res.get('gate1')}, g2={res.get('gate2')}")
        self.assertEqual(res["gate2"]["errors"], [], f"{name} Gate 2 errors: {res['gate2']['errors']}")
        cdxml_txt = Path(res["cdxml"]).read_text(encoding="utf-8")
        for ch in cdxml_txt:
            self.assertFalse(0x0370 <= ord(ch) <= 0x03FF, f"{name} leaked raw Unicode Greek {ch!r}")
        self.assertTrue(Path(res["png"]).is_file(), f"{name} PNG missing")
        return ET.fromstring(cdxml_txt)

    def test_composite_grid_text_card_and_block_arrows(self) -> None:
        m_a = ir_from_smiles("CO[C@H]1O[C@H](CO)[C@@H](O)[C@H](O)[C@H]1O", prefix="ga")
        m_b = ir_from_smiles("CO[C@H]1O[C@H](CO)[C@@H](O)[C@H](O)[C@@H]1O", prefix="gb")
        m_c = ir_from_smiles("CC(=O)O[C@H]1O[C@H](CO)[C@@H](O)[C@H](O)[C@H]1O", prefix="gc")
        intent = {
            "scene": {
                "kind": "composite",
                "layout": "grid",
                "cols": 2,
                "equal_size": True,
                "top_banner": {"text": "Modular Strategy Grid & Workflow", "style": "bar", "color": "section_navy"},
                "blocks": [
                    {
                        "mol_indices": [0],
                        "scene": {"kind": "single", "titles": ["(a) Methyl glucoside"]},
                        "card": {"style": "shadow", "capsule_title": "(a) Established (\u03b1/\u03b2)", "color": "frame_slate"},
                    },
                    {
                        "mol_indices": [1],
                        "scene": {"kind": "single", "titles": ["(b) Mannoside"]},
                        "card": {"style": "shadow", "capsule_title": "(b) Hindered C2", "color": "frame_slate"},
                    },
                    {
                        "mol_indices": [2],
                        "scene": {"kind": "single", "titles": ["(c) Ester donor"]},
                        "card": {"style": "shadow", "capsule_title": "(c) Acyl transfer", "color": "frame_slate"},
                    },
                    {
                        "mol_indices": [],
                        "scene": {
                            "kind": "text_card",
                            "title": "(d) Condition Matrix Summary",
                            "bg_color": "soft_gray_bg",
                            "border_style": "solid",
                            "border_color": "frame_slate",
                            "sections": [
                                {"heading": "Standard Protocol", "heading_color": "section_navy", "bullets": ["• Degassed aq. acetone (2:1)", "• Quench: sat. NaHCO3, 0 °C"]},
                                {"heading": "Failed Reagents", "heading_color": "optimal_red", "bullets": ["× DCC/DMAP (0% conv.)"]},
                            ],
                        },
                    },
                ],
                "block_arrows": [
                    {"from_block": 0, "to_block": 1, "style": "solid", "color": "accent_blue", "label": "shift"},
                ],
            }
        }
        res = draw_from_ir([m_a, m_b, m_c], OUT_DIR / "m5_composite_grid.cdxml", intent=intent, emit_cdx=False, emit_png=True)
        root = self._assert_clean_scene(res, "composite_grid")
        # Verify equal global width and height across all 4 cards (3 shadow cards + 1 text_card)
        page = root.find("page")
        shadows = [g for g in page.findall("graphic") if g.attrib.get("GraphicType") == "Rectangle" and g.attrib.get("RectangleType") == "Shadow"]
        self.assertEqual(len(shadows), 3)
        bbs = [tuple(map(float, g.attrib["BoundingBox"].split())) for g in shadows]
        w0, h0 = bbs[0][2] - bbs[0][0], bbs[0][3] - bbs[0][1]
        for bb in bbs[1:]:
            self.assertAlmostEqual(bb[2] - bb[0], w0, delta=0.5)
            self.assertAlmostEqual(bb[3] - bb[1], h0, delta=0.5)
        self.assertAlmostEqual(bbs[0][1], bbs[1][1], delta=0.5)
        self.assertAlmostEqual(bbs[0][3], bbs[1][3], delta=0.5)
        self.assertAlmostEqual(bbs[0][0], bbs[2][0], delta=0.5)
        self.assertAlmostEqual(bbs[0][2], bbs[2][2], delta=0.5)
        plain_borders = [
            g for g in page.findall("graphic")
            if g.attrib.get("GraphicType") == "Rectangle"
            and g.attrib.get("RectangleType", "Plain") in ("Plain", "")
        ]
        self.assertEqual(len(plain_borders), 1)
        tb = tuple(map(float, plain_borders[0].attrib["BoundingBox"].split()))
        self.assertAlmostEqual(tb[2] - tb[0], w0, delta=0.5)
        self.assertAlmostEqual(tb[3] - tb[1], h0, delta=0.5)
        self.assertAlmostEqual(tb[0], bbs[1][0], delta=0.5)
        self.assertAlmostEqual(tb[2], bbs[1][2], delta=0.5)
        self.assertAlmostEqual(tb[1], bbs[2][1], delta=0.5)
        self.assertAlmostEqual(tb[3], bbs[2][3], delta=0.5)

        # Standalone text_card (0 molecules) also works cleanly
        res_tc = draw_from_ir(
            [],
            OUT_DIR / "m5_text_card_only.cdxml",
            intent={
                "scene": {
                    "kind": "text_card",
                    "title": "Pre-degassing & Workup Protocol",
                    "bg_color": "soft_blue_bg",
                    "lines": ["1) Sonicate 5 min under Ar", "2) Add NaHCO3 at 0 °C"],
                }
            },
            emit_cdx=False,
            emit_png=True,
        )
        self._assert_clean_scene(res_tc, "text_card_only")

    def test_reaction_text_slots_and_top_continuum(self) -> None:
        m_donor = ir_from_smiles("CC(=O)O[C@H]1O[C@H](CO)[C@@H](O)[C@H](O)[C@H]1O", prefix="d")
        m_prod = ir_from_smiles("CO[C@@H]1O[C@H](CO)[C@@H](O)[C@H](O)[C@H]1O", prefix="p")
        intent = {
            "scene": {
                "kind": "reaction",
                "items": [
                    {"mol": 0},
                    {"text": "**ROH**\n(1.5 equiv)", "color": "accent_blue"},
                    {"mol": 1},
                ],
                "connectors": [
                    {"kind": "plus"},
                    {"kind": "arrow", "reagent": "Promoter (cat.)", "condition": "Δ, solvent"},
                ],
                "top_continuum": {
                    "left_label": "Associative S_{N}2",
                    "center_label": "Mechanistic Continuum",
                    "right_label": "Dissociative S_{N}1",
                    "note": "Hindered ROH shifts toward planar oxocarbenium",
                    "color": "section_navy",
                },
                "titles": ["Glycosyl Donor", "Acceptor", "Glycoside"],
            }
        }
        res = draw_from_ir([m_donor, m_prod], OUT_DIR / "m5_reaction_continuum.cdxml", intent=intent, emit_cdx=False, emit_png=True)
        root = self._assert_clean_scene(res, "reaction_continuum")
        # Confirm double-ended continuum arrow exists with both ArrowheadHead="Full" and ArrowheadTail="Full"
        arrs = root.findall(".//page/arrow")
        self.assertTrue(any(a.attrib.get("ArrowheadHead") == "Full" and a.attrib.get("ArrowheadTail") == "Full" for a in arrs))

    def test_divergent_fork_and_bracket(self) -> None:
        m_stem = ir_from_smiles("C=C1O[C@H](CO)[C@@H](O)[C@H](O)[C@H]1O", prefix="exo")
        m_hat = ir_from_smiles("CC[C@@H]1O[C@H](CO)[C@@H](O)[C@H](O)[C@H]1O", prefix="hat")
        m_orpc = ir_from_smiles("O[C@@]1(CC(F)(F)F)O[C@H](CO)[C@@H](O)[C@H](O)[C@H]1O", prefix="orpc")

        # 1 -> 2 Y-fork (with nested arrow spec + flat arrow spec)
        res_fork = draw_from_ir(
            [m_stem, m_hat, m_orpc],
            OUT_DIR / "m5_divergent_fork.cdxml",
            intent={
                "orientations": {"pyr_1": {"anomeric_bond_style": "plain"}},
                "scene": {
                    "kind": "divergent",
                    "branch_style": "fork",
                    "stem": {"mol_indices": [0], "scene": {"kind": "single", "titles": ["Exo-Glycal"]}},
                    "branches": [
                        {
                            "mol_indices": [1],
                            "arrow": {"reagent": "HAT donor", "condition": "Reductive", "color": "accent_teal"},
                            "scene": {"kind": "single", "titles": ["Path A: \u03b2-C-Glycoside"]},
                            "card": {"style": "plain", "color": "accent_teal", "bg_color": "soft_blue_bg"},
                        },
                        {
                            "mol_indices": [2],
                            "reagent": "1) SET ox. (-e^{-})\n2) H2O trapping",
                            "condition": "Oxidative (ORPC)",
                            "color": "section_navy",
                            "scene": {"kind": "single", "titles": ["Path B: 4° Hemiketal"]},
                            "card": {"style": "shadow", "color": "section_navy"},
                        },
                    ],
                },
            },
            emit_cdx=False,
            emit_png=True,
        )
        self._assert_clean_scene(res_fork, "divergent_fork")

        # 1 -> 3 bracket with pure text_card branch + no_go branch
        res_br = draw_from_ir(
            [m_stem, m_hat],
            OUT_DIR / "m5_divergent_bracket.cdxml",
            intent={
                "scene": {
                    "kind": "divergent",
                    "branch_style": "bracket",
                    "stem_mols": [0],
                    "branches": [
                        {"mol_indices": [1], "reagent": "Radical A", "color": "accent_teal"},
                        {"mol_indices": [], "reagent": "Radical B (no_go)", "style": "no_go", "color": "optimal_red", "scene": {"kind": "text_card", "lines": ["Trace only (<5%)"], "bg_color": "soft_red_bg", "border_color": "optimal_red"}},
                        {"mol_indices": [], "reagent": "Radical C", "color": "accent_blue", "scene": {"kind": "text_card", "lines": ["Polarity match"]}},
                    ],
                }
            },
            emit_cdx=False,
            emit_png=True,
        )
        self._assert_clean_scene(res_br, "divergent_bracket")

    def test_catalytic_cycle_text_node_and_tangential_io(self) -> None:
        m_int1 = ir_from_smiles("CC1(C)O[C@@H]2[C@H](O1)C([C])(CC(F)(F)F)O[C@@H]2[C@H]1COC(C)(C)O1", prefix="i1")
        m_int2 = ir_from_smiles("CC1(C)O[C@@H]2[C@H](O1)C(CC(F)(F)F)=[O+][C@@H]2[C@H]1COC(C)(C)O1", prefix="i2")
        m_in = ir_from_smiles("C=C1O[C@@H]2[C@H](O1)[C@H]1OC(C)(C)O[C@@H]1[C@@H]2O", prefix="sm")
        m_out = ir_from_smiles("CC1(C)O[C@@H]2[C@H](O1)C(O)(CC(F)(F)F)O[C@@H]2[C@H]1COC(C)(C)O1", prefix="pr")

        # Keep clean 2-step + 1-catalyst node cycle with tangential SM in & Product out!
        res = draw_from_ir(
            [m_int1, m_int2, m_in, m_out],
            OUT_DIR / "m5_catalytic_cycle_io.cdxml",
            intent={
                "scene": {
                    "kind": "catalytic_cycle",
                    "cycle_nodes": [
                        {"text": "**Cu(I)**", "color": "section_navy", "box": True, "bg_color": "card_bg_soft", "subtitle": "Catalyst"},
                        0,
                        1,
                    ],
                    "angles_deg": [-90.0, 25.0, 155.0],
                    "titles": ["Int-I (\u03b1/\u03b2 radical)", "Int-II (Oxocarbenium)", "Substrate 2", "Hemiketal 3"],
                    "steps": [
                        {"label": "t-BuOOH\n+ CF3SO2Na", "in_mol": 2, "in_label": "\u2022CF3 addition", "color": "accent_blue"},
                        {"label": "SET (-e^{-})\nCu(II) -> Cu(I)", "color": "accent_purple"},
                        {"label": "H2O trap", "out_mol": 3, "out_label": "- H^{+} / release", "color": "accent_teal"},
                    ],
                    "center_label": "Cu(I)/Cu(II) ORPC Cycle",
                }
            },
            emit_cdx=False,
            emit_png=True,
        )
        root = self._assert_clean_scene(res, "catalytic_cycle_io")
        # Confirm both cycle curved arrows AND tangential I/O curved arrows are present (>=5 curved arrows)
        curved_arrs = [a for a in root.findall(".//page/arrow") if "AngularSize" in a.attrib]
        self.assertGreaterEqual(len(curved_arrs), 5)

    def test_three_line_scope_with_slide_header_and_shared_balls(self) -> None:
        s1 = "CC1(C)O[C@@H]2[C@H](O1)[C@](CC(F)(F)F)(OC[C@H]3O[C@@H]4OC(C)(C)O[C@H]4[C@@H]4OC(C)(C)O[C@@H]34)O[C@@H]2[C@H]1COC(C)(C)O1"
        s2 = "CC1(C)O[C@@H]2[C@H](O1)[C@](CC(F)(F)F)(OC34CC5CC(CC(C5)C3)C4)O[C@@H]2[C@H]1COC(C)(C)O1"
        s3 = "CC1(C)O[C@@H]2[C@H](O1)[C@](CC(F)(F)F)(O[C@H]3O[C@H](CO)[C@@H](O)[C@H](O)[C@H]3O)O[C@@H]2[C@H]1COC(C)(C)O1"
        irs = [ir_from_smiles(s1, "s1"), ir_from_smiles(s2, "s2"), ir_from_smiles(s3, "s3")]
        intent = {
            "scene": {
                "kind": "three_line_scope",
                "slide_header": {
                    "title": "Substrate Scope Exploration",
                    "subtitle": "Au(I)-Catalyzed Quaternary Mannosylation (\u03b1-Selective)",
                    "section": "Scope of OH Acceptors",
                },
                "groups": [
                    {"title": "C6-OH", "title_color": "slide_navy", "items": [0, 2], "per_row": 2},
                    {"title": "3° ROH", "title_color": "slide_navy", "items": [1], "per_row": 2},
                ],
                "titles": ["5a", "5f", "5b"],
                "subtitles": ["85% (\u03b1 only)", "91% (\u03b1 only)", "79% (\u03b1 only)"],
                "footnote": "Standard conditions: Donor (1.5 equiv), ROH (1.0 equiv), 5\u00c5 MS, toluene, rt.",
                "per_molecule_intents": [
                    {"balls": [{"atoms": ["fur_1.*"], "label": "Man", "color": "ball_pink", "legend_box": True, "legend_symbol": "\u2261", "cut_style": "wavy", "legend_side": "right"}]},
                    {"balls": [{"atoms": ["fur_1.*"], "label": "Man", "color": "ball_pink", "legend_box": False}]},
                    {"balls": [{"atoms": ["fur_1.*"], "label": "Man", "color": "ball_pink", "legend_box": False}]},
                ],
            }
        }
        res = draw_from_ir(irs, OUT_DIR / "m5_three_line_scope.cdxml", intent=intent, emit_cdx=False, emit_png=True)
        root = self._assert_clean_scene(res, "three_line_scope")
        # Only 1 rounded legend box emitted across all 3 products
        round_boxes = [
            g for g in root.find("page").findall("graphic")
            if g.attrib.get("GraphicType") == "Rectangle" and g.attrib.get("RectangleType") == "RoundEdge"
        ]
        self.assertEqual(len(round_boxes), 1)


if __name__ == "__main__":
    unittest.main()
