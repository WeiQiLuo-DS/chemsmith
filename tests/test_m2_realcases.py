"""M2 Real-Case Acceptance Suite: 5 historic hard molecules + headless previews."""

from __future__ import annotations

import os
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT / "src"))

from chemsmith.core.ir import DisplayIntent, ir_from_smiles
from chemsmith.core.sugar_truth import compile_sugar_spec
from chemsmith.pipeline import draw_from_ir


def _output_dir() -> Path:
    env_dir = os.environ.get("CHEMSMITH_TEST_OUT", "").strip()
    if env_dir:
        d = Path(env_dir)
    else:
        d = ROOT / "tests" / "_out"
    d.mkdir(parents=True, exist_ok=True)
    return d


class TestM2RealCases(unittest.TestCase):
    def setUp(self) -> None:
        self.out_dir = _output_dir()

    def _assert_delivered(self, res: dict, name: str) -> None:
        self.assertTrue(res["ok"], f"{name} failed: gate1={res.get('gate1')}, gate2={res.get('gate2')}")
        self.assertTrue(Path(res["cdxml"]).is_file(), f"{name} missing cdxml")
        self.assertTrue(Path(res["svg"]).is_file(), f"{name} missing svg")
        self.assertTrue(Path(res["png"]).is_file(), f"{name} missing png")

    def test_case1_alpha_d_manp_obz4_stol(self):
        ir = compile_sugar_spec({
            "sugar": "alpha-D-Manp",
            "subs": {"C1": "STol", "C2": "OBz", "C3": "OBz", "C4": "OBz", "C6": "OBz"},
        })
        res = draw_from_ir(ir, self.out_dir / "case1_man_obz4_stol.cdxml")
        self._assert_delivered(res, "case1")

    def test_case2_alpha_l_rha_1c4(self):
        ir = compile_sugar_spec({
            "sugar": "alpha-L-Rhap",
            "subs": {"C1": "OMe", "C2": "OAc", "C3": "OAc", "C4": "OAc"},
        })
        res = draw_from_ir(ir, self.out_dir / "case2_alpha_l_rha.cdxml")
        self._assert_delivered(res, "case2")

    def test_case3_c1_quaternary_reaction_scene(self):
        """Reproduces Nov 29 C1-quaternary glycosyl donor reaction comparison cleanly."""
        donor = compile_sugar_spec({
            "sugar": "alpha-D-Manp",
            "subs": {"C2": "OBn", "C3": "OBn", "C4": "OBn", "C6": "OBn"},
            "anomeric_quat": {"alpha": "STol", "beta": "CH2CF3"},
        })
        product = compile_sugar_spec({
            "sugar": "beta-D-Manp",
            "subs": {"C2": "OBn", "C3": "OBn", "C4": "OBn", "C6": "OBn"},
            "anomeric_quat": {"alpha": "OMe", "beta": "CH2CF3"},
        })
        intent = DisplayIntent.from_dict({
            "highlights": [{"atoms": ["r1.CH2CF3"], "color": "accent_orange"}],
            "scene": {
                "kind": "reaction",
                "arrows": [{"reagent": "NIS / TfOH", "condition": "DCM, -20 °C"}],
                "titles": ["Donor (C1-quat)", "Product (inverted)"],
            },
        })
        res = draw_from_ir([donor, product], self.out_dir / "case3_c1_quat_reaction.cdxml", intent=intent)
        self._assert_delivered(res, "case3")

    def test_case4_tofogliflozin_hybrid_from_smiles(self):
        """Tofogliflozin spiro C-glucoside from pure SMILES via hybrid rigid-body stitching."""
        smi = "CCc1ccc(Cc2ccc3c(c2)[C@]2(OC3)O[C@H](CO)[C@@H](O)[C@H](O)[C@H]2O)cc1"
        ir = ir_from_smiles(smi)
        res = draw_from_ir(ir, self.out_dir / "case4_tofogliflozin.cdxml")
        self._assert_delivered(res, "case4_tofogliflozin")

    def test_case5_disaccharides_expanded_and_ball_and_idoa(self):
        """5a/5b: di-O-isopropylidene-Manf-(1->2)-Manp(OBn)3-STol (expanded + Man sphere+legend); 5c: Glc-(1->4)-L-IdoA."""
        spec_manf_manp = {
            "residues": {
                "donor": {
                    "sugar": "alpha-D-Manf",
                    "acetals": [["C2", "C3"], ["C5", "C6"]],
                },
                "acc": {
                    "sugar": "alpha-D-Manp",
                    "subs": {"C1": "STol", "C3": "OBn", "C4": "OBn", "C6": "OBn"},
                },
            },
            "linkages": [{"from": "donor.C1", "to": "acc.C2", "anomer": "alpha", "atom": "O"}],
        }
        ir_manf = compile_sugar_spec(spec_manf_manp)

        # 5a: Full expanded rigid-body assembly
        res_exp = draw_from_ir(ir_manf, self.out_dir / "case5a_manf_manp_expanded.cdxml")
        self._assert_delivered(res_exp, "case5a_expanded")

        # 5b: Shaded Orbital 'Man' sphere + Rounded legend box mode (MUST still pass Gate 1 full InChIKey!)
        intent_ball = DisplayIntent.from_dict({
            "balls": [{
                "subgraph_atoms": ["donor.*"],
                "label": "Man",
                "legend_box": True,
                "color": "ball_pink",
                "link_style": "bold_purple",
            }],
        })
        res_ball = draw_from_ir(ir_manf, self.out_dir / "case5b_manf_manp_ball.cdxml", intent=intent_ball)
        self._assert_delivered(res_ball, "case5b_ball")

        # 5c: Glc (4C1) -> (1->4) L-IdoA (1C4) heterodisaccharide in TRUE native conformers (default DisplayIntent!)
        ir_glc_idoa = compile_sugar_spec({
            "residues": {
                "glc": {
                    "sugar": "alpha-D-Glcp",
                    "subs": {"C2": "OBn", "C3": "OBn", "C4": "OBn", "C6": "OBz"},
                },
                "idoa": {
                    "sugar": "alpha-L-IdoA",
                    "subs": {"C1": "OMe", "C2": "OBn", "C3": "OBn", "C6": "CO2Me"},
                },
            },
            "linkages": [{"from": "glc.C1", "to": "idoa.C4", "anomer": "alpha", "atom": "O"}],
        })
        res_5c = draw_from_ir(ir_glc_idoa, self.out_dir / "case5c_glc_idoa.cdxml")
        self._assert_delivered(res_5c, "case5c_glc_idoa")
        self.assertFalse(
            any(d.get("code") == "layout_decision_needed" for d in res_5c.get("diagnostics", [])),
            f"True 4C1+1C4 horizontal glc-idoa should solve cleanly, got {res_5c.get('diagnostics')}",
        )

        # Verify 4C1 L-IdoA C5-ax-down crossing semantic Z-order (bold C3-C2 Z > rear C5-CO2Me Z) passes Gate 2!
        res_5c_4c1 = draw_from_ir(
            ir_glc_idoa,
            self.out_dir / "_tmp_case5c_4c1_zcheck.cdxml",
            intent=DisplayIntent.from_dict({"orientations": {"idoa": {"conformer": "4C1"}}}),
            emit_cdx=False,
            emit_png=False,
        )
        self.assertTrue(res_5c_4c1["ok"], f"4C1 Z-order check failed: {res_5c_4c1.get('gate1')} {res_5c_4c1.get('gate2')}")

        # Ball mode & allow_rotate continue to work cleanly
        res_5c_ball = draw_from_ir(
            ir_glc_idoa,
            self.out_dir / "_tmp_case5c_ball.cdxml",
            intent=DisplayIntent.from_dict({"balls": [{"subgraph_atoms": ["glc.*"], "label": "Glc", "legend_box": True}]}),
            emit_cdx=False,
            emit_png=False,
        )
        self.assertTrue(res_5c_ball["ok"], f"case5c_ball failed: {res_5c_ball.get('gate1')} {res_5c_ball.get('gate2')}")

    def test_case6_full_oligosaccharides_for_thesis(self):
        """Render & verify full unfolded oligosaccharides (maltose 2-6h, cellobiose 2-6i, maltotriose, Lewis X, isomaltose)."""
        cases = [
            (
                "case6a_maltose_2_6h",
                {
                    "residues": {
                        "glc1": {"sugar": "alpha-D-Glcp", "subs": {"C2": "OAc", "C3": "OAc", "C4": "OAc", "C6": "OAc"}},
                        "glc2": {"sugar": "alpha-D-Glcp", "subs": {"C1": "OMe", "C2": "OAc", "C3": "OAc", "C6": "OAc"}},
                    },
                    "linkages": [{"from": "glc1.C1", "to": "glc2.C4", "anomer": "alpha", "atom": "O"}],
                },
            ),
            (
                "case6b_cellobiose_2_6i",
                {
                    "residues": {
                        "glc1": {"sugar": "beta-D-Glcp", "subs": {"C2": "OBz", "C3": "OBz", "C4": "OBz", "C6": "OBz"}},
                        "glc2": {"sugar": "alpha-D-Glcp", "subs": {"C1": "OMe", "C2": "OBn", "C3": "OBn", "C6": "OBn"}},
                    },
                    "linkages": [{"from": "glc1.C1", "to": "glc2.C4", "anomer": "beta", "atom": "O"}],
                },
            ),
            (
                "case6c_maltotriose",
                {
                    "residues": {
                        "g1": {"sugar": "alpha-D-Glcp", "subs": {"C2": "OAc", "C3": "OAc", "C4": "OAc", "C6": "OAc"}},
                        "g2": {"sugar": "alpha-D-Glcp", "subs": {"C2": "OAc", "C3": "OAc", "C6": "OAc"}},
                        "g3": {"sugar": "alpha-D-Glcp", "subs": {"C1": "OMe", "C2": "OAc", "C3": "OAc", "C6": "OAc"}},
                    },
                    "linkages": [
                        {"from": "g1.C1", "to": "g2.C4", "anomer": "alpha", "atom": "O"},
                        {"from": "g2.C1", "to": "g3.C4", "anomer": "alpha", "atom": "O"},
                    ],
                },
            ),
            (
                "case6d_lewis_x_branched",
                {
                    "residues": {
                        "gal": {"sugar": "beta-D-Galp", "subs": {"C2": "OAc", "C3": "OAc", "C4": "OAc", "C6": "OAc"}},
                        "fuc": {"sugar": "alpha-L-Fucp", "subs": {"C2": "OBn", "C3": "OBn", "C4": "OBn"}},
                        "glcnac": {"sugar": "beta-D-GlcNAc", "subs": {"C1": "OMe", "C6": "OBn"}},
                    },
                    "linkages": [
                        {"from": "gal.C1", "to": "glcnac.C4", "anomer": "beta", "atom": "O"},
                        {"from": "fuc.C1", "to": "glcnac.C3", "anomer": "alpha", "atom": "O"},
                    ],
                },
            ),
            (
                "case6e_isomaltose_1_6",
                {
                    "residues": {
                        "g1": {"sugar": "alpha-D-Glcp", "subs": {"C2": "OBn", "C3": "OBn", "C4": "OBn", "C6": "OBz"}},
                        "g2": {"sugar": "alpha-D-Glcp", "subs": {"C1": "OMe", "C2": "OBn", "C3": "OBn", "C4": "OBn"}},
                    },
                    "linkages": [{"from": "g1.C1", "to": "g2.C6", "anomer": "alpha", "atom": "O"}],
                },
            ),
        ]
        for cname, spec in cases:
            with self.subTest(oligosaccharide=cname):
                ir = compile_sugar_spec(spec)
                res = draw_from_ir(ir, self.out_dir / f"{cname}.cdxml")
                self._assert_delivered(res, cname)
                self.assertFalse(
                    any(d.get("code") == "layout_decision_needed" for d in res.get("diagnostics", [])),
                    f"{cname} emitted unexpected layout_decision_needed: {res.get('diagnostics')}",
                )

    def test_case7_energy_emergent_rules_and_slex(self):
        """Verify emergent parallel/clearance laws (Glc a/b C2, Gal C6, x_flip chair, and full sLeX)."""
        import math
        import xml.etree.ElementTree as ET

        glc_a = compile_sugar_spec({
            "sugar": "alpha-D-Glcp",
            "subs": {"C1": "OMe", "C2": "OAc", "C3": "OAc", "C4": "OAc", "C6": "OAc"},
        })
        glc_b = compile_sugar_spec({
            "sugar": "beta-D-Glcp",
            "subs": {"C1": "OMe", "C2": "OAc", "C3": "OAc", "C4": "OAc", "C6": "OAc"},
        })
        res_ab = draw_from_ir(
            [glc_a, glc_b],
            self.out_dir / "case7_glc_alpha_vs_beta.cdxml",
            intent=DisplayIntent.from_dict({"scene": {"kind": "scope_grid", "per_row": 2, "titles": ["alpha-D-Glcp", "beta-D-Glcp"]}}),
        )
        self._assert_delivered(res_ab, "case7_glc_ab")
        self.assertEqual(res_ab["energy"]["hotspots"], [], f"Unexpected hotspots: {res_ab['energy']}")

        # Measure C2->O2 angles directly from written CDXML fragments
        def _chair_info(fr):
            nd = {n.attrib["id"]: tuple(map(float, n.attrib["p"].split())) for n in fr.findall("n") if "p" in n.attrib}
            elems = {n.attrib["id"]: int(n.attrib.get("Element", "6")) for n in fr.findall("n")}
            adj = {k: [] for k in nd}
            bdisp = {}
            for b in fr.findall("b"):
                u, v = b.attrib["B"], b.attrib["E"]
                if u in adj and v in adj:
                    adj[u].append(v)
                    adj[v].append(u)
                    bdisp[(u, v)] = bdisp[(v, u)] = b.attrib.get("Display", "")
            # Find the 6-membered ring starting at an O5 whose 2-3 edge is Bold
            for s in [k for k, el in elems.items() if el == 8 and len(adj[k]) == 2]:
                stack = [[s]]
                while stack:
                    path = stack.pop()
                    if len(path) == 6:
                        if s in adj[path[-1]]:
                            area2 = sum(nd[path[i]][0] * nd[path[(i + 1) % 6]][1] - nd[path[(i + 1) % 6]][0] * nd[path[i]][1] for i in range(6))
                            ord_p = path if area2 > 0 else [path[0]] + list(reversed(path[1:]))
                            if bdisp.get((ord_p[2], ord_p[3])) == "Bold":
                                return ord_p, nd, adj
                    else:
                        for nb in adj[path[-1]]:
                            if nb not in path:
                                stack.append(path + [nb])
            raise AssertionError("No standard bold chair ring found in fragment")

        root_ab = ET.parse(res_ab["cdxml"]).getroot()
        frags = root_ab.find("page").findall("fragment")
        self.assertEqual(len(frags), 2)
        c2_angles = []
        for fr in frags:
            ord_r, nd, adj = _chair_info(fr)
            c2_id = ord_r[2]
            rset = set(ord_r)
            exo_id = next(nb for nb in adj[c2_id] if nb not in rset)
            dx, dy = nd[exo_id][0] - nd[c2_id][0], nd[exo_id][1] - nd[c2_id][1]
            c2_angles.append(math.degrees(math.atan2(dy, dx)))
        self.assertGreater(c2_angles[0], 92.0, f"alpha-D-Glcp C2-eq should lean left (>92 deg), got {c2_angles[0]:.1f}")
        self.assertTrue(
            105.0 <= c2_angles[1] <= 130.0,
            f"beta-D-Glcp C2-eq should lock down-left (105..130 deg, BnO left), got {c2_angles[1]:.1f}",
        )

        # Gal C6-OAc must auto-flip RIGHT without any Gal hardcoding
        gal_a = compile_sugar_spec({
            "sugar": "alpha-D-Galp",
            "subs": {"C1": "OMe", "C2": "OAc", "C3": "OAc", "C4": "OAc", "C6": "OAc"},
        })
        res_gal = draw_from_ir(gal_a, self.out_dir / "case7_gal_auto_c6.cdxml")
        self._assert_delivered(res_gal, "case7_gal")
        self.assertEqual(res_gal["energy"]["hotspots"], [], f"Gal hotspots: {res_gal['energy']}")
        fr_gal = ET.parse(res_gal["cdxml"]).getroot().find("page").find("fragment")
        ord_g, nd_gal, adj_gal = _chair_info(fr_gal)
        c5_id = ord_g[5]
        c6_id = next(nb for nb in adj_gal[c5_id] if nb not in set(ord_g))
        o6_id = next(nb for nb in adj_gal[c6_id] if nb != c5_id)
        self.assertGreater(nd_gal[o6_id][0], nd_gal[c6_id][0] + 5.0, "Gal C6-OAc should auto-flip RIGHT to avoid C4-ax-up")

        # Standalone 3D x_flip chair Gate 1 & Gate 2 roundtrip
        glcnac = compile_sugar_spec({"sugar": "beta-D-GlcNAc", "subs": {"C1": "OMe", "C6": "OBn"}})
        res_xf = draw_from_ir(
            glcnac,
            self.out_dir / "case7_glcnac_xflip.cdxml",
            intent=DisplayIntent.from_dict({"orientations": {"r1": {"view": "x_flip"}}}),
        )
        self._assert_delivered(res_xf, "case7_glcnac_xflip")

        # Full sLeX branched tetrasaccharide (Neu5Ac-a(2->3)-Gal-b(1->4)-[Fuc-a(1->3)]-GlcNAc-b-OMe)
        slex_ir = compile_sugar_spec({
            "residues": {
                "neu5ac": {"sugar": "alpha-D-Neu5Ac", "subs": {"C1": "CO2H"}},
                "gal": {"sugar": "beta-D-Galp"},
                "fuc": {"sugar": "alpha-L-Fucp"},
                "glcnac": {"sugar": "beta-D-GlcNAc", "subs": {"C1": "OMe"}},
            },
            "linkages": [
                {"from": "neu5ac.C2", "to": "gal.C3", "anomer": "alpha", "atom": "O"},
                {"from": "gal.C1", "to": "glcnac.C4", "anomer": "beta", "atom": "O"},
                {"from": "fuc.C1", "to": "glcnac.C3", "anomer": "alpha", "atom": "O"},
            ],
        })
        res_slex = draw_from_ir(slex_ir, self.out_dir / "case7_slex_tetrasaccharide.cdxml")
        self._assert_delivered(res_slex, "case7_slex")
        res_slex_xf = draw_from_ir(
            slex_ir,
            self.out_dir / "case7_slex_xflip_explicit.cdxml",
            intent=DisplayIntent.from_dict({"orientations": {"glcnac": {"view": "x_flip"}}}),
        )
        self._assert_delivered(res_slex_xf, "case7_slex_xflip")

    def test_case8_quaternary_anomeric_sugars_and_panel_grid(self):
        """Verify bis-fused Mills fallback, [3.2.1] bridged ketal, spiro/nucleoside furanoses, multi-linker, and panel_grid."""
        from chemsmith.core.ir import ir_from_smiles

        specs = [
            ("Tofogliflozin", "CCc1ccc(Cc2ccc3c(c2)[C@]2(OC3)O[C@H](CO)[C@@H](O)[C@H](O)[C@H]2O)cc1"),
            ("Topiramate", "CC1(C)O[C@@H]2[C@@H](CO[C@@]3(COS(N)(=O)=O)OC(C)(C)O[C@@H]23)O1"),
            ("Ertugliflozin", "CCOc1ccc(Cc2cc([C@]34OC[C@](CO)(O3)[C@@H](O)[C@H](O)[C@H]4O)ccc2Cl)cc1"),
            ("Hydantocidin", "O=C1NC(=O)[C@@]2(N1)O[C@H](CO)[C@@H](O)[C@H]2O"),
            ("Remdesivir", "CCC(CC)COC(=O)[C@@H](C)N[P@@](=O)(OC[C@H]1O[C@@](C#N)(c2ccc3c(N)ncnn23)[C@H](O)[C@@H]1O)Oc1ccccc1"),
            ("Galactosyltransferase inhibitor", "CO[C@@H]1O[C@H](CO)[C@H](O)[C@H](CC[C@@]2(COP(=O)(O)OP(=O)(O)OC[C@H]3O[C@@H](n4ccc(=O)[nH]c4=O)[C@H](O)[C@@H]3O)O[C@H](CO)[C@H](O)[C@H](O)[C@H]2O)[C@H]1O"),
            ("Sucrose", "OC[C@H]1O[C@@](CO)(O[C@H]2O[C@H](CO)[C@@H](O)[C@H](O)[C@H]2O)[C@@H](O)[C@@H]1O"),
            ("GM3 disaccharide core", "CO[C@H]1O[C@H](CO)[C@H](O)[C@H](O[C@]2(C(=O)O)C[C@H](O)[C@@H](NC(C)=O)[C@H]([C@H](O)[C@H](O)CO)O2)[C@H]1O"),
        ]
        irs = [ir_from_smiles(smi, prefix=f"q{idx}_") for idx, (_, smi) in enumerate(specs)]
        titles = [nm for nm, _ in specs]
        res = draw_from_ir(
            irs,
            self.out_dir / "case8_quaternary_panel_grid.cdxml",
            intent=DisplayIntent.from_dict({
                "highlights": [{"style": "halo", "atoms": ["quaternary_anomeric"], "color": "highlight_peach", "radius_bl": 0.34}],
                "scene": {
                    "kind": "panel_grid",
                    "banner_title": "Bioactive Quaternary Anomeric Sugars",
                    "titles": titles,
                    "rows": [
                        {"panels": [
                            {"title": "I. Spiro & Bridged Ketals", "items": [0, 1, 2]},
                        ]},
                        {"panels": [
                            {"title": "II. Nucleosides & Gem-C,C", "items": [3, 4, 5]},
                            {"title": "III. O-Ketosides", "items": [6, 7]},
                        ]},
                    ],
                },
            }),
        )
        self._assert_delivered(res, "case8_quaternary_panel_grid")
        self.assertTrue(all(g["ok"] for g in res["gate1"]))

    def test_case9_rich_scenes_tables_cycles_orbitals_noesy(self):
        """Verify Condition Optimization tables, rich text (Symbol Greek), catalytic cycles, orbitals, NOESY, and composite cards."""
        import re
        from chemsmith.core.ir import ir_from_smiles

        donor4 = compile_sugar_spec({
            "sugar": "alpha-D-Manf",
            "acetals": [["C2", "C3"], ["C5", "C6"]],
            "anomeric_quat": {"alpha": "OABz", "beta": "CH2CF3"},
        })
        acc_man = compile_sugar_spec({
            "sugar": "alpha-D-Manp",
            "subs": {"C1": "STol", "C3": "OBn", "C4": "OBn", "C6": "OBn"},
        })
        prod_5e = compile_sugar_spec({
            "residues": {
                "donor": {
                    "sugar": "alpha-D-Manf",
                    "acetals": [["C2", "C3"], ["C5", "C6"]],
                    "anomeric_quat": {"beta": "CH2CF3"},
                },
                "acc": {
                    "sugar": "alpha-D-Manp",
                    "subs": {"C1": "STol", "C3": "OBn", "C4": "OBn", "C6": "OBn"},
                },
            },
            "linkages": [{"from": "donor.C1", "to": "acc.C2", "anomer": "alpha", "atom": "O"}],
        })

        # Subtest A: Reaction + right-side ball legend + Condition Optimization table + rich text
        intent_tbl = DisplayIntent.from_dict({
            "highlights": [{"style": "halo", "atoms": ["quaternary_anomeric"], "color": "highlight_peach", "radius_bl": 0.34}],
            "scene": {
                "kind": "reaction",
                "connectors": [
                    {"kind": "plus"},
                    {
                        "kind": "arrow",
                        "reagent": "Ph3PAuNTf2 (5 mol%), 5Å MS",
                        "condition": "Toluene, 0 °C~r.t., 2 h",
                    },
                ],
                "titles": ["**4**", "**Acceptor**", "**5e** (α-only, 85%^a / 79%^b)"],
                "per_molecule_intents": [
                    {},
                    {},
                    {
                        "balls": [{
                            "subgraph_atoms": ["donor.*"],
                            "label": "Man",
                            "color": "ball_pink",
                            "link_style": "bold_purple",
                            "legend_box": True,
                            "legend_side": "right",
                        }],
                    },
                ],
                "optimization_table": {
                    "title": "Condition Optimization",
                    "headers": ["Entry", "Deviation from standard", "Yield^{a}"],
                    "columns_split": 2,
                    "entries": [
                        {"entry": "1", "change": "None (Tol, 5Å MS, 2 h)", "yield": "85%^a (79%^b)", "highlight": True},
                        {"entry": "2", "change": "DCM / 4Å MS, 8 h", "yield": "51%^a (50%^b)"},
                        {"entry": "3", "change": "Tol / 4Å MS", "yield": "65%^a"},
                        {"entry": "4", "change": "PhCF3 / 5Å MS", "yield": "87%^a"},
                    ],
                    "footnote": "^{a} ^{19}F NMR yield. ^{b} Isolated yield.",
                },
            },
        })
        res_a = draw_from_ir([donor4, acc_man, prod_5e], self.out_dir / "case9a_reaction_opt_table.cdxml", intent=intent_tbl)
        self._assert_delivered(res_a, "case9a_reaction_opt_table")
        self.assertTrue(all(g["ok"] for g in res_a["gate1"]))
        cdxml_a = Path(res_a["cdxml"]).read_text(encoding="utf-8")
        self.assertIsNone(re.search(r"[\u0370-\u03ff]", cdxml_a), "CDXML leaked raw Unicode Greek characters")
        self.assertIn("OABz", cdxml_a)
        self.assertIn('LineType="Dashed"', cdxml_a)

        # Subtest B: Composite (catalytic cycle with 2p orbital + dashed side branch, and retrosynthetic/NOESY/shield card)
        glycal = ir_from_smiles("C=C1O[C@H]([C@H]2COC(C)(C)O2)[C@@H]2OC(C)(C)O[C@H]12", prefix="g_")
        hemiketal = compile_sugar_spec({
            "sugar": "alpha-D-Manf",
            "acetals": [["C2", "C3"], ["C5", "C6"]],
            "anomeric_quat": {"alpha": "OH", "beta": "CH2CF3"},
        })
        elim_byprod = ir_from_smiles("FC(F)(F)/C=C1/O[C@H]([C@H]2COC(C)(C)O2)[C@@H]2OC(C)(C)O[C@H]12", prefix="el_")

        # Actual planar sp2 oxocarbenium cation intermediate (C14H20F3O5+)
        ox_surr = ir_from_smiles("CC1(C)O[C@@H]2[C@H](O1)[C+](CC(F)(F)F)O[C@@H]2[C@H]1COC(C)(C)O1", prefix="ox2_")
        comp_intent = DisplayIntent.from_dict({
            "scene": {
                "kind": "composite",
                "direction": "row",
                "gap_bl": 2.6,
                "blocks": [
                    {
                        "mol_indices": [0, 1, 2, 3],
                        "card": {"style": "shadow", "capsule_title": "(a) Cu(I) ORPC Catalytic Cycle", "color": "frame_slate"},
                        "scene": {
                            "kind": "catalytic_cycle",
                            "cycle_mols": [0, 1, 2],
                            "angles_deg": [-90.0, 35.0, 155.0],
                            "center_label": "Cu(I) / Cu(II)\nCycle",
                            "steps": [
                                {"label": "CF3^{.} + Cu(II)", "color": "accent_blue"},
                                {"label": "H2O trap (2:1)", "color": "accent_teal"},
                                {"label": "Acetone:H2O", "color": "section_navy"},
                            ],
                            "side_branches": [
                                {
                                    "from_mol": 1,
                                    "to_mol": 3,
                                    "direction_deg": 20.0,
                                    "dist_bl": 3.4,
                                    "style": "no_go",
                                    "dashed": True,
                                    "color": "optimal_red",
                                    "label": "β-elimination\nsuppressed",
                                },
                            ],
                            "titles": ["**2**", "**Oxocarbenium Int.**", "**3**", "Byproduct"],
                        },
                        "annotations": [
                            {"kind": "orbital_2p", "mol": 1, "atom": "anomeric", "angle_deg": -90.0, "lobe_len_bl": 1.0, "label": "2p"},
                        ],
                    },
                    {
                        "mol_indices": [2, 0],
                        "card": {"style": "dashed", "header": "(b) Retrosynthesis & NOESY / Shielding", "color": "accent_blue"},
                        "scene": {
                            "kind": "reaction",
                            "connectors": [{"kind": "arrow", "style": "retrosynthetic", "reagent": "Retrosynthetic"}],
                            "titles": ["**3**", "**2**"],
                        },
                        "annotations": [
                            {"kind": "noesy", "from": {"mol": 0, "anchor": "top"}, "to": {"mol": 0, "anchor": "right"}, "label": "NOESY", "curvature": -0.35},
                            {"kind": "steric_shield", "p1": {"mol": 1, "anchor": "top-left", "dy_bl": -0.3}, "p2": {"mol": 1, "anchor": "top-right", "dy_bl": -0.3}, "label": "β-face shield"},
                        ],
                    },
                ],
            },
        })
        res_b = draw_from_ir([glycal, ox_surr, hemiketal, elim_byprod], self.out_dir / "case9b_composite_cycle_shield.cdxml", intent=comp_intent)
        self._assert_delivered(res_b, "case9b_composite_cycle_shield")
        self.assertTrue(all(g["ok"] for g in res_b["gate1"]))
        cdxml_b = Path(res_b["cdxml"]).read_text(encoding="utf-8")
        self.assertIsNone(re.search(r"[\u0370-\u03ff]", cdxml_b), "CDXML leaked raw Unicode Greek characters")
        self.assertIn('GraphicType="Orbital"', cdxml_b)
        self.assertIn('RectangleType="Shadow"', cdxml_b)
        self.assertIn('ArrowheadType="Angle"', cdxml_b)


if __name__ == "__main__":
    unittest.main(verbosity=2)
