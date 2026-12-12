"""Unit tests for ChemSmith v0.3.2 native geometry, scaffolds, and convergent T-branch arrows."""

from __future__ import annotations

import math
import sys
import tempfile
import unittest
from pathlib import Path
from typing import Dict, Tuple

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT / "src") not in sys.path:
    sys.path.insert(0, str(ROOT / "src"))

from chemsmith.core import DisplayIntent, ir_from_smiles
from chemsmith.core.ir import normalize_and_validate_scene
from chemsmith.layout import assemble_molecule, assemble_scene
from chemsmith.layout.scene_primitives import estimate_spans_width_height, parse_rich_text
from chemsmith.packs import load_packs
from chemsmith.pipeline import draw_from_ir
from chemsmith.recipe import render_recipe
from chemsmith.scaffolds import AdamantanePlugin, PyranoseChairPlugin, SteroidPlugin, default_scaffold_registry


def _assert_zero_gate_issues(tc: unittest.TestCase, res: Dict, label: str, *, allow_g2_warnings: bool = False) -> None:
    tc.assertTrue(res.get("ok"), f"{label}: render failed -> {res}")
    g1_raw = res.get("gate1", [])
    g1_list = g1_raw if isinstance(g1_raw, list) else [g1_raw]
    for idx, g1 in enumerate(g1_list):
        if isinstance(g1, dict):
            tc.assertTrue(g1.get("ok", True), f"{label} mol[{idx}] Gate 1 failed: {g1}")
            tc.assertEqual(g1.get("errors", []), [], f"{label} mol[{idx}] Gate 1 errors: {g1.get('errors')}")
            tc.assertEqual(g1.get("warnings", []), [], f"{label} mol[{idx}] Gate 1 warnings: {g1.get('warnings')}")
    g2 = res.get("gate2", {})
    tc.assertTrue(g2.get("ok", True), f"{label} Gate 2 failed: {g2}")
    tc.assertEqual(g2.get("errors", []), [], f"{label} Gate 2 errors: {g2.get('errors')}")
    if not allow_g2_warnings:
        tc.assertEqual(g2.get("warnings", []), [], f"{label} Gate 2 warnings: {g2.get('warnings')}")


def _angle_deg_at(p_a: Tuple[float, float], p_b: Tuple[float, float], p_c: Tuple[float, float]) -> float:
    """Interior angle ABC in degrees."""
    v1 = (p_a[0] - p_b[0], p_a[1] - p_b[1])
    v2 = (p_c[0] - p_b[0], p_c[1] - p_b[1])
    n1 = math.hypot(*v1)
    n2 = math.hypot(*v2)
    if n1 < 1e-9 or n2 < 1e-9:
        return 0.0
    cos_t = max(-1.0, min(1.0, (v1[0] * v2[0] + v1[1] * v2[1]) / (n1 * n2)))
    return math.degrees(math.acos(cos_t))


class TestV032GeometryAndTemplates(unittest.TestCase):
    # ------------------------------------------------------------------
    # 1. CH2CF3 zigzag, force_abbreviate, quaternary C1 ordering,
    #    exact (4R, 5R) Manf C5-H bold wedge, and legend C1-[*] vs O-[*]
    # ------------------------------------------------------------------
    def test_01_ch2cf3_zigzag_manf_4r5r_and_legend_stereo(self) -> None:
        smi_oh = "CC1(C)OC[C@@H](O1)[C@H]2O[C@@](O)(CC(F)(F)F)[C@H]3OC(C)(C)O[C@@H]23"
        smi_oabz = "CC1(C)OC[C@@H](O1)[C@H]2O[C@@](OC(=O)c3ccccc3C#CCCCC)(CC(F)(F)F)[C@H]3OC(C)(C)O[C@@H]23"
        smi_unassigned_c1 = "CC1(C)OC[C@@H](O1)[C@H]2OC(O)(CC(F)(F)F)[C@H]3OC(C)(C)O[C@@H]23"
        smi_legend_c1 = "CC1(C)OC[C@@H](O1)[C@H]2O[C@@]([*])(CC(F)(F)F)[C@H]3OC(C)(C)O[C@@H]23"
        smi_legend_o = "[*]O[C@H]1O[C@H](CO)[C@@H](O)[C@H](O)[C@H]1O"

        # (a) Default CH2CF3 leaves explicit -CH2- carbon and folds terminal -CF3
        ir_oh = ir_from_smiles(smi_oh)
        asm_def = assemble_molecule(ir_oh, DisplayIntent(style_pack="thesis_clean"))
        sa_labels_def = {
            nd["fragment_data"]["label"]
            for nd in asm_def.nodes.values()
            if nd.get("node_type") == "Fragment" and isinstance(nd.get("fragment_data"), dict)
        }
        self.assertIn("CF3", sa_labels_def)
        self.assertNotIn("CH2CF3", sa_labels_def)
        cf3_nid = next(
            nid
            for nid, nd in asm_def.nodes.items()
            if nd.get("node_type") == "Fragment"
            and isinstance(nd.get("fragment_data"), dict)
            and nd["fragment_data"].get("label") == "CF3"
        )
        cf3_nbs = [b["e"] if b["b"] == cf3_nid else b["b"] for b in asm_def.bonds if cf3_nid in (b["b"], b["e"])]
        self.assertEqual(len(cf3_nbs), 1)
        ch2_nd = asm_def.nodes[cf3_nbs[0]]
        self.assertEqual(ch2_nd.get("symbol"), "C", "Default CH2CF3 must keep explicit -CH2- carbon")

        # (b) force_abbreviate={"CH2CF3": True} collapses into CH2CF3 superatom
        asm_forced = assemble_molecule(
            ir_oh,
            DisplayIntent.from_dict({
                "style_pack": "thesis_clean",
                "abbreviate": {"auto_fold": True, "force_abbreviate": {"CH2CF3": True}},
            }),
        )
        sa_labels_forced = {
            nd["fragment_data"]["label"]
            for nd in asm_forced.nodes.values()
            if nd.get("node_type") == "Fragment" and isinstance(nd.get("fragment_data"), dict)
        }
        self.assertIn("CH2CF3", sa_labels_forced)

        # (c) Exact (4R, 5R) Manf C5-H bold WedgeBegin + quaternary C1 C-UP / O-DOWN
        reg = default_scaffold_registry()
        for tag, smi in (("C1-OH", smi_oh), ("C1-OABz", smi_oabz), ("C1-unassigned", smi_unassigned_c1)):
            ir_m = ir_from_smiles(smi)
            plug, mt = reg.match_all(ir_m)[0]
            self.assertEqual(mt.plugin_name, "furanose")
            lk = plug.layout_2d(ir_m, mt)
            c1 = mt.atom_map["C1"]
            c5 = mt.atom_map["C5"]
            h_c5 = f"__h_{c5}"
            self.assertIn(h_c5, lk.extra_display_h, f"{tag}: missing explicit C5-H")
            self.assertEqual(
                lk.extra_display_h[h_c5]["display"],
                "WedgeBegin",
                f"{tag}: (4R, 5R) D-Manf C5-H must be bold WedgeBegin",
            )
            ring_ids = set(mt.core_atom_ids)
            c1_exos = [nb for nb in ir_m.neighbor_ids(c1) if nb not in ring_ids]
            c_br = next(nb for nb in c1_exos if ir_m.atom_by_id(nb).element == "C")
            o_br = next(nb for nb in c1_exos if ir_m.atom_by_id(nb).element == "O")
            # Screen y-down: C-branch UP (y < c1_y), O-branch DOWN (y > c1_y)
            self.assertLess(lk.coords[c_br][1], lk.coords[c1][1], f"{tag}: C1 carbon branch must be UP")
            self.assertGreater(lk.coords[o_br][1], lk.coords[c1][1], f"{tag}: C1 oxygen branch must be DOWN")

        # (d) Full Gate 1 InChIKey/CIP + Gate 2 fidelity for (4R, 5R) Manf C1(OH) and C1(OABz)
        with tempfile.TemporaryDirectory() as tmp:
            for tag, smi in (("manf_oh", smi_oh), ("manf_oabz", smi_oabz)):
                res = draw_from_ir(
                    ir_from_smiles(smi),
                    Path(tmp) / f"{tag}.cdxml",
                    intent={"style_pack": "thesis_clean"},
                    emit_svg=False,
                    emit_png=False,
                )
                _assert_zero_gate_issues(self, res, tag)

        # (e) scope_grid legend: stereogenic C1-[*] preserves WedgedHashBegin; non-stereogenic O-[*] stays plain
        sc_c1 = assemble_scene(
            [ir_from_smiles(smi_oh)],
            DisplayIntent.from_dict({
                "style_pack": "thesis_clean",
                "scene": {
                    "kind": "scope_grid",
                    "legend": {"label": "Man =", "smiles": smi_legend_c1},
                },
            }),
        )
        leg_c1_asm = sc_c1.molecules[-1]
        wild_c1 = next(nid for nid, nd in leg_c1_asm.nodes.items() if nd.get("symbol") == "*" or nd.get("element") == 0)
        wild_c1_bonds = [b for b in leg_c1_asm.bonds if wild_c1 in (b["b"], b["e"])]
        self.assertEqual(len(wild_c1_bonds), 1)
        self.assertEqual(
            wild_c1_bonds[0].get("display"),
            "WedgedHashBegin",
            "Stereogenic C1-[*] legend bond must preserve WedgedHashBegin",
        )

        sc_o = assemble_scene(
            [ir_from_smiles(smi_oh)],
            DisplayIntent.from_dict({
                "style_pack": "thesis_clean",
                "scene": {
                    "kind": "scope_grid",
                    "legend": {"label": "G =", "smiles": smi_legend_o},
                },
            }),
        )
        leg_o_asm = sc_o.molecules[-1]
        wild_o = next(nid for nid, nd in leg_o_asm.nodes.items() if nd.get("symbol") == "*" or nd.get("element") == 0)
        wild_o_bonds = [b for b in leg_o_asm.bonds if wild_o in (b["b"], b["e"])]
        self.assertEqual(len(wild_o_bonds), 1)
        self.assertEqual(
            wild_o_bonds[0].get("display", ""),
            "",
            "Non-stereogenic O-[*] legend bond must remain plain",
        )

    # ------------------------------------------------------------------
    # 2. AdamantanePlugin: 1-adamantanol, 2-adamantanol, 1-adamantyl-beta-D-Glcp
    # ------------------------------------------------------------------
    def test_02_adamantane_cage_plugin_and_gates(self) -> None:
        plugin = AdamantanePlugin()
        cases = {
            "1_adamantanol": "OC12CC3CC(C1)CC(C2)C3",
            "2_adamantanol": "OC1C2CC3CC1CC(C2)C3",
            "1_adamantyl_beta_D_Glcp": "OC[C@H]1O[C@@H](OC23CC4CC(C2)CC(C3)C4)[C@H](O)[C@@H](O)[C@@H]1O",
        }
        with tempfile.TemporaryDirectory() as tmp:
            for name, smi in cases.items():
                ir = ir_from_smiles(smi)
                matches = plugin.match(ir)
                self.assertEqual(len(matches), 1, f"{name}: expected 1 adamantane match")
                lk = plugin.layout_2d(ir, matches[0])
                self.assertEqual(len(lk.extra_crossing_pairs), 1, f"{name}: expected exactly 1 crossing pair")
                front_b, rear_b = lk.extra_crossing_pairs[0]
                self.assertEqual(lk.z_overrides.get(front_b), 5)
                self.assertEqual(lk.z_overrides.get(rear_b), -5)

                res = draw_from_ir(
                    ir,
                    Path(tmp) / f"{name}.cdxml",
                    intent={"style_pack": "thesis_clean"},
                    emit_svg=False,
                    emit_png=False,
                )
                _assert_zero_gate_issues(self, res, name)

    # ------------------------------------------------------------------
    # 3. SteroidPlugin: cholesterol, estradiol, testosterone, cholesteryl-beta-D-Glcp
    # ------------------------------------------------------------------
    def test_03_steroid_tetracycle_plugin_and_gates(self) -> None:
        plugin = SteroidPlugin()
        bond_len = 25.2
        cases = {
            "cholesterol": (
                "C[C@H](CCCC(C)C)[C@H]1CC[C@@H]2[C@@]1(CC[C@H]3[C@H]2CC=C4[C@@]3(CC[C@@H](C4)O)C)C",
                ("C10", "C13"),
                ("C8", "C9", "C14"),
            ),
            "estradiol": (
                "C[C@]12CC[C@H]3[C@@H](CCc4cc(O)ccc43)[C@@H]1CC[C@@H]2O",
                ("C13",),
                ("C8", "C9", "C14"),
            ),
            "testosterone": (
                "C[C@]12CC[C@H]3[C@@H](CCC4=CC(=O)CC[C@@]43C)[C@@H]1CC[C@@H]2O",
                ("C10", "C13"),
                ("C8", "C9", "C14"),
            ),
            "cholesteryl_beta_D_Glcp": (
                "C[C@H](CCCC(C)C)[C@H]1CC[C@@H]2[C@@]1(CC[C@H]3[C@H]2CC=C4[C@@]3(CC[C@@H](C4)O[C@@H]5O[C@H](CO)[C@@H](O)[C@H](O)[C@H]5O)C)C",
                ("C10", "C13"),
                ("C8", "C9", "C14"),
            ),
        }
        with tempfile.TemporaryDirectory() as tmp:
            for name, (smi, me_roles, h_roles) in cases.items():
                ir = ir_from_smiles(smi)
                matches = plugin.match(ir)
                self.assertEqual(len(matches), 1, f"{name}: expected 1 steroid match")
                mt = matches[0]
                lk = plugin.layout_2d(ir, mt, bond_len=bond_len)
                core_ids = set(mt.core_atom_ids)

                # Vertical C10 / C13 angular methyls pointing strictly UP (-90 deg)
                for mr in me_roles:
                    cid = mt.atom_map[mr]
                    exos = [n for n in ir.neighbor_ids(cid) if n not in core_ids]
                    self.assertEqual(len(exos), 1, f"{name} {mr}: expected 1 angular methyl")
                    cx, cy = lk.coords[cid]
                    mx, my = lk.coords[exos[0]]
                    self.assertAlmostEqual(mx - cx, 0.0, delta=0.05, msg=f"{name} {mr}-Me not vertical")
                    self.assertLess(my, cy, f"{name} {mr}-Me must point UP")

                # Explicit bridgehead H on C8 / C9 / C14 at exact 0.88 BL
                for hr in h_roles:
                    cid = mt.atom_map[hr]
                    h_id = f"__h_ster_{hr}_{cid}"
                    self.assertIn(h_id, lk.extra_display_h, f"{name}: missing bridgehead {hr}-H")
                    self.assertIn(lk.extra_display_h[h_id]["display"], ("WedgeBegin", "WedgedHashBegin"))
                    d_bl = math.hypot(
                        lk.coords[h_id][0] - lk.coords[cid][0],
                        lk.coords[h_id][1] - lk.coords[cid][1],
                    ) / bond_len
                    self.assertAlmostEqual(d_bl, 0.88, delta=0.02, msg=f"{name} {hr}-H length != 0.88 BL")

                res = draw_from_ir(
                    ir,
                    Path(tmp) / f"{name}.cdxml",
                    intent={"style_pack": "thesis_clean"},
                    emit_svg=False,
                    emit_png=False,
                )
                _assert_zero_gate_issues(self, res, name)

    # ------------------------------------------------------------------
    # 4. L-Rhap (conformer="auto") & L-Fucp resolve to 1C4 chair
    # ------------------------------------------------------------------
    def test_04_l_rhap_and_l_fucp_auto_1c4_chair(self) -> None:
        plugin = PyranoseChairPlugin()
        cases = {
            "l_rhap_stol": "CO[C@@H]1[C@H]2OC(C)(C)O[C@H]2[C@H](Sc2ccc(C)cc2)O[C@H]1C",
            "l_fucp_ome": "CO[C@@H]1O[C@@H](C)[C@@H](O)[C@@H](O)[C@@H]1O",
        }
        with tempfile.TemporaryDirectory() as tmp:
            for name, smi in cases.items():
                ir = ir_from_smiles(smi)
                matches = plugin.match(ir)
                self.assertEqual(len(matches), 1, f"{name}: expected 1 pyranose match")
                mt = matches[0]
                self.assertEqual(mt.params.get("conformer"), "1C4", f"{name}: expected auto-matched 1C4")

                # Explicit conformer="auto" option must also resolve to 1C4
                lk = plugin.layout_2d(ir, mt, options={"conformer": "auto"})
                self.assertEqual(lk.meta.get("conformer"), "1C4", f"{name}: conformer='auto' must resolve to 1C4")

                res = draw_from_ir(
                    ir,
                    Path(tmp) / f"{name}.cdxml",
                    intent={
                        "style_pack": "thesis_clean",
                        "orientations": {"pyr_1": {"conformer": "auto"}},
                    },
                    emit_svg=False,
                    emit_png=False,
                )
                _assert_zero_gate_issues(self, res, name)

    # ------------------------------------------------------------------
    # 5. 1,2:3,4-Diacetonide-alpha-D-Galp compact ketals (leg_bl <= 1.07)
    #    & 4,6-benzylidene-2-deoxy-2-CF3-alpha-D-Glcp-OMe C2-CF3 clearance
    # ------------------------------------------------------------------
    def test_05_galp_compact_ketals_and_2cf3_glcp_clearance(self) -> None:
        plugin = PyranoseChairPlugin()
        bond_len = 25.2

        # (a) 1,2:3,4-di-O-isopropylidene-alpha-D-Galp
        smi_galp = "CC1(C)O[C@H]2O[C@H](CO)[C@H]3OC(C)(C)O[C@H]3[C@H]2O1"
        ir_galp = ir_from_smiles(smi_galp)
        mt_galp = plugin.match(ir_galp)[0]
        lk_galp = plugin.layout_2d(ir_galp, mt_galp, bond_len=bond_len)
        ring_ids = set(mt_galp.core_atom_ids)
        ketal_legs = []
        for role in ("C1", "C2", "C3", "C4"):
            cid = mt_galp.atom_map[role]
            for nb in ir_galp.neighbor_ids(cid):
                if nb not in ring_ids and ir_galp.atom_by_id(nb).element == "O":
                    d_bl = math.hypot(
                        lk_galp.coords[nb][0] - lk_galp.coords[cid][0],
                        lk_galp.coords[nb][1] - lk_galp.coords[cid][1],
                    ) / bond_len
                    ketal_legs.append(d_bl)
        self.assertEqual(len(ketal_legs), 4)
        self.assertLessEqual(max(ketal_legs), 1.07, f"Galp ketal leg too long: {ketal_legs}")

        # (b) 4,6-benzylidene-2-deoxy-2-CF3-alpha-D-Glcp-OMe
        smi_2cf3 = "CO[C@H]1O[C@@H]2CO[C@H](c3ccccc3)O[C@H]2[C@H](O)[C@H]1C(F)(F)F"
        ir_2cf3 = ir_from_smiles(smi_2cf3)
        mt_2cf3 = plugin.match(ir_2cf3)[0]
        self.assertEqual(mt_2cf3.params.get("conformer"), "4C1")
        asm_2cf3 = assemble_molecule(ir_2cf3, DisplayIntent(style_pack="thesis_clean"))
        c1_id = mt_2cf3.atom_map["C1"]
        c2_id = mt_2cf3.atom_map["C2"]
        ring_2 = set(mt_2cf3.core_atom_ids)
        c1_o = next(nb for nb in ir_2cf3.neighbor_ids(c1_id) if nb not in ring_2)
        c2_cf3 = next(nb for nb in ir_2cf3.neighbor_ids(c2_id) if nb not in ring_2)

        p_c1 = (asm_2cf3.nodes[c1_id]["x"], asm_2cf3.nodes[c1_id]["y"])
        p_c1o = (asm_2cf3.nodes[c1_o]["x"], asm_2cf3.nodes[c1_o]["y"])
        p_c2 = (asm_2cf3.nodes[c2_id]["x"], asm_2cf3.nodes[c2_id]["y"])
        p_cf3 = (asm_2cf3.nodes[c2_cf3]["x"], asm_2cf3.nodes[c2_cf3]["y"])

        ang_c1o = math.degrees(math.atan2(p_c1o[1] - p_c1[1], p_c1o[0] - p_c1[0]))
        ang_cf3 = math.degrees(math.atan2(p_cf3[1] - p_c2[1], p_cf3[0] - p_c2[0]))
        # C2-CF3 points cleanly down-left (~118 deg) away from axial-down C1-OMe (~90 deg)
        self.assertGreater(ang_cf3, 108.0, f"C2-CF3 angle {ang_cf3:.1f} deg should tilt down-left (~118 deg)")
        self.assertLess(ang_cf3, 135.0, f"C2-CF3 angle {ang_cf3:.1f} deg out of down-left range")
        self.assertGreater(ang_cf3 - ang_c1o, 18.0, f"C2-CF3 ({ang_cf3:.1f}) too close to C1-OMe ({ang_c1o:.1f})")

        with tempfile.TemporaryDirectory() as tmp:
            for tag, ir_obj in (("galp_diac", ir_galp), ("glcp_2cf3", ir_2cf3)):
                res = draw_from_ir(
                    ir_obj,
                    Path(tmp) / f"{tag}.cdxml",
                    intent={"style_pack": "thesis_clean"},
                    emit_svg=False,
                    emit_png=False,
                )
                _assert_zero_gate_issues(self, res, tag)

    # ------------------------------------------------------------------
    # 6. Symmetric Ph2P(O)H & exact 180.00 deg internal alkynes
    # ------------------------------------------------------------------
    def test_06_symmetric_ph2poh_and_180_internal_alkynes(self) -> None:
        # (a) Symmetric Ph2P(O)H: P=O straight UP (-90 deg), P-H straight DOWN (+90 deg), mirror-symmetric Ph rings
        smi_ph2poh = "O=[PH](c1ccccc1)c1ccccc1"
        ir_p = ir_from_smiles(smi_ph2poh)
        asm_p = assemble_molecule(ir_p, DisplayIntent(style_pack="thesis_clean"))
        p_id = next(nid for nid, nd in asm_p.nodes.items() if nd.get("symbol") == "P")
        o_id = next(nid for nid, nd in asm_p.nodes.items() if nd.get("symbol") == "O")
        h_id = next(nid for nid, nd in asm_p.nodes.items() if nd.get("symbol") == "H")
        px, py = asm_p.nodes[p_id]["x"], asm_p.nodes[p_id]["y"]
        ox, oy = asm_p.nodes[o_id]["x"], asm_p.nodes[o_id]["y"]
        hx, hy = asm_p.nodes[h_id]["x"], asm_p.nodes[h_id]["y"]

        ang_po = math.degrees(math.atan2(oy - py, ox - px))
        ang_ph = math.degrees(math.atan2(hy - py, hx - px))
        self.assertAlmostEqual(ang_po, -90.0, delta=0.5, msg=f"P=O angle {ang_po:.2f} != -90 deg")
        self.assertAlmostEqual(ang_ph, 90.0, delta=0.5, msg=f"P-H angle {ang_ph:.2f} != +90 deg")

        # Mirror symmetry across x = px for all phenyl carbons
        c_pts = [(nd["x"] - px, nd["y"] - py) for nid, nd in asm_p.nodes.items() if nd.get("symbol") == "C"]
        self.assertEqual(len(c_pts), 12)
        for dx, dy in c_pts:
            mirror_dist = min(math.hypot((-dx) - ox2, dy - oy2) for ox2, oy2 in c_pts)
            self.assertLess(mirror_dist, 0.25, f"Ph2P(O)H carbon ({dx:.2f},{dy:.2f}) lacks mirror partner")

        # (b) Internal alkynes exact 180.00 deg collinearity
        alkyne_cases = {
            "o_hexynyl_benzoic_acid": "CCCCC#Cc1ccccc1C(=O)O",
            "op_alkyne_beta_glcp": "O=P(C#C[C@@H]1O[C@H](CO)[C@@H](O)[C@H](O)[C@H]1O)(c1ccccc1)c1ccccc1",
            "beta_glcp_alkyne_beta_glcp": "OC[C@H]1O[C@@H](C#C[C@@H]2O[C@H](CO)[C@@H](O)[C@H](O)[C@H]2O)[C@H](O)[C@@H](O)[C@@H]1O",
        }
        with tempfile.TemporaryDirectory() as tmp:
            res_p = draw_from_ir(
                ir_p,
                Path(tmp) / "ph2poh.cdxml",
                intent={"style_pack": "thesis_clean"},
                emit_svg=False,
                emit_png=False,
            )
            _assert_zero_gate_issues(self, res_p, "ph2poh")

            for name, smi in alkyne_cases.items():
                ir_a = ir_from_smiles(smi)
                asm_a = assemble_molecule(ir_a, DisplayIntent(style_pack="thesis_clean"))
                adj = {nid: [] for nid in asm_a.nodes}
                triple_edges = []
                for b in asm_a.bonds:
                    adj[b["b"]].append(b["e"])
                    adj[b["e"]].append(b["b"])
                    if float(b.get("order", 1.0)) >= 2.5:
                        triple_edges.append((b["b"], b["e"]))
                self.assertEqual(len(triple_edges), 1, f"{name}: expected 1 triple bond")
                u, v = triple_edges[0]
                for sp_c, sp_other in ((u, v), (v, u)):
                    ext = [n for n in adj[sp_c] if n != sp_other]
                    self.assertEqual(len(ext), 1)
                    ang = _angle_deg_at(
                        (asm_a.nodes[ext[0]]["x"], asm_a.nodes[ext[0]]["y"]),
                        (asm_a.nodes[sp_c]["x"], asm_a.nodes[sp_c]["y"]),
                        (asm_a.nodes[sp_other]["x"], asm_a.nodes[sp_other]["y"]),
                    )
                    self.assertAlmostEqual(ang, 180.0, delta=0.1, msg=f"{name}: alkyne angle {ang:.2f} != 180.00 deg")

                res_a = draw_from_ir(
                    ir_a,
                    Path(tmp) / f"{name}.cdxml",
                    intent={"style_pack": "thesis_clean"},
                    emit_svg=False,
                    emit_png=False,
                )
                _assert_zero_gate_issues(self, res_a, name)

    # ------------------------------------------------------------------
    # 7. convergent_branch schema validation + rendering & zero T-stem overlap
    # ------------------------------------------------------------------
    def test_07_convergent_branch_validation_and_rendering(self) -> None:
        # (a) Positive schema validation: scene-level dict, scene-level list, and arrow-level dict
        valid_branch = {
            "step": 1,
            "reactants": ["Sc1nc2ccccc2s1"],
            "products": ["CS(=O)(=O)c1nc2ccccc2s1"],
            "reagent": "H2O2, (NH4)6Mo7O24",
            "condition": "EtOH, rt, 12 h",
            "product_labels": ["1.2 equiv."],
            "stem_x_frac": 0.42,
            "stem_head_type": "",
        }
        sc_ok1 = normalize_and_validate_scene({"kind": "reaction", "convergent_branch": valid_branch})
        self.assertIn("convergent_branch", sc_ok1)
        sc_ok2 = normalize_and_validate_scene({"kind": "reaction", "convergent_branches": [valid_branch]})
        self.assertEqual(len(sc_ok2["convergent_branches"]), 1)
        sc_ok3 = normalize_and_validate_scene({
            "kind": "reaction",
            "arrows": [{"reagent": "DMP"}, {"reagent": "LiHMDS", "convergent_branch": valid_branch}],
        })
        self.assertIn("convergent_branch", sc_ok3["arrows"][1])

        # (b) Negative schema validation
        invalid_cases = [
            {"kind": "reaction", "convergent_branch": "not_a_dict"},
            {"kind": "reaction", "convergent_branch": {"unknown_key": 1}},
            {"kind": "reaction", "convergent_branch": {"step": -1, "smiles": "CCO"}},
            {"kind": "reaction", "convergent_branch": {"stem_x_frac": 0.0, "smiles": "CCO"}},
            {"kind": "reaction", "convergent_branch": {"stem_x_frac": 1.0, "smiles": "CCO"}},
            {"kind": "reaction", "convergent_branch": {"stem_head_type": "InvalidHead", "smiles": "CCO"}},
            {"kind": "reaction", "convergent_branch": {"reactants": ["not_valid_smiles%%%"]}},
            {"kind": "reaction", "convergent_branches": {"step": 0, "smiles": "CCO"}},
        ]
        for bad_sc in invalid_cases:
            with self.subTest(bad_sc=bad_sc):
                with self.assertRaises(ValueError):
                    normalize_and_validate_scene(bad_sc)

        # (c) Full 2-step reaction render with convergent T-branch: Gate 1 + Gate 2 zero errors/warnings
        #     and strict zero overlap between vertical T-stem and any caption bbox
        recipe = {
            "style_pack": "thesis_clean",
            "items": [
                {"smiles": "CC1(C)OC[C@@H](O1)[C@H]2OC(O)[C@H]3OC(C)(C)O[C@@H]23", "title": "M1"},
                {"smiles": "CC1(C)OC[C@@H](O1)[C@H]2OC(=O)[C@H]3OC(C)(C)O[C@@H]23", "title": "M2"},
                {"smiles": "CC1(C)OC[C@@H](O1)[C@H]2OC(=C)[C@H]3OC(C)(C)O[C@@H]23", "title": "M3"},
            ],
            "scene": {
                "kind": "reaction",
                "max_width_pt": 1200.0,
                "arrows": [
                    {"reagent": "DMP (1.5 equiv.)", "condition": "CH2Cl2, rt, 2 h"},
                    {
                        "reagent": "Step I: LiHMDS (2.4 equiv.)\nStep II: DBU (2.0 equiv.)",
                        "condition": "THF, -78 °C to rt",
                        "convergent_branch": {
                            "reactants": ["Sc1nc2ccccc2s1"],
                            "products": ["CS(=O)(=O)c1nc2ccccc2s1"],
                            "reagent": "H2O2, (NH4)6Mo7O24",
                            "condition": "EtOH, rt, 12 h",
                            "reactant_labels": ["BT-SH"],
                            "product_labels": ["1.2 equiv."],
                        },
                    },
                ],
            },
        }
        with tempfile.TemporaryDirectory() as tmp:
            res = render_recipe(recipe, out_cdxml=Path(tmp) / "t_branch.cdxml", emit_svg=True, emit_png=True)
            _assert_zero_gate_issues(self, res, "convergent_t_branch")

        # Assemble scene directly to assert vertical T-stem geometry & caption clearance
        mols = [ir_from_smiles(it["smiles"]) for it in recipe["items"]]
        scene = assemble_scene(
            mols,
            DisplayIntent.from_dict({
                "style_pack": "thesis_clean",
                "scene": recipe["scene"],
            }),
        )
        v_stems = [
            d for d in scene.dividers
            if abs(d["p1"][0] - d["p2"][0]) < 1e-3 and abs(d["p2"][1] - d["p1"][1]) > 10.0
        ]
        self.assertEqual(len(v_stems), 1, f"Expected 1 vertical T-stem divider, got {scene.dividers}")
        stem = v_stems[0]
        sx = stem["p1"][0]
        sy0 = min(stem["p1"][1], stem["p2"][1])
        sy1 = max(stem["p1"][1], stem["p2"][1])

        style = load_packs(include_user_packs=False).styles["thesis_clean"]
        def_sz = float(style.get("label_size", 12.0))
        for cap in scene.captions:
            sz = float(cap.get("size", def_sz))
            sp = parse_rich_text(cap["text"], default_size=sz, style=style)
            cw, ch = estimate_spans_width_height(sp, default_size=sz)
            just = str(cap.get("justification", "Center"))
            cx = float(cap["x"])
            cy = float(cap["y"])
            if just == "Left":
                x0, x1 = cx, cx + cw
            elif just == "Right":
                x0, x1 = cx - cw, cx
            else:
                x0, x1 = cx - 0.5 * cw, cx + 0.5 * cw
            y0 = cy - 0.72 * sz
            y1 = y0 + ch
            overlaps_x = (x0 - 2.0) <= sx <= (x1 + 2.0)
            overlaps_y = not (y1 < sy0 - 1.0 or y0 > sy1 + 1.0)
            self.assertFalse(
                overlaps_x and overlaps_y,
                f"Vertical T-stem x={sx:.1f} y=[{sy0:.1f},{sy1:.1f}] overlaps caption {cap['text']!r} "
                f"box=[{x0:.1f},{y0:.1f},{x1:.1f},{y1:.1f}]",
            )

    # ------------------------------------------------------------------
    # 8. v0.3.3 edge cases: redundant-@ adamantane bridgeheads (< 2s)
    #    & Kdo / per-acetylated Neu5Ac glycerol sidechains on chair
    # ------------------------------------------------------------------
    def test_08_v033_adamantane_redundant_stereo_and_kdo_neu5ac_glycerol(self) -> None:
        import time

        # (a) Achiral adamantane bridgeheads carrying redundant/inconsistent @/@@ tags must not hang
        #     and must pass Gate 1 + Gate 2 with 0 errors and 0 warnings.
        adam_cases = {
            "adam_radical_redundant": "[C@]34CC5C[C@@H](C[C@H](C5)C3)C4",
            "adam_1ol_redundant": "O[C@]34CC5C[C@@H](C[C@H](C5)C3)C4",
            "adam_1ol_3d_tags": "O[C@]12C[C@H]3C[C@H](C[C@H](C3)C1)C2",
            "adam_1glcp_redundant": "O[C@H]1[C@H](O)[C@@H](CO)O[C@@H](O[C@]34CC5C[C@@H](C[C@H](C5)C3)C4)[C@@H]1O",
            "rimantadine_redundant": "C[C@H](N)[C@]12CC3C[C@@H](C[C@H](C3)C1)C2",
        }
        with tempfile.TemporaryDirectory() as tmp:
            for name, smi in adam_cases.items():
                t0 = time.perf_counter()
                ir = ir_from_smiles(smi)
                res = draw_from_ir(
                    ir,
                    Path(tmp) / f"{name}.cdxml",
                    intent={"style_pack": "thesis_clean"},
                    emit_svg=False,
                    emit_png=False,
                )
                dt = time.perf_counter() - t0
                self.assertLess(dt, 2.0, f"{name} took {dt:.2f}s (expected < 2.0s)")
                _assert_zero_gate_issues(self, res, name)

        # (b) Kdo (2-carbon glycerol C7-C8) & Neu5Ac (3-carbon glycerol C7-C8-C9), free & per-acetylated,
        #     on chair conformers with exact RDKit 2D star-parity wedge/hash stereo and zero collisions.
        pyr = PyranoseChairPlugin()
        uloso_cases = {
            "Kdo_free": ("O=C(O)[C@]1(O)C[C@@H](O)[C@H](O)[C@@H]([C@H](O)CO)O1", "4C1", 2),
            "Kdo_manno_free": ("O=C(O)[C@]1(O)C[C@@H](O)[C@@H](O)[C@@H]([C@H](O)CO)O1", "4C1", 2),
            "Kdo_perAc_OMe": (
                "COC(=O)[C@]1(OC(C)=O)C[C@@H](OC(C)=O)[C@H](OC(C)=O)[C@@H]([C@H](OC(C)=O)COC(C)=O)O1",
                "4C1",
                2,
            ),
            "Kdo_manno_perAc_OMe": (
                "COC(=O)[C@]1(OC(C)=O)C[C@@H](OC(C)=O)[C@@H](OC(C)=O)[C@@H]([C@H](OC(C)=O)COC(C)=O)O1",
                "4C1",
                2,
            ),
            "Neu5Ac_free": ("CC(=O)N[C@@H]1[C@@H](O)C[C@@](O)(C(=O)O)O[C@H]1[C@@H](O)[C@H](O)CO", "1C4", 3),
            "Neu5Ac_perAc_OMe": (
                "CC(=O)N[C@@H]1[C@@H](OC(C)=O)C[C@@](O)(C(=O)OC)O[C@H]1[C@@H](OC(C)=O)[C@H](OC(C)=O)COC(C)=O",
                "1C4",
                3,
            ),
        }
        with tempfile.TemporaryDirectory() as tmp:
            for name, (smi, exp_conf, exp_glen) in uloso_cases.items():
                ir = ir_from_smiles(smi)
                matches = pyr.match(ir)
                self.assertEqual(len(matches), 1, f"{name}: expected 1 pyranose chair match")
                mt = matches[0]
                self.assertEqual(mt.params.get("conformer"), exp_conf, f"{name}: unexpected conformer")
                self.assertEqual(mt.params.get("c6_kind"), "glycerol", f"{name}: expected c6_kind='glycerol'")
                self.assertEqual(
                    len(mt.params.get("glycerol_carbons", ())),
                    exp_glen,
                    f"{name}: expected {exp_glen}-carbon glycerol chain",
                )
                res = draw_from_ir(
                    ir,
                    Path(tmp) / f"{name}.cdxml",
                    intent={"style_pack": "thesis_clean"},
                    emit_svg=False,
                    emit_png=False,
                )
                _assert_zero_gate_issues(self, res, name)


if __name__ == "__main__":
    unittest.main(verbosity=2)
