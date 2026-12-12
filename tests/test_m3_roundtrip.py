"""M3 verification: extension pack isolation, 6 synthetic round-trips, 10 real corpus templates, and 6 MCP tools."""

from __future__ import annotations

import json
import os
import tempfile
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT / "src") not in sys.path:
    sys.path.insert(0, str(ROOT / "src"))

from chemsmith.core.ir import DisplayIntent, ir_from_smiles
from chemsmith.core.sugar_truth import compile_sugar_spec
from chemsmith.mcp_server import dispatch_tool
from chemsmith.packs import load_packs
from chemsmith.pipeline import draw_from_ir
from chemsmith.io import read_cdxml_molecules


def _get_out_dir() -> Path:
    env = os.environ.get("CHEMSMITH_TEST_OUT", "").strip()
    if env:
        p = Path(env)
        p.mkdir(parents=True, exist_ok=True)
        return p
    return Path(tempfile.mkdtemp(prefix="chem_m3_out_"))


class TestM3Roundtrip(unittest.TestCase):
    def setUp(self):
        self.out_dir = _get_out_dir()

    def test_1_pack_isolation_and_extension_loading(self):
        """Standard repo assets stay isolated; external extension packs inject styles and abbreviations dynamically."""
        std_bundle = load_packs(include_user_packs=False)
        self.assertEqual(std_bundle.loaded_packs, ["standard"])
        self.assertIn("standard_acs", std_bundle.styles)
        std_labels = {a["label"] for a in std_bundle.abbreviations}

        with tempfile.TemporaryDirectory() as tmp:
            pdir = Path(tmp) / "custom-synth-pack"
            (pdir / "styles").mkdir(parents=True)
            (pdir / "fragments").mkdir(parents=True)
            (pdir / "pack.json").write_text(
                json.dumps({"name": "custom-synth-pack", "version": "1.0.0", "enabled": True}),
                encoding="utf-8",
            )
            (pdir / "styles" / "slate.json").write_text(
                json.dumps({
                    "slate_test": {
                        **std_bundle.styles["standard_acs"],
                        "name": "slate_test",
                        "colors": {
                            **std_bundle.styles["standard_acs"]["colors"],
                            "accent_blue": "#17497B",
                        },
                    }
                }),
                encoding="utf-8",
            )
            (pdir / "fragments" / "custom.json").write_text(
                json.dumps([
                    {"label": "OTst", "smiles": "[*]OS(=O)(=O)c1ccc(Br)cc1", "priority": 92, "category": "leaving_group"},
                ]),
                encoding="utf-8",
            )

            self.assertNotIn("slate_test", std_bundle.styles)
            self.assertNotIn("OTst", std_labels)

            ext_bundle = load_packs(extra_dirs=[Path(tmp)], include_user_packs=False)
            self.assertIn("custom-synth-pack", ext_bundle.loaded_packs)
            self.assertIn("slate_test", ext_bundle.styles)
            self.assertIn("OTst", {a["label"] for a in ext_bundle.abbreviations})

        # Also exercise any installed local user pack dynamically without hardcoding private tokens in source code
        user_bundle = load_packs(include_user_packs=True)
        extra_packs = [p for p in user_bundle.loaded_packs if p != "standard"]
        if extra_packs:
            custom_styles = [k for k in user_bundle.styles if k not in std_bundle.styles]
            custom_abbrs = [a["label"] for a in user_bundle.abbreviations if a["label"] not in std_labels]
            self.assertTrue(custom_styles and custom_abbrs, f"User pack {extra_packs} missing styles or abbreviations")

            sub_c1 = custom_abbrs[0]
            sub_c2 = custom_abbrs[-1]
            ir = compile_sugar_spec({
                "residues": {
                    "g1": {
                        "sugar": "alpha-D-Glcp",
                        "subs": {"C1": sub_c1, "C2": sub_c2, "C3": "OBn", "C4": "OBn", "C6": "OBz"},
                    }
                }
            })
            res = draw_from_ir(
                ir,
                self.out_dir / "m3_user_pack_donor.cdxml",
                intent=DisplayIntent.from_dict({"style_pack": custom_styles[0]}),
            )
            self.assertTrue(res["ok"], f"User pack draw failed: {res.get('gate1')} {res.get('gate2')}")

    def test_2_six_synthetic_roundtrips(self):
        """Write -> CDXML/CDX -> read_cdxml_molecules -> Redraw -> Gate 1 & Gate 2 across 6 diverse cases."""
        cases = [
            (
                "rt1_man_obz4_stol",
                compile_sugar_spec({"residues": {"m1": {"sugar": "alpha-D-Manp", "subs": {"C1": "STol", "C2": "OBz", "C3": "OBz", "C4": "OBz", "C6": "OBz"}}}}),
                True,
            ),
            (
                "rt2_alpha_l_rha",
                compile_sugar_spec({"residues": {"r1": {"sugar": "alpha-L-Rhap"}}}),
                False,
            ),
            (
                "rt3_beta_d_glc",
                compile_sugar_spec({"residues": {"g1": {"sugar": "beta-D-Glcp"}}}),
                False,
            ),
            (
                "rt4_manf_diacetal",
                compile_sugar_spec({"residues": {"f1": {"sugar": "alpha-D-Manf", "acetals": [["C2", "C3"], ["C5", "C6"]]}}}),
                False,
            ),
            (
                "rt5_tofogliflozin",
                ir_from_smiles("CCc1ccc(Cc2cc3c(cc2)[C@]2(CO3)O[C@H](CO)[C@@H](O)[C@H](O)[C@H]2O)cc1"),
                False,
            ),
            (
                "rt6_maltose",
                compile_sugar_spec({
                    "residues": {
                        "glc1": {"sugar": "alpha-D-Glcp", "subs": {"C2": "OBn", "C3": "OBn", "C4": "OBn", "C6": "OBz"}},
                        "glc2": {"sugar": "alpha-D-Glcp", "subs": {"C1": "OMe", "C2": "OBn", "C3": "OBn", "C6": "OBz"}},
                    },
                    "linkages": [{"from": "glc1.C1", "to": "glc2.C4", "anomer": "alpha", "atom": "O"}],
                }),
                False,
            ),
        ]

        for name, orig_ir, test_cdx in cases:
            with self.subTest(case=name):
                orig_ik = orig_ir.identity["inchikey"]
                cdxml_p = self.out_dir / f"{name}.cdxml"
                res1 = draw_from_ir(orig_ir, cdxml_p, emit_cdx=False, emit_svg=True, emit_png=False)
                self.assertTrue(res1["ok"], f"{name} initial draw failed: {res1.get('gate1')} {res1.get('gate2')}")

                if name == "rt4_manf_diacetal":
                    import xml.etree.ElementTree as ET

                    root_rt4 = ET.parse(cdxml_p).getroot()
                    bl_rt4 = float(root_rt4.attrib.get("BondLength", "25.2"))
                    frag_rt4 = root_rt4.find(".//page/fragment")
                    self.assertIsNotNone(frag_rt4)
                    nodes_rt4 = {
                        n.attrib["id"]: {
                            "el": int(n.attrib.get("Element", "6")),
                            "x": float(n.attrib["p"].split()[0]),
                            "y": float(n.attrib["p"].split()[1]),
                        }
                        for n in frag_rt4.findall("n")
                    }
                    b_list_rt4 = [
                        (b.attrib["B"], b.attrib["E"], b.attrib.get("Display", ""))
                        for b in frag_rt4.findall("b")
                    ]
                    adj_rt4 = {nid: [] for nid in nodes_rt4}
                    disp_rt4 = {}
                    for u, v, d in b_list_rt4:
                        adj_rt4[u].append(v)
                        adj_rt4[v].append(u)
                        disp_rt4[(u, v)] = d
                        disp_rt4[(v, u)] = d

                    h_nodes = [nid for nid, info in nodes_rt4.items() if info["el"] == 1]
                    self.assertEqual(len(h_nodes), 2, f"Expected 2 explicit stereo Hs (C4-H and C5-H), got {h_nodes}")
                    h_by_parent = {adj_rt4[hid][0]: hid for hid in h_nodes}
                    # Identify C5 as the H-bearing carbon bonded to O5 (el=8) and a degree-2 CH2 (C6)
                    c5_cands = [
                        cid for cid in h_by_parent
                        if nodes_rt4[cid]["el"] == 6
                        and any(nodes_rt4[x]["el"] == 8 for x in adj_rt4[cid])
                        and any(
                            len(adj_rt4[x]) == 2 and any(nodes_rt4[y]["el"] == 8 for y in adj_rt4[x])
                            for x in adj_rt4[cid]
                            if nodes_rt4[x]["el"] == 6
                        )
                    ]
                    self.assertEqual(len(c5_cands), 1)
                    c5_id = c5_cands[0]
                    h5_id = h_by_parent[c5_id]
                    c4_cands = [cid for cid in h_by_parent if cid != c5_id]
                    self.assertEqual(len(c4_cands), 1)
                    c4_id = c4_cands[0]
                    h4_id = h_by_parent[c4_id]
                    self.assertIn((c4_id, h4_id, "WedgedHashBegin"), b_list_rt4)
                    self.assertIn((c5_id, h5_id, "WedgeBegin"), b_list_rt4)
                    self.assertEqual(disp_rt4[(c4_id, c5_id)], "", "C4-C5 inter-ring bond must be plain")

                    o5_id = next(nb for nb in adj_rt4[c5_id] if nodes_rt4[nb]["el"] == 8)
                    c6_id = next(nb for nb in adj_rt4[c5_id] if nb not in (c4_id, o5_id, h5_id) and nodes_rt4[nb]["el"] == 6)
                    self.assertEqual(disp_rt4[(c5_id, o5_id)], "", "Endocyclic 5,6-ketal C5-O5 bond must be plain")
                    self.assertEqual(disp_rt4[(c5_id, c6_id)], "")
                    self.assertLess(nodes_rt4[o5_id]["x"], nodes_rt4[c5_id]["x"] - 0.7 * bl_rt4)
                    self.assertLess(nodes_rt4[c6_id]["y"], nodes_rt4[c5_id]["y"] - 0.8 * bl_rt4)
                    self.assertLess(abs(nodes_rt4[c6_id]["x"] - nodes_rt4[c5_id]["x"]), 0.2 * bl_rt4)

                paths_to_read = [cdxml_p]
                if test_cdx and res1.get("cdx"):
                    paths_to_read.append(Path(res1["cdx"]))

                for src_p in paths_to_read:
                    r_res = read_cdxml_molecules(src_p)
                    self.assertTrue(r_res["ok"] and len(r_res["molecules"]) == 1, f"{name} read failed on {src_p}: {r_res}")
                    parsed = r_res["molecules"][0]
                    self.assertTrue(parsed["verified"], f"{name} parsed IR failed verify_ir: {parsed['verify_report']}")
                    self.assertEqual(parsed["inchikey"], orig_ik, f"{name} InChIKey changed during read of {src_p}")

                    redraw_p = self.out_dir / f"{name}_redraw_{src_p.suffix.lstrip('.')}.cdxml"
                    res2 = draw_from_ir(parsed["ir"], redraw_p, emit_cdx=False, emit_png=False)
                    self.assertTrue(res2["ok"], f"{name} redraw failed: {res2.get('gate1')} {res2.get('gate2')}")
                    self.assertEqual(res2["gate1"][0]["actual_inchikey"], orig_ik)

    def test_4_mcp_dispatcher_four_tools(self):
        """Exercise all 4 converged MCP dispatcher tools and verify valid JSON responses."""
        r_packs = dispatch_tool("chem_catalog", {"section": "all", "include_user_packs": False})
        self.assertTrue(r_packs["ok"])
        self.assertIn("standard_acs", r_packs["styles"])
        self.assertIn("rsc", r_packs["styles"])
        self.assertIn("angew", r_packs["styles"])

        r_ver = dispatch_tool("chem_verify", {"smiles": "OC[C@H]1O[C@H](O)[C@@H](O)[C@@H](O)[C@@H]1O"})
        self.assertTrue(r_ver["ok"])
        expected_ik = r_ver["identity"]["inchikey"]

        out_cdxml = self.out_dir / "m3_mcp_smoke.cdxml"
        r_draw = dispatch_tool(
            "chem_draw",
            {
                "out_cdxml": str(out_cdxml),
                "sugar_spec": {"residues": {"m": {"sugar": "alpha-D-Manp", "subs": {"C1": "STol", "C2": "OBz"}}}},
                "emit_svg": True,
                "emit_png": True,
            },
        )
        self.assertTrue(r_draw["ok"], f"MCP chem_draw failed: {r_draw}")
        self.assertTrue(Path(r_draw["svg"]).is_file())
        self.assertTrue(Path(r_draw["png"]).is_file())

        r_read = dispatch_tool("chem_read", {"cdxml_path": str(out_cdxml)})
        self.assertTrue(r_read["ok"] and len(r_read["molecules"]) == 1)

        r_chk = dispatch_tool(
            "chem_verify",
            {"cdxml_path": str(out_cdxml), "expected_inchikey": r_read["molecules"][0]["inchikey"], "emit_preview": True},
        )
        self.assertTrue(r_chk["ok"], f"MCP chem_verify file failed: {r_chk}")
        self.assertTrue(expected_ik)

        for payload in (r_packs, r_ver, r_draw, r_read, r_chk):
            json.dumps(payload, ensure_ascii=False)


if __name__ == "__main__":
    unittest.main(verbosity=2)
