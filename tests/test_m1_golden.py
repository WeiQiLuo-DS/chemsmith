"""M1 Golden Acceptance Suite: 24+ reference sugars (InChIKey + Gate 1/2 + SVG/PNG) & 5 negative rejection tests."""

from __future__ import annotations

import os
import sys
import tempfile
import unittest
import xml.etree.ElementTree as ET
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT / "src"))

from chemsmith.core.sugar_truth import SUGAR_TRUTH_TABLE, compile_sugar_spec
from chemsmith.gates import run_geometry_gate, run_identity_gate
from chemsmith.pipeline import draw_from_ir


class TestM1Golden(unittest.TestCase):
    def test_golden_sugars_end_to_end(self):
        """Compile -> Verify IR -> Draw CDXML/SVG/PNG -> Gate 1 (disk 3D InChIKey) -> Gate 2 (geometry) across all 30 sugars."""
        with tempfile.TemporaryDirectory() as tmp:
            tmp_dir = Path(tmp)
            checked = 0
            for name, entry in SUGAR_TRUTH_TABLE.items():
                for anomer, ref_ik in [("alpha", entry.ref_inchikey_alpha), ("beta", entry.ref_inchikey_beta)]:
                    if ref_ik is None:
                        continue
                    checked += 1
                    ir = compile_sugar_spec({"sugar": f"{anomer}-{name}"})
                    self.assertEqual(
                        ir.identity["inchikey"],
                        ref_ik,
                        f"Truth compiler InChIKey mismatch on {anomer}-{name}",
                    )
                    out_cdxml = tmp_dir / f"{anomer}_{name}.cdxml"
                    res = draw_from_ir(ir, out_cdxml, emit_cdx=False, emit_svg=True, emit_png=True)
                    self.assertTrue(res["ok"], f"Pipeline failed on {anomer}-{name}: {res}")
                    self.assertTrue(Path(res["svg"]).is_file(), f"Missing SVG on {anomer}-{name}")
                    self.assertTrue(Path(res["png"]).is_file(), f"Missing PNG on {anomer}-{name}")
                    self.assertGreater(Path(res["svg"]).stat().st_size, 200)
            self.assertGreaterEqual(checked, 24)

    def test_neg1_reject_trans_diol_acetal(self):
        with self.assertRaises(ValueError) as ctx:
            compile_sugar_spec({"sugar": "alpha-D-Glcp", "acetals": [["C2", "C3"]]})
        self.assertIn("INVALID_TRANS_ACETAL", str(ctx.exception))

    def test_neg2_reject_6deoxy_c6_sub(self):
        with self.assertRaises(ValueError) as ctx:
            compile_sugar_spec({"sugar": "alpha-L-Rhap", "subs": {"C6": "OBn"}})
        self.assertIn("INVALID_6DEOXY_C6_SUB", str(ctx.exception))

    def test_neg3_gate1_catches_flipped_c1_stereochemistry(self):
        """Flipping C1 exocyclic atom UP/DOWN in the disk CDXML of alpha-L-Rhap must fail Gate 1!"""
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp) / "rha.cdxml"
            ir = compile_sugar_spec({"sugar": "alpha-L-Rhap", "subs": {"C1": "OMe"}})
            res = draw_from_ir(ir, p, emit_cdx=False, emit_png=False)
            self.assertTrue(res["ok"])

            # Corrupt disk CDXML: move BOTH the C1-OMe Fragment node AND its internal attachment atom UP -> DOWN
            tree = ET.parse(p)
            root = tree.getroot()
            frag = root.find(".//page/fragment")
            frag_nodes = [n for n in frag.findall("n") if n.attrib.get("NodeType") == "Fragment"]
            c1_ome = min(frag_nodes, key=lambda n: float(n.attrib["p"].split()[1]))
            x, y = map(float, c1_ome.attrib["p"].split())
            c1_ome.attrib["p"] = f"{x:.2f} {y + 52.0:.2f}"
            for inn in c1_ome.findall("./fragment/n"):
                if inn.attrib.get("NodeType") != "ExternalConnectionPoint":
                    ix, iy = map(float, inn.attrib["p"].split())
                    inn.attrib["p"] = f"{ix:.2f} {iy + 52.0:.2f}"
            corrupt = Path(tmp) / "rha_corrupt.cdxml"
            tree.write(corrupt, encoding="utf-8", xml_declaration=True)

            g1 = run_identity_gate(corrupt, ir)
            self.assertFalse(g1["ok"], "Gate 1 MUST reject C1 epimer corruption")
            self.assertNotEqual(g1["actual_inchikey"], ir.identity["inchikey"])

    def test_neg4_gate2_catches_label_collision(self):
        """Overlapping two <t> labels in CDXML must fail Gate 2 with label_collision."""
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp) / "man.cdxml"
            ir = compile_sugar_spec({
                "sugar": "alpha-D-Manp",
                "subs": {"C1": "STol", "C2": "OBz", "C3": "OBz", "C4": "OBz", "C6": "OBz"},
            })
            res = draw_from_ir(ir, p, emit_cdx=False, emit_png=False)
            self.assertTrue(res["ok"])

            tree = ET.parse(p)
            ts = tree.findall(".//page/fragment/n/t")
            self.assertGreaterEqual(len(ts), 2)
            ts[1].attrib["p"] = ts[0].attrib["p"]
            ts[1].attrib["Justification"] = ts[0].attrib.get("Justification", "Left")
            corrupt = Path(tmp) / "man_label_overlap.cdxml"
            tree.write(corrupt, encoding="utf-8", xml_declaration=True)

            g2 = run_geometry_gate(corrupt)
            self.assertFalse(g2["ok"])
            codes = {e["code"] for e in g2["errors"]}
            self.assertIn("label_collision", codes)

    def test_neg5_gate2_catches_unmarked_crossing(self):
        """Removing CrossingBonds from intersecting C2-ax-up & O5-C5 bonds must fail Gate 2."""
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp) / "man_cross.cdxml"
            ir = compile_sugar_spec({
                "sugar": "alpha-D-Manp",
                "subs": {"C1": "STol", "C2": "OBz", "C3": "OBz", "C4": "OBz", "C6": "OBz"},
            })
            res = draw_from_ir(ir, p, emit_cdx=False, emit_png=False)
            self.assertTrue(res["ok"])

            tree = ET.parse(p)
            removed = 0
            for b in tree.findall(".//page/fragment/b"):
                if "CrossingBonds" in b.attrib:
                    del b.attrib["CrossingBonds"]
                    removed += 1
            self.assertGreater(removed, 0)
            corrupt = Path(tmp) / "man_unmarked_cross.cdxml"
            tree.write(corrupt, encoding="utf-8", xml_declaration=True)

            g2 = run_geometry_gate(corrupt)
            self.assertFalse(g2["ok"])
            codes = {e["code"] for e in g2["errors"]}
            self.assertIn("unmarked_crossing", codes)


if __name__ == "__main__":
    unittest.main(verbosity=2)
