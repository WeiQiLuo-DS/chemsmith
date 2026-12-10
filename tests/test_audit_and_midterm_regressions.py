"""Comprehensive regression suite covering 19 audit defects, 7 midterm bugs, and Batch 1/2 primitives."""

from __future__ import annotations

import os
import tempfile
import unittest
import xml.etree.ElementTree as ET
from pathlib import Path
from unittest import mock

import yaml
from PIL import Image
from rdkit import Chem

from chemsmith import draw_from_ir, verify_file
from chemsmith.core.ir import AtomIR, BondIR, ChemIR, DisplayIntent, MotifTagIR, StereoIR, ir_from_smiles, ir_to_rdkit, verify_ir
from chemsmith.canvas.vector_doc import VDot, VLine, VRect, cdxml_to_vector_doc, scene_to_vector_doc
from chemsmith.core.rich_text import parse_rich_text
from chemsmith.core.sugar_truth import compile_sugar_spec
from chemsmith.gates.geometry_gate import run_geometry_gate
from chemsmith.gates.identity_gate import run_identity_gate
from chemsmith.io.cdxml_reader import read_cdxml_molecules
from chemsmith.io.cdxml_writer import scene_to_cdxml_text, write_cdxml
from chemsmith.layout import assemble_molecule, assemble_scene
from chemsmith.packs import load_packs
from chemsmith.render.external import _split_hook_cmd, run_external_cdx
from chemsmith.render.png_renderer import render_png
from chemsmith.render.preview import render_preview
from chemsmith.scaffolds.pyranose_chair import chair_exo_lobes
from chemsmith.scaffolds.templates import get_pyranose_template
from chemsmith.superatom import AbbreviationRegistry

ROOT = Path(__file__).resolve().parents[1]
HELPER_PATH = ROOT / "scripts" / "dsh_install_helper.py"


class TestAuditAndMidtermRegressions(unittest.TestCase):
    def test_audit_p0_sugar_truth_acetals_nucleotides_ribf_c5(self) -> None:
        # P0-1: 4,6-benzylidene & 4,6-isopropylidene true CIP InChIKey
        ir_bzl_free = compile_sugar_spec({
            "sugar": "alpha-D-Glcp",
            "acetals": [{"sites": ["C4", "C6"], "kind": "benzylidene"}],
        })
        self.assertEqual(ir_bzl_free.identity.get("inchikey"), "FOLRUCXBTYDAQK-PTEOKISQSA-N")

        ir_bzl = compile_sugar_spec({
            "sugar": "alpha-D-Glcp",
            "subs": {"C1": "OMe"},
            "acetals": [{"sites": ["C4", "C6"], "kind": "benzylidene"}],
        })
        self.assertEqual(ir_bzl.identity.get("inchikey"), "VVSWDMJYIDBTMV-KJKVDNPUSA-N")

        ir_iso = compile_sugar_spec({
            "sugar": "alpha-D-Glcp",
            "subs": {"C1": "OMe"},
            "acetals": [{"sites": ["C4", "C6"], "kind": "isopropylidene"}],
        })
        self.assertTrue(ir_iso.identity.get("inchikey"))

        # P0-2 & P0-3: UDP / GDP [nH] kekulize, CMP 3D stereochemistry, R vs S enantiomers distinct
        ir_udp = compile_sugar_spec({"sugar": "alpha-D-Glcp", "subs": {"C1": "UDP"}})
        ir_gdp = compile_sugar_spec({"sugar": "alpha-D-Glcp", "subs": {"C1": "GDP"}})
        ir_cmp = compile_sugar_spec({"sugar": "alpha-D-Glcp", "subs": {"C1": "CMP"}})
        self.assertEqual(ir_cmp.identity["inchikey"], "VSEZWIFGTPHCCH-JZMIEXBBSA-N")
        self.assertTrue(ir_udp.identity.get("inchikey"))
        self.assertTrue(ir_gdp.identity.get("inchikey"))

        ir_r = compile_sugar_spec({"sugar": "alpha-D-Glcp", "subs": {"C1": "[*]O[C@H](C)C(=O)O"}})
        ir_s = compile_sugar_spec({"sugar": "alpha-D-Glcp", "subs": {"C1": "[*]O[C@@H](C)C(=O)O"}})
        self.assertNotEqual(ir_r.identity["inchikey"], ir_s.identity["inchikey"])

        # P0-2: pentofuranose C5 linkage acceptor
        ir_rib_c5 = compile_sugar_spec({
            "residues": {"a": {"sugar": "alpha-D-Glcp"}, "b": {"sugar": "beta-D-Ribf", "subs": {"C1": "OMe"}}},
            "linkages": [{"from": "a.C1", "to": "b.C5"}],
        })
        self.assertEqual(ir_rib_c5.identity.get("formula"), "C12H22O10")

    def test_audit_p0_valence_superatom_nonclosedshell_triplet(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            tdp = Path(td)
            # P0-4: H+, BF4-, AlH4-, [CH3+], 13C, Pd, non-covalent dative
            for idx, smi in enumerate([
                "[H+]",
                "[B-](F)(F)(F)F",
                "[AlH4-]",
                "[CH3+]",
                "[13CH4]",
                "Cl[Pd](Cl)(P(c1ccccc1)(c1ccccc1)c1ccccc1)P(c1ccccc1)(c1ccccc1)c1ccccc1",
            ]):
                ir = ir_from_smiles(smi, prefix=f"v{idx}")
                res = draw_from_ir(ir, tdp / f"val_{idx}.cdxml", emit_cdx=False, emit_png=True)
                self.assertTrue(res["ok"], f"{smi} failed: {res}")

            # Non-covalent dative H-count emission
            ir_dat = ChemIR(
                atoms=[AtomIR("n1", "N"), AtomIR("b1", "B"), AtomIR("f1", "F"), AtomIR("f2", "F"), AtomIR("f3", "F")],
                bonds=[
                    BondIR("bd", "n1", "b1", kind="dative", order=1.0),
                    BondIR("bf1", "b1", "f1"),
                    BondIR("bf2", "b1", "f2"),
                    BondIR("bf3", "b1", "f3"),
                ],
            )
            verify_ir(ir_dat)
            sc_dat = assemble_scene([ir_dat])
            xml_dat = scene_to_cdxml_text(sc_dat)
            self.assertIn('NumHydrogens="3"', xml_dat)
            vdoc_dat = scene_to_vector_doc(sc_dat)
            self.assertTrue(any(isinstance(it, VLine) for it in vdoc_dat.items))

            # P0-5: enantiomeric UDP must NOT fold into natural UDP
            ent_udp = (
                "C1=CN(C(=O)NC1=O)[C@H]2[C@H]([C@@H]([C@H](O2)COP(=O)(O)OP(=O)(O)OC)O)O"
            )
            ir_ent = ir_from_smiles(ent_udp, prefix="ent")
            asm_ent = assemble_molecule(ir_ent)
            labels_ent = {(nd.get("fragment_data") or {}).get("label") for nd in asm_ent.nodes.values()}
            self.assertNotIn("UDP", labels_ent)

            # P0-6: non-closed-shell Gate 1 rejects O/N swaps, charge mismatch, radical mismatch, connectivity isomer
            ir_rad = ir_from_smiles("C[CH2]", prefix="r1")
            cdx_rad = write_cdxml(assemble_scene([ir_rad]), tdp / "rad.cdxml")
            ir_wrong_el = ChemIR(atoms=[AtomIR("a1", "N"), AtomIR("a2", "C", radical=1)], bonds=[BondIR("b1", "a1", "a2")])
            verify_ir(ir_wrong_el)
            self.assertFalse(run_identity_gate(cdx_rad, ir_wrong_el)["ok"])
            ir_wrong_rad = ir_from_smiles("CC", prefix="r2")
            self.assertFalse(run_identity_gate(cdx_rad, ir_wrong_rad)["ok"])

            # P0-7: Triplet diradical roundtrip (CDXML writer + reader + Gate 1 + VectorDoc 2 VDot)
            ir_trip = ChemIR(atoms=[AtomIR("c1", "C", radical=2), AtomIR("c2", "C")], bonds=[BondIR("b1", "c1", "c2")])
            verify_ir(ir_trip)
            res_t = draw_from_ir(ir_trip, tdp / "trip.cdxml", emit_cdx=False, emit_png=True)
            self.assertTrue(res_t["ok"], res_t)
            cdxml_t = (tdp / "trip.cdxml").read_text(encoding="utf-8")
            self.assertIn('Radical="Triplet"', cdxml_t)
            ir_back = read_cdxml_molecules(tdp / "trip.cdxml")["molecules"][0]["ir"]
            self.assertEqual(sum(a.radical for a in ir_back.atoms), 2)
            vdoc_t = cdxml_to_vector_doc(tdp / "trip.cdxml")
            vdots = [it for it in vdoc_t.items if isinstance(it, VDot)]
            self.assertGreaterEqual(len(vdots), 2)

    def test_audit_p1_autofold_helpers_fonts_cdxml_gates_external(self) -> None:
        # P1-1: non-sugar organic & organometallic auto-folding
        for smi, want_label in [
            ("Cl[Pd](Cl)(P(c1ccccc1)(c1ccccc1)c1ccccc1)P(c1ccccc1)(c1ccccc1)c1ccccc1", "PPh3"),
            ("c1ccccc1O[Si](C)(C)C(C)(C)C", "OTBS"),
            ("CC(C)(C)OC(=O)N[C@@H](C)C(=O)OC", "NHBoc"),
            ("CC1(C)OB(c2ccc(C(F)(F)F)cc2)OC1(C)C", "Bpin"),
        ]:
            ir = ir_from_smiles(smi)
            asm = assemble_molecule(ir)
            labels = {nd.get("fragment_data", {}).get("label") for nd in asm.nodes.values() if nd.get("fragment_data")}
            self.assertIn(want_label, labels, f"Expected {want_label} folded in {smi}, got {labels}")

        # P1-2: install helper avoids .resolve() so POSIX symlink venvs keep their prefix
        src_helper = HELPER_PATH.read_text(encoding="utf-8")
        self.assertIn("os.path.abspath(str(python_path))", src_helper)
        self.assertNotIn("python_path.resolve()", src_helper)

        # P1-4: element="M" generic atom does not raise ValueError
        ir_m = ChemIR(atoms=[AtomIR("m1", "M", label="M"), AtomIR("l1", "C")], bonds=[BondIR("b1", "m1", "l1", kind="dative")])
        verify_ir(ir_m)
        asm_m = assemble_molecule(ir_m)
        self.assertEqual(asm_m.nodes["m1"]["element"], 0)

        # P1-6: bridged camphor & Pd(PPh3)2Cl2 pass Gate 2
        with tempfile.TemporaryDirectory() as td:
            tdp = Path(td)
            for idx, smi in enumerate([
                "CC1(C)C2CCC1(C)C(=O)C2",
                "Cl[Pd](Cl)(P(c1ccccc1)(c1ccccc1)c1ccccc1)P(c1ccccc1)(c1ccccc1)c1ccccc1",
            ]):
                ir = ir_from_smiles(smi)
                res = draw_from_ir(ir, tdp / f"g2_{idx}.cdxml", emit_cdx=False, emit_png=True)
                self.assertTrue(res["ok"], f"{smi} Gate 2/1 failed: {res}")

            # P1-5a/b/c/d: <group> container, Order="dative", custom <fonttable>, multi-fragment verify_file
            custom_cdxml = tdp / "group_custom.cdxml"
            custom_cdxml.write_text(
                '<?xml version="1.0" encoding="UTF-8" ?>\n'
                '<CDXML BondLength="25.20" LabelFont="5" LabelSize="14.0" color="3" bgcolor="2" BoundingBox="0 0 400 300">\n'
                '<colortable><color r="1" g="1" b="1"/><color r="0" g="0" b="0"/></colortable>\n'
                '<fonttable><font id="5" charset="iso-8859-1" name="Helvetica"/></fonttable>\n'
                '<page id="1" BoundingBox="0 0 400 300" Width="400" Height="300">\n'
                '  <group id="2">\n'
                '    <fragment id="3">\n'
                '      <n id="10" p="100 100" Element="6"/>\n'
                '      <n id="11" p="125.2 100" Element="8"/>\n'
                '      <b id="20" B="10" E="11" Order="dative"/>\n'
                '    </fragment>\n'
                '    <fragment id="4">\n'
                '      <n id="30" p="200 100" Element="6"/>\n'
                '      <n id="31" p="225.2 100" Element="7"/>\n'
                '      <b id="40" B="30" E="31"/>\n'
                '    </fragment>\n'
                '  </group>\n'
                '</page>\n</CDXML>\n',
                encoding="utf-8",
            )
            g2_c = run_geometry_gate(custom_cdxml)
            self.assertTrue(g2_c["ok"], g2_c)
            v_c = cdxml_to_vector_doc(custom_cdxml)
            self.assertGreater(len(v_c.items), 0)
            vf_c = verify_file(custom_cdxml, "CN")
            self.assertTrue(vf_c["ok"], vf_c)
            self.assertEqual(vf_c["gate1"].get("matched_fragment_index"), 1)

            # P1-3: CJK & equilibrium arrow PNG render cleanly without error
            ir_c = ir_from_smiles("CCO")
            sc_cjk = assemble_scene([ir_c], intent=DisplayIntent.from_dict({
                "scene": {
                    "kind": "reaction",
                    "titles": ["底物 \u21cc 产物"],
                    "arrows": [{"reagent": "条件", "style": "equilibrium"}],
                }
            }))
            png_cjk = render_png(scene_to_vector_doc(sc_cjk), tdp / "cjk.png")
            with Image.open(png_cjk) as im:
                self.assertGreater(im.size[0], 100)

            # P1-7: Windows hook quoting preserves paths & missing executable returns ok=False (not FileNotFoundError)
            if os.name == "nt":
                toks = _split_hook_cmd(r'"C:\Program Files\App\conv.exe" -i "{in}" -o "{out}"')
                self.assertEqual(toks[0], r"C:\Program Files\App\conv.exe")
            with mock.patch.dict(os.environ, {"CHEMSMITH_CDX_CMD": "nonexistent_tool_xyz {in} {out}"}):
                hook_res = run_external_cdx(custom_cdxml)
                self.assertFalse(hook_res["ok"])
                self.assertIn("Failed to execute", hook_res["error"])

            with mock.patch.dict(os.environ, {"CHEMSMITH_EXACT_RENDER_CMD": "nonexistent_exact_xyz {in} {out}"}):
                prev_res = render_preview(sc_cjk, out_svg=tdp / "ex.svg", out_png=tdp / "ex.png", base_path=custom_cdxml, exact=True)
                self.assertTrue(any("Failed to execute" in w for w in prev_res["warnings"]))

    def test_audit_p2_examples_richtext_3h4_rect_abbreviations(self) -> None:
        # P2-1: examples/10_amino_migration_smiles.yml formula conservation
        from rdkit.Chem import rdMolDescriptors
        cfg10 = yaml.safe_load((ROOT / "examples" / "10_amino_migration_smiles.yml").read_text(encoding="utf-8"))
        formulas = [rdMolDescriptors.CalcMolFormula(ir_to_rdkit(ir_from_smiles(it["smiles"]))[0]) for it in cfg10["items"]]
        self.assertEqual(len(set(formulas)), 1, f"Atom mismatch in example 10: {formulas}")
        self.assertEqual(formulas[0], "C16H15N2O2S")
        counts10 = [verify_ir(ir_from_smiles(it["smiles"]))["identity"]["atom_counts"] for it in cfg10["items"]]
        self.assertEqual(counts10[0], counts10[1])
        self.assertEqual(counts10[1], counts10[2])

        # P2-2: rich_text chemical formulas & non-subscripted tokens & C1* asterisk boundary
        for form_s, exp_sub_digits in [
            ("K2CO3", ["2", "3"]),
            ("K3PO4", ["3", "4"]),
            ("B2pin2", ["2", "2"]),
            ("I2", ["2"]),
            ("Br2", ["2"]),
            ("C12H22O11", ["12", "22", "11"]),
            ("CH2Cl2", ["2", "2"]),
            ("(CHOAc)2CH2OAc", ["2", "2"]),
        ]:
            sp = parse_rich_text(form_s)
            subs = [x["text"] for x in sp if x["face"] & 32]
            self.assertEqual(subs, exp_sub_digits, f"{form_s} -> {sp}")

        for plain_s in ["sp2", "sp3", "SN1", "SN2", "pH7", "Cat1", "No1", "O5-lone-pair", "O4", "O2-Ac", "N1", "4C1"]:
            sp = parse_rich_text(plain_s)
            self.assertFalse(any(x["face"] & 32 for x in sp), f"{plain_s} wrongly subscripted: {sp}")

        sp_star = parse_rich_text("C1* to C2*")
        self.assertFalse(any(x["face"] & 2 for x in sp_star), f"Asterisks triggered italic: {sp_star}")
        self.assertFalse(any(x["face"] & 32 for x in sp_star), f"C1/C2 wrongly subscripted: {sp_star}")

        # P2-3: 3H4 chair_exo_lobes inverted conformation
        self.assertIn("C1", chair_exo_lobes("3H4", "default"))
        # 5C2 Kdo template alias
        self.assertEqual(get_pyranose_template("5C2").name, "chair_4C1")

        # P2-4: filled + dashed VRect
        with tempfile.TemporaryDirectory() as td:
            from chemsmith.canvas.vector_doc import VectorDoc
            v_rect = VectorDoc(width=120, height=80, items=(VRect(10, 10, 110, 70, fill="#EFF6FF", stroke="#1D4ED8", dash=(4.0, 3.0)),))
            out_r = render_png(v_rect, Path(td) / "dash_fill.png")
            self.assertTrue(out_r.is_file())

        # P2-5: 72+ abbreviations (dynamic registry) & pure-LF shell scripts
        reg = AbbreviationRegistry()
        self.assertGreaterEqual(len(reg.entries), 72)
        for req in ("Ac", "Bz", "Bn", "TBS", "PMB", "Boc", "Fmoc", "Tf", "TBDPS", "TMS"):
            self.assertIsNotNone(reg.get(req), f"Missing abbreviation {req}")
        for sh_name in ("install.sh", "uninstall.sh"):
            raw_b = (ROOT / sh_name).read_bytes()
            self.assertNotIn(b"\r\n", raw_b, f"{sh_name} has CRLF")

    def test_midterm_7_bugs_and_5_plus_batch2_primitives(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            tdp = Path(td)

            # Bug 1: Carbonyl C=O does not trigger false label_collision against nearby substituent
            ir_lactone = ir_from_smiles("O=C1O[C@H](CO)[C@@H](O)[C@H](O)[C@H]1O")
            res_lac = draw_from_ir(ir_lactone, tdp / "lactone.cdxml", emit_cdx=False, emit_png=True)
            self.assertTrue(res_lac["ok"], res_lac)

            # Bug 2: 3-membered spiro diazirine on chair C1 passes Gate 2 without chair_axial_angle_distorted
            ir_diaz = ir_from_smiles("OC[C@H]1O[C@@]2(N=N2)[C@H](O)[C@@H](O)[C@@H]1O")
            res_dz = draw_from_ir(ir_diaz, tdp / "diazirine.cdxml", emit_cdx=False, emit_png=True)
            self.assertTrue(res_dz["ok"], res_dz)

            # Bug 3: Quaternary C1(-CO2Me)(~OAc) wavy bond passes Gate 2 cleanly with 0 warnings on dn_lobes
            ir_quat = ir_from_smiles("CC(=O)O[C@]1(C(=O)OC)O[C@H](CO)[C@@H](O)[C@H](O)[C@H]1O")
            res_qw = draw_from_ir(
                ir_quat,
                tdp / "quat_wavy.cdxml",
                intent={"orientations": {"pyr_1": {"anomeric_bond_style": "wavy"}}},
                emit_cdx=False,
                emit_png=True,
            )
            self.assertTrue(res_qw["ok"], res_qw)
            self.assertFalse(any(w.get("code") == "chair_bond_angle_deviation" for w in res_qw["gate2"].get("warnings", [])))

            # Bug 4: Explicit H atom emits <t>H</t>
            ir_eh = ChemIR(
                atoms=[AtomIR("c1", "C"), AtomIR("h1", "H"), AtomIR("c2", "C")],
                bonds=[BondIR("b1", "c1", "h1"), BondIR("b2", "c1", "c2")],
            )
            verify_ir(ir_eh)
            xml_eh = scene_to_cdxml_text(assemble_scene([ir_eh]))
            self.assertIn(">H</s>", xml_eh)

            # Bug 5: {sym:->} maps to Symbol font 0xAE cleanly
            sp_arr = parse_rich_text("A {sym:->} B")
            self.assertTrue(any(s["font"] == 7 and s["text"] == "\xae" for s in sp_arr))

            # Bug 6: DoublePosition attribute & open sp2 vertex offset
            ir_diazo = ChemIR(
                atoms=[AtomIR("c1", "C"), AtomIR("c2", "C"), AtomIR("n1", "N")],
                bonds=[BondIR("b1", "c1", "c2"), BondIR("b2", "c2", "n1", order=2.0, double_position="Left")],
            )
            verify_ir(ir_diazo)
            xml_dz = scene_to_cdxml_text(assemble_scene([ir_diazo]))
            self.assertIn('DoublePosition="Left"', xml_dz)

            # Bug 7: emit_radical_electron_graphics=False suppresses Electron <graphic> while CDXML->VectorDoc renders VDot
            ir_rad = ir_from_smiles("C[CH2]")
            sc_rad = assemble_scene([ir_rad], intent=DisplayIntent.from_dict({"style_pack": "standard_acs"}))
            sc_rad.style["emit_radical_electron_graphics"] = False
            p_rad = write_cdxml(sc_rad, tdp / "no_el_gfx.cdxml")
            txt_rad = p_rad.read_text(encoding="utf-8")
            self.assertNotIn('SymbolType="Electron"', txt_rad)
            self.assertIn('Radical="Doublet"', txt_rad)
            vd_rad = cdxml_to_vector_doc(p_rad)
            self.assertTrue(any(isinstance(it, VDot) for it in vd_rad.items))

            # Midterm 5 primitives + Batch 2 face_toward:
            # 1) Bare pyranose chair oxocarbenium (Markov/Markush) with circled_charge on O5 + markush_pg="(OR)3" + slide_frame="ppt_16_9"
            # 2) Divergent y_fork with align="ring_center"
            ir_s = ChemIR(
                atoms=[
                    AtomIR("O5", "O", charge=1), AtomIR("C1", "C"), AtomIR("C2", "C"),
                    AtomIR("C3", "C"), AtomIR("C4", "C"), AtomIR("C5", "C"),
                    AtomIR("LG", "*", label="OMe"),
                ],
                bonds=[
                    BondIR("b1", "O5", "C1", order=2.0), BondIR("b2", "C1", "C2"), BondIR("b3", "C2", "C3"),
                    BondIR("b4", "C3", "C4"), BondIR("b5", "C4", "C5"), BondIR("b6", "C5", "O5"),
                    BondIR("b7", "C1", "LG"),
                ],
                motifs=[MotifTagIR(
                    "pyranose",
                    {"O5": "O5", "C1": "C1", "C2": "C2", "C3": "C3", "C4": "C4", "C5": "C5"},
                    params={"conformer": "4H3", "oxocarbenium": True},
                )],
            )
            verify_ir(ir_s)
            ir_b1 = ir_from_smiles("COC[C@H]1O[C@H](OC)[C@H](O)[C@@H](O)[C@@H]1O", prefix="b1")
            ir_b2 = ir_from_smiles("O=C1O[C@H](CO)[C@@H](O)[C@H](O)[C@H]1O", prefix="b2")
            res_div = draw_from_ir(
                [ir_s, ir_b1, ir_b2],
                tdp / "midterm_primitives.cdxml",
                intent={
                    "scene": {
                        "kind": "divergent",
                        "branch_style": "y_fork",
                        "align": "ring_center",
                        "slide_frame": "ppt_16_9",
                        "slide_header": {"title": "测试 {sym:->} 分叉"},
                        "stem": {"mol_indices": [0]},
                        "branches": [
                            {"mol_indices": [1], "reagent": "CH2Cl2", "condition": "O5-lone-pair"},
                            {"mol_indices": [2], "reagent": "K2CO3"},
                        ],
                    },
                    "annotations": [
                        {"kind": "markush_pg", "mol": 0, "label": "(OR)3", "bond": ["C4", "C3"]},
                        {"kind": "circled_charge", "mol": 0, "atom": "O5", "sign": "+"},
                    ],
                },
                emit_cdx=False,
                emit_png=True,
            )
            self.assertTrue(res_div["ok"], res_div)
            root_div = ET.fromstring((tdp / "midterm_primitives.cdxml").read_text(encoding="utf-8"))
            txt_div = (tdp / "midterm_primitives.cdxml").read_text(encoding="utf-8")
            self.assertIn('SymbolType="CirclePlus"', txt_div)
            self.assertIn('CrossingBonds="', txt_div)
            self.assertIn('RectangleType="Shadow"', txt_div)
            for t_el in root_div.findall("./page/t"):
                self.assertIn("CaptionJustification", t_el.attrib)

            # Horizontal arrows in y_fork
            arrows = root_div.findall("./page/arrow")
            self.assertGreaterEqual(len(arrows), 2)
            for a_el in arrows:
                ty0 = float(a_el.attrib["Tail3D"].split()[1])
                hy0 = float(a_el.attrib["Head3D"].split()[1])
                self.assertAlmostEqual(ty0, hy0, places=1)

            # Batch-2 face_toward orienting flexible ortho-Br benzamide sidechain toward C1
            ir_ft = ir_from_smiles("O[C@H]1O[C@H](CO)[C@@H](O)[C@H](O)[C@H]1NC(=O)c1ccccc1Br")
            asm_plain = assemble_molecule(ir_ft)
            asm_hint = assemble_molecule(ir_ft, intent=DisplayIntent.from_dict({"face_toward": [{"from": "Br", "to": "C1"}]}))
            br_id = next(a.id for a in ir_ft.atoms if a.element == "Br")
            from chemsmith.layout.scene_primitives import _find_atom_id
            c1_id = _find_atom_id(asm_hint, "C1")
            self.assertIsNotNone(c1_id)
            d_plain = ((asm_plain.nodes[br_id]["x"] - asm_plain.nodes[c1_id]["x"]) ** 2 + (asm_plain.nodes[br_id]["y"] - asm_plain.nodes[c1_id]["y"]) ** 2) ** 0.5
            d_hint = ((asm_hint.nodes[br_id]["x"] - asm_hint.nodes[c1_id]["x"]) ** 2 + (asm_hint.nodes[br_id]["y"] - asm_hint.nodes[c1_id]["y"]) ** 2) ** 0.5
            self.assertLessEqual(d_hint, d_plain + 1e-6)
            res_ft = draw_from_ir(ir_ft, tdp / "face_toward.cdxml", intent={"face_toward": [{"from": "Br", "to": "C1"}]}, emit_cdx=False, emit_png=True)
            self.assertTrue(res_ft["ok"], res_ft)

    def test_powershell_installer_stderr_safety_and_ascii(self) -> None:
        import subprocess
        for ps_name in ("install.ps1", "uninstall.ps1"):
            txt = (ROOT / ps_name).read_text(encoding="utf-8")
            txt.encode("ascii")  # pure ASCII check
            self.assertIn("PSNativeCommandUseErrorActionPreference = $false", txt)
        inst_txt = (ROOT / "install.ps1").read_text(encoding="utf-8")
        self.assertIn("function Invoke-Native", inst_txt)
        if os.name == "nt":
            # Verify Invoke-Native does NOT throw even when a native command writes stderr and returns non-zero under EAP=Stop
            probe_cmd = (
                "$ErrorActionPreference='Stop'; "
                "if(Get-Variable -Name PSNativeCommandUseErrorActionPreference -ErrorAction SilentlyContinue){$PSNativeCommandUseErrorActionPreference=$false}; "
                "function Invoke-Native { param([string]$Exe,[string[]]$ArgList,[switch]$Quiet) "
                "$prev=$ErrorActionPreference; $ErrorActionPreference='Continue'; "
                "try { if($Quiet){$null=& $Exe @ArgList 2>&1}else{& $Exe @ArgList}; $script:LastNativeExit=[int]$LASTEXITCODE } finally { $ErrorActionPreference=$prev } }; "
                "Invoke-Native -Exe 'python' -ArgList @('-c', 'import sys; sys.stderr.write(\"err\\n\"); raise SystemExit(1)') -Quiet; "
                "Write-Output \"EXIT=$script:LastNativeExit\""
            )
            proc = subprocess.run(["powershell", "-NoProfile", "-Command", probe_cmd], capture_output=True, text=True, check=False)
            self.assertEqual(proc.returncode, 0, proc.stderr)
            self.assertIn("EXIT=1", proc.stdout)

    def test_installer_v2_pip_helper_no_proxy_star_and_wall_timeout(self) -> None:
        import importlib.util
        import subprocess
        import urllib.request

        spec = importlib.util.spec_from_file_location("dsh_install_helper", str(HELPER_PATH))
        mod = importlib.util.module_from_spec(spec)
        assert spec and spec.loader
        spec.loader.exec_module(mod)

        # 1. Domestic mirror env sets NO_PROXY="*" / no_proxy="*" and strips proxy env vars
        with mock.patch.dict(os.environ, {"HTTP_PROXY": "http://127.0.0.1:7897", "HTTPS_PROXY": "http://127.0.0.1:7897", "ALL_PROXY": "socks5://127.0.0.1:7897"}):
            env_dom = mod._build_mirror_env(bypass_proxy=True)
            self.assertEqual(env_dom["NO_PROXY"], "*")
            self.assertEqual(env_dom["no_proxy"], "*")
            for k in ("HTTP_PROXY", "HTTPS_PROXY", "ALL_PROXY"):
                self.assertNotIn(k, env_dom)
            env_def = mod._build_mirror_env(bypass_proxy=False)
            self.assertEqual(env_def.get("HTTPS_PROXY"), "http://127.0.0.1:7897")

        # 2. Windows urllib proxy_bypass respects NO_PROXY="*"
        with mock.patch.dict(os.environ, {"NO_PROXY": "*", "no_proxy": "*"}):
            self.assertTrue(urllib.request.proxy_bypass("pypi.tuna.tsinghua.edu.cn"))

        # 3. Two-step args include setuptools in Step A, --no-deps & --no-build-isolation in Step B, and omit '--progress-bar off'
        deps_args, pkg_args = mod._build_pip_step_args(Path("python"), ROOT, mod._MIRRORS[0])
        self.assertIn("setuptools>=68.0", deps_args)
        self.assertIn("rdkit>=2023.9", deps_args)
        self.assertIn("--prefer-binary", deps_args)
        self.assertNotIn("--progress-bar", deps_args)
        self.assertIn("--no-deps", pkg_args)
        self.assertIn("--no-build-isolation", pkg_args)

        # 4. TimeoutExpired on mirror 1 cleanly falls back to mirror 2 and succeeds
        calls = []

        def fake_run(cmd, **kwargs):
            calls.append((cmd, kwargs))
            # Probe command -> non-zero so it tests mirrors
            if "-c" in cmd:
                return mock.MagicMock(returncode=1)
            # First mirror deps step raises TimeoutExpired
            if len([c for c, _ in calls if "pip" in c and "--prefer-binary" in c]) == 1:
                raise subprocess.TimeoutExpired(cmd, kwargs.get("timeout", 180))
            return mock.MagicMock(returncode=0)

        with mock.patch.object(mod, "_rank_mirrors", return_value=list(mod._MIRRORS)):
            with mock.patch.object(mod.subprocess, "run", side_effect=fake_run):
                rc = mod.pip_install(Path("python"), ROOT, wall_timeout=45)
        self.assertEqual(rc, 0)
        pip_deps_calls = [c for c, _ in calls if "pip" in c and "--prefer-binary" in c]
        self.assertEqual(len(pip_deps_calls), 2)

        # 5. Version tag present in install.ps1 & install.sh
        for name in ("install.ps1", "install.sh"):
            self.assertIn("# chemsmith-installer v2", (ROOT / name).read_text(encoding="utf-8"))



if __name__ == "__main__":
    unittest.main(verbosity=2)
