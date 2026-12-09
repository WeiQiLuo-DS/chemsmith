"""Repository hygiene & CDXML compliance audit for clean-room MIT distribution."""

from __future__ import annotations

import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]

# Construct private/legacy tokens via concatenation so this test never triggers on its own source.
_FORBIDDEN_STRINGS = [
    "360Move" + "Data",
    "Users/" + "hp",
    "Users\\" + "hp",
    "default-" + "workspace",
    "midterm_" + "report",
    "沙箱" + "工作区",
    "LWQ-" + "3-",
    "cao" + "-",
    "chemdraw-" + "plugin",
    "cdxml_" + "preview",
    "emf_" + "replay",
    "chemdraw_render" + "_core",
    "pyc" + "dxml",
    "chem_engine" + "_v2",
    "chem" + "loom",
    "Chem" + "Loom",
    "CHEM" + "LOOM",
]

_TEXT_EXTS = {".py", ".yml", ".yaml", ".json", ".md", ".toml", ".txt"}


class TestRepoHygiene(unittest.TestCase):
    def test_zero_private_or_legacy_references(self) -> None:
        hits = []
        for path in sorted(ROOT.rglob("*")):
            if not path.is_file():
                continue
            rel = path.relative_to(ROOT)
            rel_s = rel.as_posix()
            if any(part in ("__pycache__", "_out", ".git", "dist", "build", ".venv", "venv", "node_modules") for part in rel.parts):
                continue
            if path.suffix.lower() not in _TEXT_EXTS:
                continue
            txt = path.read_text(encoding="utf-8", errors="ignore")
            for tok in _FORBIDDEN_STRINGS:
                if tok in txt:
                    hits.append((rel_s, tok))
        self.assertEqual(hits, [], f"Forbidden hygiene tokens found: {hits}")

    def test_zero_non_dtd_generic_name_in_src(self) -> None:
        bad_attr = "Generic" + "Name="
        hits = []
        for py in sorted((ROOT / "src").rglob("*.py")):
            txt = py.read_text(encoding="utf-8")
            if bad_attr in txt:
                hits.append(py.relative_to(ROOT).as_posix())
        self.assertEqual(hits, [], f"Non-DTD GenericName= found in src: {hits}")

    def test_cdxml_outputs_zero_generic_name_and_zero_unicode_greek(self) -> None:
        bad_attr = "Generic" + "Name="
        cdxmls = list((ROOT / "examples").glob("*.cdxml"))
        out_dir = ROOT / "tests" / "_out"
        if out_dir.is_dir():
            cdxmls.extend(sorted(out_dir.glob("*.cdxml")))
        self.assertGreaterEqual(len(cdxmls), 8, "Expected emitted CDXML files in examples/")

        for fp in cdxmls:
            txt = fp.read_text(encoding="utf-8")
            self.assertNotIn(bad_attr, txt, f"{fp.name} contains {bad_attr}")
            self.assertIn("Width=", txt, f"{fp.name} missing <page Width=...>")
            self.assertIn("Height=", txt, f"{fp.name} missing <page Height=...>")
            for ch in txt:
                self.assertFalse(0x0370 <= ord(ch) <= 0x03FF, f"{fp.name} leaked raw Unicode Greek {ch!r}")


if __name__ == "__main__":
    unittest.main(verbosity=2)
