# Changelog

All notable changes to **ChemSmith** are documented in this file.

## [Unreleased]

### Added
- **Choice+Fill-in-the-Blank Flat MCP Parameters (`chem_draw`)**: Added top-level `title`, `subtitle`, `kind`, `style_pack`, `reactants`, `products`, `reagent`, `condition`, and `yield` parameters so conversational AI models can draw single molecules or multi-component reaction schemes without nesting `intent.scene`.
- **Strict MCP Parameter Validation**: Added close-match typo suggestions and explicit allowed-parameter error messages on `chem_draw` and `chem_verify` (`_check_unknown_mcp_params`).
- **Auto-Layout for `row` / `col` / `grid` Scenes**: `assemble_scene` now automatically builds child blocks from top-level `items`, `titles`, and `subtitles` when `children`/`blocks` are omitted.
- **Live MCP Stdio Handshake in `--selftest`**: `chemsmith mcp --selftest` now launches `python -m chemsmith mcp` over stdio and verifies real JSON-RPC `initialize` and `tools/list` responses (`mcp_ok: true`) alongside end-to-end `chem_catalog`, `chem_draw`, `chem_verify`, and `chem_read` checks.
- **Literature Figure Design Playbooks (`src/chemsmith/playbooks.py`, `chem_catalog`)**: Added structured top-journal (*JACS* / *Angew. Chem.* / *Nat. Chem.*) playbooks (`mechanism`, `control_experiments`, `condition_screening`, `substrate_scope`) exposed via `chem_catalog(section="playbooks", genre=...)` (with strict `chem_catalog` parameter validation and `selftest` coverage) and documented Fast-Lane vs Mentor Grill-Me routing in `SKILL.md` (zero interception on `chem_draw`).
- **Presentation & Stereochemical Controls**: Added `BondIR.display` (`wavy` / `wedge` / `hash` / `plain` / `bold`), `4H5` *endo*-glycal & `envelope_330` / `bicyclic_330` scaffolds, `align_common_core` across `reaction` and `catalytic_cycle`, uniform `equal_width` / `equal_height` card sizing, `slide_frame.title`, and `"retro"` / `"no_go"` arrow styles.
- **New Example (`examples/11_fe_cl_migration_cycle.yml`)**: Added visible-light Fe-catalyzed 1,2-Cl migration / diazidation catalytic cycle showcasing `align_common_core`, isolated `Fe(III)–N3` catalyst box, restrained `section_navy`/`fg` styling, and single-spot `highlight_peach` halo on the migrating `Cl` center.
- **Regression Suites**: Added `tests/test_developer_bug_report_regressions.py` and expanded `tests/test_audit_and_midterm_regressions.py` and `tests/test_unified_architecture.py`.

### Changed
- **Refreshed Catalytic Cycle Example**: Updated `examples/06_catalytic_cycle.{yml,cdxml,svg,png}` to use restrained *JACS* `section_navy`/`fg` styling and spot `highlight_peach` halo on the reactive anomeric C1 center.
- **Installer v2 (`install.ps1`, `install.sh`, `uninstall.ps1`, `scripts/dsh_install_helper.py`)**:
  - Added `1.5s` mirror latency probing (`tuna`, `aliyun`, `pypi`), `NO_PROXY="*"` / `no_proxy="*"` proxy-bypass for domestic mirrors (bypassing Windows system registry proxies), `--prefer-binary --timeout 20 --retries 1`, and a `180s` per-mirror wall-clock timeout before switching mirrors.
  - Pinned `mcp>=1.0.0,<2.0.0` in `pyproject.toml` (`[project.optional-dependencies] mcp` and `all`) and `scripts/dsh_install_helper.py`.
  - Updated `dsh-bundle/cordis.patch.yml` argument splitting to preserve quoted paths in `CHEMSMITH_MCP_ARGS`.
- **Documentation Sync**: Updated `README.md`, `README_EN.md`, `AI_SETUP.md`, and `SKILL.md` for Installer v2, flat MCP parameters, `68` built-in abbreviations, and `--selftest` stdio handshake verification.
- **Refreshed Examples**: Regenerated `examples/05_three_line_scope_balls.*` and `examples/07_condition_table.{cdxml,svg,png}`.

### Fixed
- **Sugar Branch Attachment & CDXML Roundtrip**: Fixed `_attach_smiles_branch_3d` stereochemistry/aromaticity/180-degree proper-rotation handling and `O`-prefixed substituent lookup in `src/chemsmith/core/sugar_truth.py`, along with `cdxml_reader.py` / `cdxml_writer.py`, `identity_gate.py`, `geometry_gate.py`, `mol_assembler.py`, `scene_primitives.py`, `vector_doc.py`, `pipeline.py`, `recipe.py`, and `render/external.py` edge cases.

## [0.1.0] - Initial Release
- Clean-room MIT conversational chemistry drawing engine exporting strict DTD `.cdxml`, `.svg`, and 2x-supersampled `.png` from unified `VectorDoc`.
- Built-in carbohydrate templates (`4C1`, `1C4`, half-chairs, Haworth, `[3.3.0]` envelopes), 68 expandable abbreviations, cyclic partial-bond transition states, dual-gate verification (Gate 1 + Gate 2), and DSH Plugin Marketplace support.
