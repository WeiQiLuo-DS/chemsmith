# ChemSmith — Clean-Room Conversational Chemistry Drawing Engine

[中文零基础主说明 (README.md)](README.md) · [AI Auto-Setup Instructions (AI_SETUP.md)](AI_SETUP.md) · [Beginner Guide ZH (docs/BEGINNER_GUIDE_ZH.md)](docs/BEGINNER_GUIDE_ZH.md) · [Agent Skill (SKILL.md)](SKILL.md) · [Changelog (CHANGELOG.md)](CHANGELOG.md)

> [!IMPORTANT]
> **Desktop AI Plugin (Not a Mobile/Web Chat App):** ChemSmith runs locally on your computer inside desktop AI workbenches (**DeepSeek Harness / DSH**, **Claude Code**, **Cursor**, **Windsurf**, **Codex**, or **Antigravity**). Mobile chat apps and browser web chats cannot install plugins or write editable `.cdxml` files to disk. Open [https://github.com/WeiQiLuo-DS/chemsmith](https://github.com/WeiQiLuo-DS/chemsmith) inside your desktop AI client and paste the link to let your AI install and walk you through everything.

> 💡 **For Desktop AI Assistants (DSH / Cursor / Claude Code / Codex / Antigravity):** See [`AI_SETUP.md`](AI_SETUP.md) for setup and [`SKILL.md`](SKILL.md) for figure generation guidelines. Mobile/web chat sessions without local shell/file access cannot install plugins directly.

**ChemSmith** is a free, MIT-licensed, clean-room chemistry diagramming engine that runs **100% locally** on your machine (no external drawing server, no ChemDraw installation required to export `.png`/`.svg`, and full native `.cdxml` export for optional manual editing in ChemDraw):
- **Native editable `.cdxml` files** that open cleanly in ChemDraw;
- **Crisp `.svg` vector graphics and 2x-supersampled `.png` previews** rendered from one unified `VectorDoc` intermediate representation using Python stdlib SVG + Pillow.

Supports carbohydrate chair/Haworth scaffolds (including bis-cis-1,3-dioxolane `4C1` chairs), SNFG monosaccharide symbols, orbital/curved electron-pushing arrows, dual-color mechanism cards, multi-line scope layouts, catalytic cycles, condition optimization tables, Markush brackets, **halogen migration (`[C···Br···C]‡`)**, **amino migration / Smiles rearrangement (`[C···N···C]‡`)** partial-bond cyclic transition states, **72 built-in protecting-group/reagent abbreviations** (including `OTIPS`, `OTES`, `TIPS`, `TES`), and `standard_acs` / `rsc` / `angew` journal presets.

---

## Gallery (All Rendered Directly by ChemSmith)

<table>
  <tr>
    <td align="center" width="50%">
      <img src="examples/01_glucopyranose_chair.png" alt="alpha-D-glucopyranose chair" width="100%"/><br/>
      <b>01 · α-D-Glucopyranose Chair</b>
    </td>
    <td align="center" width="50%">
      <img src="examples/02_lewis_x_trisaccharide.png" alt="Lewis X trisaccharide" width="100%"/><br/>
      <b>02 · Lewis X Trisaccharide</b>
    </td>
  </tr>
  <tr>
    <td align="center" width="50%">
      <img src="examples/03_bicyclic_330_orbital.png" alt="Bicyclic [3.3.0] orbital and curved arrows" width="100%"/><br/>
      <b>03 · Bicyclic [3.3.0] Orbital &amp; Attack Arrows</b>
    </td>
    <td align="center" width="50%">
      <img src="examples/04_orthoester_oxocarbenium_eq.png" alt="1,2-orthoester oxocarbenium equilibrium" width="100%"/><br/>
      <b>04 · 1,2-Orthoester ⇌ Oxocarbenium Card</b>
    </td>
  </tr>
  <tr>
    <td align="center" width="50%">
      <img src="examples/05_three_line_scope_balls.png" alt="Three-line scope with SNFG balls" width="100%"/><br/>
      <b>05 · 3-Line Scope with SNFG Monosaccharide Balls</b>
    </td>
    <td align="center" width="50%">
      <img src="examples/06_catalytic_cycle.png" alt="Catalytic cycle" width="100%"/><br/>
      <b>06 · Catalytic Cycle</b>
    </td>
  </tr>
  <tr>
    <td align="center" width="50%">
      <img src="examples/07_condition_table.png" alt="Condition optimization table" width="100%"/><br/>
      <b>07 · Condition Optimization Table</b>
    </td>
    <td align="center" width="50%">
      <img src="examples/08_markush_pon_divergent.png" alt="Markush bracket and divergent scheme" width="100%"/><br/>
      <b>08 · Markush (PO)n Bracket &amp; Divergent Route</b>
    </td>
  </tr>
  <tr>
    <td align="center" width="50%">
      <img src="examples/09_halogen_migration.png" alt="1,4-Br halogen migration" width="100%"/><br/>
      <b>09 · Halogen Migration (1,4-Br Partial-Bond TS)</b>
    </td>
    <td align="center" width="50%">
      <img src="examples/10_amino_migration_smiles.png" alt="Amino migration Smiles rearrangement" width="100%"/><br/>
      <b>10 · Amino Migration (Smiles Rearrangement TS)</b>
    </td>
  </tr>
  <tr>
    <td align="center" width="50%">
      <img src="examples/11_fe_cl_migration_cycle.png" alt="Visible-light Fe-catalyzed 1,2-Cl migration cycle" width="100%"/><br/>
      <b>11 · Fe-Catalyzed 1,2-Cl Migration / Diazidation Cycle</b>
    </td>
    <td align="center" width="50%">
      <sub>Query `chem_catalog(section="playbooks")` for JACS / Angew. Chem. design playbooks across `mechanism`, `control_experiments`, `condition_screening`, and `substrate_scope`.</sub>
    </td>
  </tr>
</table>

---

## Quickstart

### 1. One-Click Install via DSH Plugin Marketplace (Recommended)

In **DeepSeek Harness (DSH) → Settings → Plugin Marketplace**, search **`chemsmith`** and click **Install**. Confirm the one-time setup script ([`install.ps1`](install.ps1) on Windows, [`install.sh`](install.sh) on macOS/Linux — installer v2), which:
1. Finds Python 3.10+ (reusing DSH Desktop's bundled Python runtime automatically if no system Python is installed) and creates an isolated venv at `~/.dsh/chemsmith/venv`.
2. Installs `chemsmith[all]` (`rdkit`, `PyYAML`, `Pillow`, `mcp>=1.0.0,<2.0.0`) using a 1.5 s mirror latency probe, `NO_PROXY="*"` direct bypass for domestic mirrors (tuna/aliyun), and a 180 s wall-clock timeout fallback across mirrors.
3. Copies [`SKILL.md`](SKILL.md) to `~/.dsh/skills/chemsmith/` and example recipes to `~/.dsh/chemsmith/examples/`.
4. Registers the `chemsmith` MCP server cleanly inside your DSH profile `cordis.patch.yml` and runs `packs` + `mcp --selftest` (including a live stdio JSON-RPC `initialize` + `tools/list` handshake).

Restart DSH Desktop once after installation. To uninstall cleanly anytime, run `~/.dsh/chemsmith/uninstall.ps1` (Windows) or `bash ~/.dsh/chemsmith/uninstall.sh` (macOS/Linux).

### 2. Manual / Developer Install

Requires **Python 3.10+**. Installing `.[all]` pulls in `rdkit`, `PyYAML`, `Pillow`, and `mcp`.

```bash
git clone https://github.com/WeiQiLuo-DS/chemsmith.git
cd chemsmith
pip install -e ".[all]"
```

Verify installation:

```bash
python -X utf8 -m chemsmith packs
python -X utf8 -m chemsmith mcp --selftest
python -X utf8 -m unittest discover -s tests -p "test_*.py" -v
```

### 3. DeepSeek Harness (DSH) Plugin Bundle or Generic MCP

- **DSH Plugin Bundle** ([`dsh-bundle/README.md`](dsh-bundle/README.md)):
  ```bash
  dsh plugin add "github:WeiQiLuo-DS/chemsmith#path:dsh-bundle"
  # or from a local clone:
  dsh plugin add "./dsh-bundle"
  ```
  If `pip install -e ".[all]"` was run inside an isolated virtual environment, `chemsmith-mcp` is not on your global `PATH`; set `CHEMSMITH_MCP_COMMAND` (e.g. `<venv>/Scripts/python.exe` on Windows or `<venv>/bin/python` on macOS/Linux) and `CHEMSMITH_MCP_ARGS="-X utf8 -m chemsmith mcp"` before starting/restarting DSH.

- **Generic MCP Client (`claude`, `cursor`, `codex`, `antigravity`)**:
  ```json
  {
    "mcpServers": {
      "chemsmith": {
        "command": "<VENV_PYTHON_PATH>",
        "args": ["-X", "utf8", "-m", "chemsmith", "mcp"],
        "env": {
          "PYTHONPATH": "/path/to/chemsmith/src"
        }
      }
    }
  }
  ```

### 3. CLI & Python API

`chemsmith render` writes `.cdxml`, `.svg`, and `.png` by default (pass `--no-svg` / `--no-png` to suppress either).

```bash
python -X utf8 -m chemsmith packs
python -X utf8 -m chemsmith render examples/09_halogen_migration.yml -o out/09.cdxml
python -X utf8 -m chemsmith verify out/09.cdxml
python -X utf8 -m chemsmith preview out/09.cdxml --png out/09_preview.png
```

```python
from chemsmith.recipe import render_recipe

result = render_recipe(recipe_dict, out_cdxml="out/scheme.cdxml", emit_svg=True, emit_png=True)
assert result["ok"]
```

### 4. MCP Tools

- `chem_draw`: Render a recipe (YAML/JSON dict), SMILES, sugar spec, or flat choice+fill-in-the-blank parameters (`title`, `subtitle`, `kind`, `style_pack`, `reactants`, `products`, `reagent`, `condition`, `yield`) into `.cdxml`, `.svg`, `.png` (and optional `.cdx` when `CHEMSMITH_CDX_CMD` is configured) with dual-gate verification, strict unknown-parameter typo hints, and automatic `row` / `col` / `grid` layout for `items`.
- `chem_verify`: Validate an existing `.cdxml` file against Gate 1 (DTD schema/attributes) and Gate 2 (geometry/collision/bond-length checks), with optional preview emission and strict parameter validation.
- `chem_read`: Parse an existing `.cdxml` file into structured molecules and text elements for inspection or restyling.
- `chem_catalog`: List installed style presets, ring templates (`4H5` *endo*-glycal, `envelope_330` / `bicyclic_330`, etc.), 12 scene kinds, all 72 built-in abbreviations, and **literature figure design `playbooks`** (`section="playbooks"`, `genre="mechanism"|"control_experiments"|"condition_screening"|"substrate_scope"`) supporting Fast-Lane vs Mentor Grill-Me coaching.

---

## Architecture & Clean-Room Boundaries

1. **Core (`chemsmith.core`)**: Style presets (`standard_acs`, `rsc`, `angew`), layout geometry constants, sugar branch attachment/conformer builder, and dual validation gates.
2. **Scaffolds & Scene Layout (`chemsmith.scaffolds`, `chemsmith.layout`)**: RDKit/CoordGen conformer generation, 72-abbreviation expansion, `partial`/`hbond` cyclic transition-state dashed bonds, `BondIR.display` (`wavy`/`wedge`/`hash`/`plain`/`bold`), collision-free `SceneGraph` (with `row`/`col`/`grid` auto-layout, subblock-level `orientations` & sequential `fur_1`/`fur_2`/`pyr_1` cross-molecule mapping, `align_common_core`, `equal_width`/`equal_height`, `slide_frame.title`, `"retro"` and `"no_go"` arrows), SNFG symbol placement, and electron-pushing curved arrows.
3. **Unified Canvas (`chemsmith.canvas`)**: Single `VectorDoc` intermediate representation emitting both stdlib `.svg` and Pillow 2x-supersampled `.png` (directional bond trimming eliminates white halo artifacts over colored cards).
4. **Strict CDXML I/O (`chemsmith.io`)**: Strict DTD-compliant `.cdxml` writer/reader with zero proprietary binaries or reverse-engineered dependencies. Optional `.cdx` export uses user-configured external command `CHEMSMITH_CDX_CMD`.

---

## License & Disclaimer

- Released under the **MIT License** ([LICENSE](LICENSE)).
- ChemDraw® is a registered trademark of Revvity Signals Software, Inc. ChemSmith is an independent open-source project and is not affiliated with Revvity; it only reads and writes the documented plain-text `.cdxml` exchange format.
