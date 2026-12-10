# Contributing to ChemSmith

ChemSmith is organized into four clean, layered modules under `src/chemsmith/`:

1. **Declarative Scaffold Templates (`scaffolds/templates.py`)**:
   Canonical 2D ring coordinates, foreground/wedge bond hints, and conformer keys (`RingTemplate`) shared across 2D layout (`pyranose_chair.py`, `furanose_haworth.py`), 3D stereochemical lifting (`lift_3d`), and automated geometry validation (`gates/geometry_gate.py`).
2. **Composable Layout & Scene Graph (`layout/`)**:
   `models.py` (`AssembledMolecule`, `AssembledScene`), `mol_assembler.py`, `core_align.py` (`align_common_core`), `balls.py`, `scene_graph.py` (`Box`, `layout_row`, `layout_col`, `layout_grid`, `build_arrows`, `merge_boxes`), `scene_layout.py`, `scene_primitives.py`, and `energy.py`.
3. **Unified Intermediate Vector Canvas & Clean-Room Renderers (`canvas/`, `render/`, `io/`)**:
   `canvas/vector_doc.py` resolves all bonds, crossing gaps, atom labels, `OPG -> PGO` directional flips, stoichiometric subscripts, Greek Symbol runs, arrows, curved electron-pushing arcs, p-orbitals, brackets, shaded spheres, and layout frames once into `VectorDoc`, exporting to:
   - `io/cdxml_writer.py` (strict public CDXML DTD)
   - `render/svg_renderer.py` (pure Python stdlib XML SVG)
   - `render/png_renderer.py` (2x-supersampled Pillow PNG)
   - `render/external.py` (optional `CHEMSMITH_CDX_CMD` hook)
4. **Unified Frontends & Catalog (`pipeline.py`, `recipe.py`, `cli.py`, `mcp_server.py`, `playbooks.py`, `packs.py`, `dsh-bundle/`)**:
   Python API, YAML/JSON declarative recipe runner, CLI (`chemsmith`), top-journal literature figure design playbooks (`playbooks.py`), user/standard style & fragment pack loader (`packs.py`), and a 4-tool stdio MCP server (`chemsmith-mcp`).

## Adding a New Ring Template

1. Add a `RingTemplate` entry in `src/chemsmith/scaffolds/templates.py` (coordinates in bond-length units, y-down).
2. Register it in `RING_TEMPLATES` via `register_template(...)`.
3. Write a scaffold matcher/layout plugin implementing `ScaffoldPlugin` in `src/chemsmith/scaffolds/` and register it in `default_scaffold_registry()`.

## Adding Custom Style Packs or Superatom Abbreviations (No Core Edits Required)

Create `~/.chemsmith/packs/<pack_name>/pack.json`:

```json
{
  "name": "my-journal-pack",
  "enabled": true
}
```

Put style JSON presets under `styles/*.json` and superatom definitions under `fragments/*.json` inside that pack directory, or point `CHEMSMITH_PACKS_DIR` to your custom directory.

## Running Tests

```bash
python -X utf8 -m unittest discover -s tests -p "test_*.py" -v
```
