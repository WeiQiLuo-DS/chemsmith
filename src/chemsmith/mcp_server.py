"""Converged 4-tool stdio MCP server & synchronous dispatcher for ChemSmith."""

from __future__ import annotations

import asyncio
import json
import tempfile
from dataclasses import asdict
from pathlib import Path
from typing import Any, Dict, List, Optional

from .core.ir import ChemIR, DisplayIntent, ir_from_smiles, verify_ir
from .core.sugar_truth import compile_sugar_spec
from .io import read_cdxml
from .packs import load_packs
from .pipeline import draw_from_ir, preview_file, verify_file
from .recipe import render_recipe, resolve_item_ir
from .scaffolds import RING_TEMPLATES


_SCENE_CATALOG = [
    {"kind": "single", "description": "Single molecule with optional title/subtitle, card, highlights, and annotations"},
    {"kind": "reaction", "description": "Sequential reaction scheme with reagent/condition arrows, plus signs, top continuum, and tables"},
    {"kind": "divergent", "description": "One stem bifurcating into multiple reaction branches (fork or bracket)"},
    {"kind": "composite", "description": "Nested grid/row/col composite blocks with optional inter-block arrows and top banner"},
    {"kind": "row", "description": "Composable horizontal row of nested child scenes"},
    {"kind": "col", "description": "Composable vertical column of nested child scenes"},
    {"kind": "grid", "description": "Composable N-column grid with uniform or row_col cell sizing"},
    {"kind": "three_line_scope", "description": "Publication-grade 3-line substrate scope table"},
    {"kind": "condition_optimization", "description": "Reaction condition screening table with highlighted optimal row"},
    {"kind": "catalytic_cycle", "description": "Circular catalytic cycle with curved electron/turnover arcs and tangential I/O arrows"},
    {"kind": "panel_grid", "description": "Multi-panel divided frame layout with section banner title"},
    {"kind": "text_card", "description": "Rich-text methodology/rationale card with capsule header"},
]


def _json_safe(obj: Any) -> Any:
    if isinstance(obj, ChemIR):
        return asdict(obj)
    if isinstance(obj, list):
        return [_json_safe(x) for x in obj]
    if isinstance(obj, dict):
        return {k: _json_safe(v) for k, v in obj.items()}
    return obj


def dispatch_tool(name: str, arguments: Optional[Dict[str, Any]] = None) -> Dict[str, Any]:
    """Execute one ChemSmith MCP tool synchronously and return a JSON-serializable dict."""
    args = dict(arguments or {})

    if name == "chem_draw":
        if args.get("recipe") is not None:
            return render_recipe(
                args["recipe"],
                out_cdxml=args.get("out_cdxml"),
                emit_svg=args.get("emit_svg"),
                emit_png=args.get("emit_png"),
                emit_cdx=args.get("emit_cdx"),
                width_px=args.get("width_px"),
            )
        out_cdxml = args.get("out_cdxml")
        if not out_cdxml:
            raise ValueError("chem_draw requires 'out_cdxml' (or 'recipe' with an 'output' field).")
        if args.get("items"):
            irs = [resolve_item_ir(it) for it in args["items"]]
        else:
            irs = resolve_item_ir(args)
        intent = DisplayIntent.from_dict(args.get("intent"))
        return draw_from_ir(
            irs=irs,
            out_cdxml=out_cdxml,
            intent=intent,
            emit_svg=bool(args.get("emit_svg", True)),
            emit_png=bool(args.get("emit_png", True)),
            emit_cdx=bool(args.get("emit_cdx", False)),
            width_px=args.get("width_px"),
        )

    if name == "chem_verify":
        if args.get("cdxml_path"):
            res = verify_file(
                args["cdxml_path"],
                expected_smiles=args.get("expected_smiles"),
                expected_sugar_spec=args.get("expected_sugar_spec"),
                expected_ir=args.get("expected_ir"),
                expected_inchikey=args.get("expected_inchikey"),
            )
            if args.get("emit_preview"):
                res["preview"] = preview_file(args["cdxml_path"])
            return res
        ir = resolve_item_ir(args)
        rep = verify_ir(ir)
        return {
            "ok": bool(rep.get("ok")),
            "verify": rep,
            "identity": dict(ir.identity),
            "ir": asdict(ir),
        }

    if name == "chem_read":
        p = Path(args["cdxml_path"])
        return _json_safe(read_cdxml(p))

    if name == "chem_catalog":
        sec = str(args.get("section", "all")).lower()
        bundle = load_packs(include_user_packs=bool(args.get("include_user_packs", True)))
        out: Dict[str, Any] = {"ok": True}
        if sec in ("all", "packs"):
            out["loaded_packs"] = list(bundle.loaded_packs)
        if sec in ("all", "styles"):
            out["styles"] = {
                k: {
                    "name": v.get("name", k),
                    "description": v.get("description", ""),
                    "bond_length": v.get("bond_length"),
                    "label_size": v.get("label_size"),
                }
                for k, v in bundle.styles.items()
            }
        if sec in ("all", "abbreviations"):
            out["abbreviations"] = [
                {
                    "label": a["label"],
                    "category": a.get("category", "substituent"),
                    "priority": a.get("priority", 50),
                }
                for a in bundle.abbreviations
            ]
        if sec in ("all", "templates"):
            out["templates"] = {
                name_t: {
                    "ring_size": tpl.ring_size,
                    "notes": tpl.notes,
                }
                for name_t, tpl in RING_TEMPLATES.items()
            }
        if sec in ("all", "scenes"):
            out["scenes"] = _SCENE_CATALOG
        return out

    raise ValueError(f"Unknown ChemSmith MCP tool: {name!r}")


def selftest() -> Dict[str, Any]:
    """Verify all 4 converged MCP tools end-to-end inside a temporary directory."""
    with tempfile.TemporaryDirectory(prefix="chemsmith_mcp_test_") as tmp:
        cdxml_p = Path(tmp) / "selftest_glc.cdxml"
        cat_res = dispatch_tool("chem_catalog", {"section": "all"})
        draw_res = dispatch_tool(
            "chem_draw",
            {
                "sugar_spec": {
                    "sugar": "alpha-D-Glcp",
                    "subs": {"C1": "OMe", "C2": "OBn", "C3": "OBn", "C4": "OBn", "C6": "OBn"},
                },
                "out_cdxml": str(cdxml_p),
                "emit_svg": True,
                "emit_png": True,
            },
        )
        ver_res = dispatch_tool(
            "chem_verify",
            {
                "cdxml_path": str(cdxml_p),
                "expected_sugar_spec": {
                    "sugar": "alpha-D-Glcp",
                    "subs": {"C1": "OMe", "C2": "OBn", "C3": "OBn", "C4": "OBn", "C6": "OBn"},
                },
            },
        )
        read_res = dispatch_tool("chem_read", {"cdxml_path": str(cdxml_p)})
        return {
            "ok": bool(cat_res.get("ok") and draw_res.get("ok") and ver_res.get("ok") and read_res.get("ok")),
            "catalog_styles": sorted((cat_res.get("styles") or {}).keys()),
            "draw_ok": draw_res.get("ok"),
            "verify_ok": ver_res.get("ok"),
            "read_mol_count": len(read_res.get("molecules", [])),
        }


def create_server():
    from mcp.server import Server
    from mcp.types import TextContent, Tool

    tool_defs: List[Tool] = [
        Tool(
            name="chem_draw",
            description=(
                "Draw SMILES, sugar_spec, ChemIR(s), or a declarative YAML/JSON recipe into strict CDXML, SVG, and PNG, "
                "running chemical identity (Gate 1) and geometry/hygiene (Gate 2) checks."
            ),
            inputSchema={
                "type": "object",
                "properties": {
                    "recipe": {"type": ["object", "string"], "description": "Recipe dict, YAML/JSON string, or file path"},
                    "out_cdxml": {"type": "string", "description": "Output .cdxml path"},
                    "smiles": {"type": "string"},
                    "sugar_spec": {"type": "object"},
                    "ir": {"type": "object"},
                    "items": {"type": "array", "items": {"type": "object"}},
                    "intent": {"type": "object"},
                    "emit_svg": {"type": "boolean", "default": True},
                    "emit_png": {"type": "boolean", "default": True},
                    "emit_cdx": {"type": "boolean", "default": False},
                    "width_px": {"type": "integer"},
                },
            },
        ),
        Tool(
            name="chem_verify",
            description="Verify a CDXML file (Gate 2 + optional Gate 1) or verify a SMILES / sugar_spec before drawing.",
            inputSchema={
                "type": "object",
                "properties": {
                    "cdxml_path": {"type": "string"},
                    "expected_smiles": {"type": "string"},
                    "expected_sugar_spec": {"type": "object"},
                    "expected_inchikey": {"type": "string"},
                    "smiles": {"type": "string"},
                    "sugar_spec": {"type": "object"},
                    "emit_preview": {"type": "boolean", "default": False},
                },
            },
        ),
        Tool(
            name="chem_read",
            description="Read a CDXML file back into verified ChemIR, SMILES, formula, InChIKey, and fragment labels.",
            inputSchema={
                "type": "object",
                "properties": {
                    "cdxml_path": {"type": "string"},
                },
                "required": ["cdxml_path"],
            },
        ),
        Tool(
            name="chem_catalog",
            description="List available ChemSmith styles, ring templates, superatom abbreviations, scene layouts, and packs.",
            inputSchema={
                "type": "object",
                "properties": {
                    "section": {
                        "type": "string",
                        "enum": ["all", "styles", "abbreviations", "templates", "scenes", "packs"],
                        "default": "all",
                    },
                    "include_user_packs": {"type": "boolean", "default": True},
                },
            },
        ),
    ]

    server = Server("chemsmith")

    @server.list_tools()
    async def list_tools() -> List[Tool]:
        return tool_defs

    @server.call_tool()
    async def call_tool(name: str, arguments: Dict[str, Any]) -> List[TextContent]:
        res = dispatch_tool(name, arguments)
        return [TextContent(type="text", text=json.dumps(res, ensure_ascii=False))]

    return server


async def _main_async() -> None:
    from mcp.server.stdio import stdio_server

    server = create_server()
    async with stdio_server() as (read_stream, write_stream):
        await server.run(read_stream, write_stream, server.create_initialization_options())


def main() -> None:
    asyncio.run(_main_async())


if __name__ == "__main__":
    main()
