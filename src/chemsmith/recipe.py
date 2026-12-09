"""Unified declarative YAML / JSON recipe loader & renderer shared by CLI and MCP."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any, Dict, List, Optional, Union

from .core.ir import ChemIR, DisplayIntent, ir_from_smiles
from .core.sugar_truth import compile_sugar_spec
from .pipeline import draw_from_ir, ir_from_dict


_INTENT_KEYS = (
    "style_pack",
    "abbreviate",
    "balls",
    "orientations",
    "layout_policy",
    "highlights",
    "annotations",
    "scene",
)


def resolve_item_ir(spec: Union[Dict[str, Any], ChemIR]) -> ChemIR:
    """Resolve one molecule item dict (smiles / sugar_spec / ir) into ChemIR."""
    if isinstance(spec, ChemIR):
        return spec
    if "ir" in spec and spec["ir"] is not None:
        raw = spec["ir"]
        return raw if isinstance(raw, ChemIR) else ir_from_dict(raw)
    if "sugar_spec" in spec and spec["sugar_spec"] is not None:
        return compile_sugar_spec(spec["sugar_spec"])
    if "smiles" in spec and spec["smiles"]:
        return ir_from_smiles(str(spec["smiles"]))
    raise ValueError("Item must specify one of 'smiles', 'sugar_spec', or 'ir'.")


def _parse_text_payload(raw_text: str) -> Dict[str, Any]:
    stripped = raw_text.lstrip()
    if stripped.startswith("{"):
        data = json.loads(raw_text)
    else:
        try:
            import yaml
        except ImportError as exc:
            raise ImportError("PyYAML is required for YAML recipes. Install with: pip install 'chemsmith[yaml]'") from exc
        data = yaml.safe_load(raw_text)
    if not isinstance(data, dict):
        raise ValueError("Recipe root must be a YAML/JSON mapping.")
    return data


def load_recipe(source: Union[str, Path, Dict[str, Any]]) -> Dict[str, Any]:
    """Load a recipe from a dict, YAML/JSON file path, or inline YAML/JSON string."""
    if isinstance(source, dict):
        return dict(source)
    if isinstance(source, Path):
        data = _parse_text_payload(source.read_text(encoding="utf-8"))
        data.setdefault("_base_dir", str(source.resolve().parent))
        return data
    if isinstance(source, str):
        p = Path(source)
        if "\n" not in source and p.is_file():
            data = _parse_text_payload(p.read_text(encoding="utf-8"))
            data.setdefault("_base_dir", str(p.resolve().parent))
            return data
        return _parse_text_payload(source)
    raise TypeError(f"Unsupported recipe source type: {type(source).__name__}")


def _extract_intent_dict(data: Dict[str, Any]) -> Dict[str, Any]:
    base = dict(data.get("intent") or {})
    for k in _INTENT_KEYS:
        if k in data and k not in base:
            base[k] = data[k]
    return base


def _resolve_output_path(
    data: Dict[str, Any],
    out_cdxml: Optional[Union[str, Path]],
    source_path: Optional[Path] = None,
) -> Path:
    if out_cdxml is not None:
        p = Path(out_cdxml)
    else:
        raw_out = data.get("output") or data.get("out_cdxml")
        if not raw_out:
            raise ValueError("Output CDXML path must be provided via argument or recipe 'output' field.")
        p = Path(str(raw_out))
        if not p.is_absolute() and data.get("_base_dir"):
            p = Path(data["_base_dir"]) / p
    if source_path is not None and p.resolve() == source_path.resolve():
        raise ValueError(f"Refusing to overwrite input recipe file: {p}")
    return p


def render_recipe(
    recipe: Union[str, Path, Dict[str, Any]],
    out_cdxml: Optional[Union[str, Path]] = None,
    *,
    emit_svg: Optional[bool] = None,
    emit_png: Optional[bool] = None,
    emit_cdx: Optional[bool] = None,
    width_px: Optional[int] = None,
) -> Dict[str, Any]:
    """Compile and render a declarative YAML/JSON recipe into CDXML, SVG, and PNG."""
    source_p = Path(recipe) if isinstance(recipe, (str, Path)) and "\n" not in str(recipe) and Path(recipe).is_file() else None
    data = load_recipe(recipe)
    target_out = _resolve_output_path(data, out_cdxml, source_path=source_p)

    raw_items = data.get("items")
    if isinstance(raw_items, list) and raw_items:
        irs: List[ChemIR] = [resolve_item_ir(it) for it in raw_items]
    else:
        irs = [resolve_item_ir(data)]

    intent = DisplayIntent.from_dict(_extract_intent_dict(data))
    svg_flag = bool(data.get("emit_svg", True)) if emit_svg is None else bool(emit_svg)
    png_flag = bool(data.get("emit_png", True)) if emit_png is None else bool(emit_png)
    cdx_flag = bool(data.get("emit_cdx", False)) if emit_cdx is None else bool(emit_cdx)

    return draw_from_ir(
        irs=irs,
        out_cdxml=target_out,
        intent=intent,
        emit_svg=svg_flag,
        emit_png=png_flag,
        emit_cdx=cdx_flag,
        width_px=width_px if width_px is not None else data.get("width_px"),
    )
