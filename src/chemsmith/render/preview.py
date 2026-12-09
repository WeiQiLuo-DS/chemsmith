"""High-level SVG and PNG preview renderer over VectorDoc."""

from __future__ import annotations

from pathlib import Path
from typing import Any, Dict, Optional, Union

from ..canvas.vector_doc import cdxml_to_vector_doc, scene_to_vector_doc
from ..layout.models import AssembledScene
from .external import run_external_exact_render
from .png_renderer import render_png
from .svg_renderer import render_svg


def render_preview(
    source: Union[AssembledScene, str, Path],
    out_svg: Optional[Union[str, Path]] = None,
    out_png: Optional[Union[str, Path]] = None,
    *,
    base_path: Optional[Union[str, Path]] = None,
    emit_svg: bool = True,
    emit_png: bool = True,
    width_px: Optional[int] = None,
    exact: bool = False,
) -> Dict[str, Any]:
    """Render SVG and/or PNG preview from an AssembledScene or CDXML path."""
    if isinstance(source, AssembledScene):
        vdoc = scene_to_vector_doc(source)
        anchor = Path(base_path) if base_path is not None else Path("output.cdxml")
    else:
        anchor = Path(source)
        vdoc = cdxml_to_vector_doc(anchor)

    svg_path: Optional[Path] = None
    png_path: Optional[Path] = None
    warnings: list[str] = []

    if emit_svg:
        dst_svg = Path(out_svg) if out_svg is not None else anchor.with_suffix(".svg")
        svg_path = render_svg(vdoc, dst_svg)

    if emit_png:
        dst_png = Path(out_png) if out_png is not None else anchor.with_suffix(".png")
        if exact and not isinstance(source, AssembledScene):
            ext_res = run_external_exact_render(anchor, dst_png)
            if ext_res.get("ok"):
                png_path = Path(ext_res["path"])
            else:
                warnings.append(str(ext_res.get("error", "")))
        if png_path is None:
            try:
                png_path = render_png(vdoc, dst_png, width_px=width_px)
            except ImportError as exc:
                warnings.append(str(exc))

    return {
        "ok": (svg_path is not None or not emit_svg) and (png_path is not None or not emit_png or bool(warnings)),
        "svg": str(svg_path) if svg_path else None,
        "png": str(png_path) if png_path else None,
        "width": round(vdoc.width, 2),
        "height": round(vdoc.height, 2),
        "warnings": warnings,
    }
