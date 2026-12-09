"""Native CDXML Fragment (superatom) builder and SMARTS/graph folder."""

from .fragment_engine import (
    AbbreviationRegistry,
    FoldedSuperatom,
    FoldedResult,
    build_fragment_subgraph,
    compute_superatom_text_layout,
    fold_superatoms,
)

__all__ = [
    "AbbreviationRegistry",
    "FoldedSuperatom",
    "FoldedResult",
    "build_fragment_subgraph",
    "compute_superatom_text_layout",
    "fold_superatoms",
]
