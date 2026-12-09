"""Declarative scaffold template registry and carbohydrate/macrocycle geometry plugins."""

from .base import ExocyclicSite, LockedSubgraph, ScaffoldMatch, ScaffoldPlugin, ScaffoldRegistry
from .furanose_haworth import FuranoseHaworthPlugin
from .pyranose_chair import PyranoseChairPlugin
from .templates import RING_TEMPLATES, RingTemplate, get_pyranose_template, register_template


def default_scaffold_registry() -> ScaffoldRegistry:
    reg = ScaffoldRegistry()
    reg.register(PyranoseChairPlugin())
    reg.register(FuranoseHaworthPlugin())
    return reg


__all__ = [
    "ExocyclicSite",
    "LockedSubgraph",
    "ScaffoldMatch",
    "ScaffoldPlugin",
    "ScaffoldRegistry",
    "PyranoseChairPlugin",
    "FuranoseHaworthPlugin",
    "RingTemplate",
    "RING_TEMPLATES",
    "register_template",
    "get_pyranose_template",
    "default_scaffold_registry",
]
