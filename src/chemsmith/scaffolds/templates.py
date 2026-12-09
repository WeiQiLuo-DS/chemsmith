"""Unified declarative ring projection templates shared across layout, 3D lift, and geometry validation."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, Tuple


@dataclass(frozen=True)
class RingTemplate:
    """Declarative 2D ring projection template in BondLength units (y-down)."""

    name: str
    ring_size: int
    role_order: Tuple[str, ...]
    coords: Dict[str, Tuple[float, float]]
    bold_edges: Tuple[Tuple[str, str], ...] = ()
    wedge_edges: Tuple[Tuple[str, str], ...] = ()
    notes: str = ""

    @property
    def vertices(self) -> Tuple[Tuple[float, float], ...]:
        return tuple(self.coords[r] for r in self.role_order)


def _xflip_coords(coords: Dict[str, Tuple[float, float]]) -> Dict[str, Tuple[float, float]]:
    return {k: (x, -y) for k, (x, y) in coords.items()}


_CHAIR_4C1_COORDS: Dict[str, Tuple[float, float]] = {
    "C4": (-1.2145, -0.4688),
    "C3": (-0.7145, +0.4688),
    "C2": (+0.2530, +0.2153),
    "C1": (+1.2145, +0.4688),
    "O5": (+0.7145, -0.4688),
    "C5": (-0.2530, -0.2153),
}

_CHAIR_1C4_COORDS: Dict[str, Tuple[float, float]] = {
    "C4": (-1.2145, +0.4688),
    "C3": (-0.2530, +0.2153),
    "C2": (+0.7145, +0.4688),
    "C1": (+1.2145, -0.4688),
    "O5": (+0.2530, -0.2153),
    "C5": (-0.7145, -0.4688),
}

_HALF_CHAIR_4H5_COORDS: Dict[str, Tuple[float, float]] = {
    "C4": (-1.09533535, -0.57587705),
    "C5": (-0.12940952, -0.31705801),
    "O5": (+0.83651630, -0.57587705),
    "C3": (-0.83651630, +0.39006782),
    "C2": (+0.12940952, +0.64888685),
    "C1": (+1.09533535, +0.39006782),
}

_HALF_CHAIR_5H4_COORDS: Dict[str, Tuple[float, float]] = {
    "O5": (+0.28678822, -0.15075698),
    "C1": (+1.25271404, -0.40957602),
    "C2": (+0.67913761, +0.40957602),
    "C3": (-0.28678822, +0.15075698),
    "C4": (-1.25271404, +0.40957602),
    "C5": (-0.67913761, -0.40957602),
}

_OXO_HALF_CHAIR_4H3_COORDS: Dict[str, Tuple[float, float]] = {
    "C4": (-1.2145, -0.6337),
    "C3": (-0.7145, +0.3512),
    "C2": (+0.3978, +0.6337),
    "C1": (+1.2145, +0.3512),
    "O5": (+0.7145, -0.6337),
    "C5": (-0.2530, -0.2615),
}

_OXO_HALF_CHAIR_3H4_COORDS: Dict[str, Tuple[float, float]] = {
    "C4": (-1.2145, +0.6337),
    "C3": (-0.2530, +0.2615),
    "C2": (+0.7145, +0.6337),
    "C1": (+1.2145, -0.3512),
    "O5": (+0.3978, -0.6337),
    "C5": (-0.7145, -0.3512),
}

_HAWORTH_FURANOSE_COORDS: Dict[str, Tuple[float, float]] = {
    "O4": (0.0000, -0.6362),
    "C1": (+1.3570, -0.1342),
    "C2": (+0.8408, +0.4523),
    "C3": (-0.8408, +0.4523),
    "C4": (-1.3570, -0.1342),
}

_HAWORTH_FURANOSE_LEFT_COORDS: Dict[str, Tuple[float, float]] = {
    "O4": (0.0000, -0.6362),
    "C1": (-1.3570, -0.1342),
    "C2": (-0.8408, +0.4523),
    "C3": (+0.8408, +0.4523),
    "C4": (+1.3570, -0.1342),
}

_PYR_ROLES = ("O5", "C1", "C2", "C3", "C4", "C5")
_FUR_ROLES = ("O4", "C1", "C2", "C3", "C4")

CHAIR_4C1 = RingTemplate(
    name="chair_4C1",
    ring_size=6,
    role_order=_PYR_ROLES,
    coords=_CHAIR_4C1_COORDS,
    bold_edges=(("C2", "C3"),),
    wedge_edges=(("C3", "C4"), ("C1", "C2")),
    notes="Standard horizontal symmetric 4C1 pyranose chair",
)
CHAIR_1C4 = RingTemplate(
    name="chair_1C4",
    ring_size=6,
    role_order=_PYR_ROLES,
    coords=_CHAIR_1C4_COORDS,
    bold_edges=(("C2", "C3"),),
    wedge_edges=(("C3", "C4"), ("C1", "C2")),
    notes="Standard horizontal symmetric 1C4 / 2C5 pyranose chair",
)
CHAIR_4C1_XFLIP = RingTemplate(
    name="chair_4C1_xflip",
    ring_size=6,
    role_order=_PYR_ROLES,
    coords=_xflip_coords(_CHAIR_4C1_COORDS),
    bold_edges=(("O5", "C5"),),
    notes="180-deg X-rotated 4C1 chair view (O5 bottom-right)",
)
CHAIR_1C4_XFLIP = RingTemplate(
    name="chair_1C4_xflip",
    ring_size=6,
    role_order=_PYR_ROLES,
    coords=_xflip_coords(_CHAIR_1C4_COORDS),
    bold_edges=(("O5", "C5"),),
    notes="180-deg X-rotated 1C4 chair view",
)

HALF_CHAIR_4H5 = RingTemplate(
    name="half_chair_4H5",
    ring_size=6,
    role_order=_PYR_ROLES,
    coords=_HALF_CHAIR_4H5_COORDS,
    bold_edges=(("C2", "C3"),),
    wedge_edges=(("C3", "C4"),),
    notes="Endo-glycal C1=C2 4H5 half-chair",
)
HALF_CHAIR_5H4 = RingTemplate(
    name="half_chair_5H4",
    ring_size=6,
    role_order=_PYR_ROLES,
    coords=_HALF_CHAIR_5H4_COORDS,
    bold_edges=(("C2", "C3"),),
    wedge_edges=(("C3", "C4"),),
    notes="Endo-glycal C1=C2 5H4 half-chair",
)
HALF_CHAIR_4H5_XFLIP = RingTemplate(
    name="half_chair_4H5_xflip",
    ring_size=6,
    role_order=_PYR_ROLES,
    coords=_xflip_coords(_HALF_CHAIR_4H5_COORDS),
    bold_edges=(("O5", "C5"),),
    notes="180-deg X-rotated 4H5 half-chair",
)
HALF_CHAIR_5H4_XFLIP = RingTemplate(
    name="half_chair_5H4_xflip",
    ring_size=6,
    role_order=_PYR_ROLES,
    coords=_xflip_coords(_HALF_CHAIR_5H4_COORDS),
    bold_edges=(("O5", "C5"),),
    notes="180-deg X-rotated 5H4 half-chair",
)

OXO_HALF_CHAIR_4H3 = RingTemplate(
    name="oxo_half_chair_4H3",
    ring_size=6,
    role_order=_PYR_ROLES,
    coords=_OXO_HALF_CHAIR_4H3_COORDS,
    bold_edges=(("C2", "C3"),),
    wedge_edges=(("C3", "C4"),),
    notes="Oxocarbenium C1=[O+]5 4H3 half-chair (preserves C2 axial-up parity)",
)
OXO_HALF_CHAIR_3H4 = RingTemplate(
    name="oxo_half_chair_3H4",
    ring_size=6,
    role_order=_PYR_ROLES,
    coords=_OXO_HALF_CHAIR_3H4_COORDS,
    bold_edges=(("C2", "C3"),),
    wedge_edges=(("C3", "C4"),),
    notes="Oxocarbenium C1=[O+]5 3H4 half-chair",
)
OXO_HALF_CHAIR_4H3_XFLIP = RingTemplate(
    name="oxo_half_chair_4H3_xflip",
    ring_size=6,
    role_order=_PYR_ROLES,
    coords=_xflip_coords(_OXO_HALF_CHAIR_4H3_COORDS),
    bold_edges=(("O5", "C5"),),
    notes="180-deg X-rotated oxocarbenium 4H3 half-chair",
)
OXO_HALF_CHAIR_3H4_XFLIP = RingTemplate(
    name="oxo_half_chair_3H4_xflip",
    ring_size=6,
    role_order=_PYR_ROLES,
    coords=_xflip_coords(_OXO_HALF_CHAIR_3H4_COORDS),
    bold_edges=(("O5", "C5"),),
    notes="180-deg X-rotated oxocarbenium 3H4 half-chair",
)

FURANOSE_HAWORTH = RingTemplate(
    name="furanose_haworth",
    ring_size=5,
    role_order=_FUR_ROLES,
    coords=_HAWORTH_FURANOSE_COORDS,
    bold_edges=(("C3", "C2"),),
    wedge_edges=(("C4", "C3"), ("C1", "C2")),
    notes="Standard right-anomer Haworth furanose pentagon",
)
FURANOSE_HAWORTH_LEFT = RingTemplate(
    name="furanose_haworth_left",
    ring_size=5,
    role_order=_FUR_ROLES,
    coords=_HAWORTH_FURANOSE_LEFT_COORDS,
    bold_edges=(("C3", "C2"),),
    wedge_edges=(("C4", "C3"), ("C1", "C2")),
    notes="Left-anomer Haworth furanose pentagon (180-deg Z-rotated)",
)

RING_TEMPLATES: Dict[str, RingTemplate] = {}


def register_template(tpl: RingTemplate) -> RingTemplate:
    """Register or update a RingTemplate in the global catalog."""
    RING_TEMPLATES[tpl.name] = tpl
    return tpl


for _tpl in (
    CHAIR_4C1,
    CHAIR_1C4,
    CHAIR_4C1_XFLIP,
    CHAIR_1C4_XFLIP,
    HALF_CHAIR_4H5,
    HALF_CHAIR_5H4,
    HALF_CHAIR_4H5_XFLIP,
    HALF_CHAIR_5H4_XFLIP,
    OXO_HALF_CHAIR_4H3,
    OXO_HALF_CHAIR_3H4,
    OXO_HALF_CHAIR_4H3_XFLIP,
    OXO_HALF_CHAIR_3H4_XFLIP,
    FURANOSE_HAWORTH,
    FURANOSE_HAWORTH_LEFT,
):
    register_template(_tpl)


def get_pyranose_template(
    conformer: str,
    *,
    xflip: bool = False,
    glycal: bool = False,
    oxocarbenium: bool = False,
) -> RingTemplate:
    """Resolve canonical 6-membered carbohydrate ring template cleanly from flags (5C2 uses 4C1-like chair)."""
    conf = (conformer or "4C1").upper()
    is_inv = conf in ("1C4", "2C5", "5H4", "3H4")
    if oxocarbenium or conf in ("4H3", "3H4"):
        if is_inv:
            return OXO_HALF_CHAIR_3H4_XFLIP if xflip else OXO_HALF_CHAIR_3H4
        return OXO_HALF_CHAIR_4H3_XFLIP if xflip else OXO_HALF_CHAIR_4H3
    if glycal or conf in ("4H5", "5H4"):
        if is_inv:
            return HALF_CHAIR_5H4_XFLIP if xflip else HALF_CHAIR_5H4
        return HALF_CHAIR_4H5_XFLIP if xflip else HALF_CHAIR_4H5
    if is_inv:
        return CHAIR_1C4_XFLIP if xflip else CHAIR_1C4
    return CHAIR_4C1_XFLIP if xflip else CHAIR_4C1


# Backward-compatible dict exports shared by scaffolds and geometry_gate
CHAIR_4C1_REL = dict(CHAIR_4C1.coords)
CHAIR_1C4_REL = dict(CHAIR_1C4.coords)
CHAIR_4C1_XFLIP_REL = dict(CHAIR_4C1_XFLIP.coords)
CHAIR_1C4_XFLIP_REL = dict(CHAIR_1C4_XFLIP.coords)
HALF_CHAIR_4H5_REL = dict(HALF_CHAIR_4H5.coords)
HALF_CHAIR_5H4_REL = dict(HALF_CHAIR_5H4.coords)
HALF_CHAIR_4H5_XFLIP_REL = dict(HALF_CHAIR_4H5_XFLIP.coords)
HALF_CHAIR_5H4_XFLIP_REL = dict(HALF_CHAIR_5H4_XFLIP.coords)
OXO_HALF_CHAIR_4H3_REL = dict(OXO_HALF_CHAIR_4H3.coords)
OXO_HALF_CHAIR_3H4_REL = dict(OXO_HALF_CHAIR_3H4.coords)
OXO_HALF_CHAIR_4H3_XFLIP_REL = dict(OXO_HALF_CHAIR_4H3_XFLIP.coords)
OXO_HALF_CHAIR_3H4_XFLIP_REL = dict(OXO_HALF_CHAIR_3H4_XFLIP.coords)
HAWORTH_FURANOSE_REL = dict(FURANOSE_HAWORTH.coords)
HAWORTH_FURANOSE_LEFT_REL = dict(FURANOSE_HAWORTH_LEFT.coords)
