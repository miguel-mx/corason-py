"""A deterministic gene-family palette.

``3_Draw.pl`` had three colour defects, and fixing only the obvious one would not have
made the figure reproducible:

**Unseeded randomness.** ``Fill_Colors()`` builds a 100-entry palette with ``rand()`` and
no seed, so the same data yields different colours on every run.

**Modular wraparound.** ``fillColor()`` computes ``$color = $color % 100`` against a
palette keyed ``1..100``, so family 100 maps to 0 -- which the same function treats as
"no hit" and paints white. The hundredth family silently disappears.

**Unstable family identifiers.** Even a seeded ``rand()`` would not have helped, because
``BlastColor()`` numbered the families by walking a Perl hash, whose iteration order is
randomized per process. The palette index itself changed between runs. That is fixed in
``steps/context.py``, where a family's id is its reference gene's position along the
reference cluster.

Here colours come from the golden angle. Successive family ids -- which, by the fix
above, are *adjacent genes* -- land far apart on the hue circle, so neighbouring arrows
in the reference cluster never share a colour. There is no palette to run out of and no
modulus to wrap.
"""

from __future__ import annotations

import colorsys

GOLDEN_ANGLE = 137.50776405003785
"""Degrees. Successive multiples are maximally spread around a circle."""

NO_FAMILY_FILL = "#e8e8e8"
"""A gene with no homolog in the reference cluster. The Perl painted these white --
indistinguishable from family 100, and from the page."""

NO_FAMILY_STROKE = "#9a9a9a"

_SATURATION = 0.58
_LIGHTNESS = 0.58
_STROKE_LIGHTNESS = 0.34

MIN_OPACITY = 0.35
"""A distant homolog must still be visible. The Perl mapped identity straight to opacity,
so a 12%-identity arrow was almost invisible against white."""


def hue_for(family_id: int) -> float:
    """The family's hue in degrees. Deterministic, and never wraps onto a sentinel."""
    if family_id < 1:
        raise ValueError(f"family ids are 1-based, got {family_id}")
    return (family_id * GOLDEN_ANGLE) % 360.0


def fill_for(family_id: int | None) -> str:
    """The arrow's fill colour, as ``#rrggbb``."""
    if family_id is None:
        return NO_FAMILY_FILL
    return _hex(hue_for(family_id), _SATURATION, _LIGHTNESS)


def stroke_for(family_id: int | None) -> str:
    """A darker outline of the same hue, so arrows stay separable when adjacent."""
    if family_id is None:
        return NO_FAMILY_STROKE
    return _hex(hue_for(family_id), _SATURATION, _STROKE_LIGHTNESS)


def opacity_for(identity: float) -> float:
    """Percent identity to the family's reference gene, mapped to arrow opacity.

    Clamped into ``[MIN_OPACITY, 1.0]``: the signal is the *relative* conservation
    across a column of the figure, and a gene at 12% identity that renders as a ghost
    communicates "absent" rather than "distant".
    """
    fraction = max(0.0, min(identity, 100.0)) / 100.0
    return round(MIN_OPACITY + (1.0 - MIN_OPACITY) * fraction, 3)


def _hex(hue: float, saturation: float, lightness: float) -> str:
    red, green, blue = colorsys.hls_to_rgb(hue / 360.0, lightness, saturation)
    return "#{:02x}{:02x}{:02x}".format(
        round(red * 255), round(green * 255), round(blue * 255)
    )
