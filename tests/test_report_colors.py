"""The deterministic gene-family palette."""

from __future__ import annotations

import pytest

from corason.report.colors import (
    MIN_OPACITY,
    NO_FAMILY_FILL,
    NO_FAMILY_STROKE,
    fill_for,
    hue_for,
    opacity_for,
    stroke_for,
)


def test_the_same_family_always_gets_the_same_colour():
    """3_Draw.pl:514 called rand() with no seed, recolouring the figure every run."""
    assert fill_for(7) == fill_for(7)
    assert stroke_for(7) == stroke_for(7)


def test_family_100_is_not_white():
    """3_Draw.pl:529 did `$color % 100`, mapping family 100 onto the no-hit sentinel."""
    assert fill_for(100) != NO_FAMILY_FILL
    assert fill_for(100) != "#ffffff"


def test_no_family_is_visually_distinct_from_every_family():
    fills = {fill_for(i) for i in range(1, 501)}
    assert NO_FAMILY_FILL not in fills
    assert fill_for(None) == NO_FAMILY_FILL
    assert stroke_for(None) == NO_FAMILY_STROKE


def test_the_palette_never_wraps_onto_the_sentinel():
    """The Perl's palette held exactly 100 entries and `% 100` folded family 100 to white.

    There is no modulus here, so no family is ever painted as "no hit". Distinct hues
    can still round to the same 8-bit hex once hundreds of families exist -- see
    :func:`test_colours_only_repeat_between_distant_families` for the bound on that.
    """
    assert len({fill_for(i) for i in range(1, 501)}) > 450


def test_colours_only_repeat_between_distant_families():
    """A repeat is harmless if the two families can never appear side by side.

    Successive ids are successive *genes* of the reference cluster, and a cluster spans
    ``2 * radius + 1`` genes -- 21 by default, 201 at an absurd ``--cluster_radio 100``.
    The nearest pair sharing a colour must be far outside that.
    """
    first_seen: dict[str, int] = {}
    nearest = 10_000
    for family in range(1, 501):
        colour = fill_for(family)
        if colour in first_seen:
            nearest = min(nearest, family - first_seen[colour])
        else:
            first_seen[colour] = family

    assert nearest > 300


def test_families_near_each_other_are_far_apart_in_hue():
    """Adjacent family ids are adjacent genes, so a whole neighbourhood must separate."""
    for family in range(1, 400):
        for other in range(family + 1, family + 11):
            separation = abs(hue_for(family) - hue_for(other))
            assert min(separation, 360.0 - separation) > 15.0


def test_hue_is_bounded():
    assert all(0.0 <= hue_for(i) < 360.0 for i in range(1, 1000))


def test_family_ids_are_one_based():
    with pytest.raises(ValueError, match="1-based"):
        hue_for(0)


def test_colours_are_hex():
    for family in (1, 2, 100, 999):
        assert len(fill_for(family)) == 7
        assert fill_for(family).startswith("#")
        int(fill_for(family)[1:], 16)


def test_the_stroke_is_darker_than_the_fill():
    for family in (1, 5, 42, 100):
        assert _luminance(stroke_for(family)) < _luminance(fill_for(family))


def _luminance(hex_colour: str) -> float:
    red, green, blue = (int(hex_colour[i : i + 2], 16) for i in (1, 3, 5))
    return 0.299 * red + 0.587 * green + 0.114 * blue


# ---------------------------------------------------------------------------
# opacity
# ---------------------------------------------------------------------------


def test_opacity_rises_with_identity():
    assert opacity_for(100.0) == 1.0
    assert opacity_for(0.0) == MIN_OPACITY
    assert opacity_for(20.0) < opacity_for(80.0)


def test_a_distant_homolog_stays_visible():
    """The Perl mapped identity straight to opacity; a 12% arrow was a ghost."""
    assert opacity_for(12.0) >= MIN_OPACITY


def test_opacity_is_clamped():
    assert opacity_for(-5.0) == MIN_OPACITY
    assert opacity_for(140.0) == 1.0
