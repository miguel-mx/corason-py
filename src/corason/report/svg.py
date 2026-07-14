"""``figure.svg`` -- the static export, for a manuscript.

``report.html`` answers *what does this run say*. A journal wants something else: one
vector file that drops into a figure, that an editor can recolour, and that survives the
trip through Inkscape or Illustrator. Both are rendered from the same
:class:`~corason.report.layout.Figure`, so the figure in the paper and the figure in the
browser cannot disagree about where a gene sits.

Five departures from ``3_Draw.pl``:

**One document, one coordinate system.** The Perl drew arrows itself and shelled out to
``nw_display`` for the tree, then spliced that foreign SVG in as raw XML. The two panels
had unrelated scales -- ``--rescale`` (85000 bp across the canvas) against ``-v 40``
(pixels per leaf) -- and nothing made a leaf land on the row it labelled. Here the tree
segments come from :mod:`~corason.report.layout` already pinned to their rows.

**``<title>`` children are written, not patched in.** ``3_Draw.pl`` emitted ``title=``
*attributes*, which mean nothing in SVG, then ran two ``perl -p -i -e`` regexes over its
own output to rewrite them as elements. A product containing ``"`` broke the regex.

**Presentation attributes, not CSS.** Every arrow carries its own ``fill`` and ``stroke``.
Illustrator's CSS support is uneven, and an editor who wants to recolour one gene family
should be able to select an arrow and change its fill without hunting through a
stylesheet.

**A scale bar.** With ``--rescale`` the reader had no way to recover how many base pairs a
pixel was worth, so the arrows could not be measured against anything.

**Byte-identical for identical input.** No timestamp, no ``rand()``: the file can be
committed and diffed.

The one thing deliberately dropped is interactivity. Hover and click-to-highlight live in
``report.html``; a static file that pretends to have them just carries dead JavaScript
into a publisher's asset pipeline.
"""

from __future__ import annotations

import html as html_escape
import logging
import math
from pathlib import Path

from .layout import (
    CHAR_ASPECT,
    LABEL_SIZE,
    MARK_TITLE,
    ArrowShape,
    Figure,
    Row,
    build_figure,
    panels,
    reading_notes,
)
from .result import CorasonResult

logger = logging.getLogger(__name__)

# Print, not screen: one light theme, no `prefers-color-scheme`.
INK = "#1a1a1a"
MUTED = "#666666"
RULE = "#d8d8d8"
TREE_STROKE = "#666666"
BACKGROUND = "#ffffff"

FONT = "Helvetica, Arial, sans-serif"
CAPTION_SIZE = 11.0
LEGEND_SIZE = 11.0
NOTE_SIZE = 10.0

# `LABEL_SIZE` and `CHAR_ASPECT` come from `layout`, which sized the label column with
# them. Truncating against a different metric than the column was measured with would cut
# names that fit, or let names that do not fit run backwards across the tree.

BASELINE = 'dy="0.35em"'
"""Vertical centring. ``dominant-baseline="central"`` is the direct way to say this and is
what ``html.py`` uses, but Illustrator ignores it and drops the text onto its alphabetic
baseline. Nudging by ``0.35em`` from that baseline is understood everywhere."""

MARGIN = 22.0
CAPTION_HEIGHT = 16.0
SCALE_GAP = 12.0
SCALE_HEIGHT = 20.0
SCALE_TARGET_PX = 120.0
LEGEND_GAP = 16.0
LEGEND_HEADING = 20.0
LEGEND_COLUMN = 262.0
LEGEND_ROW = 17.0
NOTE_GAP = 8.0
NOTE_ROW = 15.0

ANCHOR_STROKE_WIDTH = 2.2
GENE_STROKE_WIDTH = 1.0

FLAG_COLUMN = 24.0
"""Reserved at the right of the label block for the truncation and mirroring marks.
Room for both, on every row, so labels stay aligned whether or not a row is flagged --
and so a mark never touches the label it sits beside."""

_MARK_PATH = {
    # Two opposed arrows, and an axis-break zigzag. Drawn rather than set as text: the
    # obvious glyphs (U+21C4, U+21AF) are absent from Helvetica, and a publication figure
    # that renders a tofu box in the typesetter's PDF is worse than no mark at all.
    "mirror": "M-4,-2 H3 M1,-4.5 L4,-2 L1,0.5 M4,2 H-3 M-1,-0.5 L-4,2 L-1,4.5",
    "break": "M0,-5 L-3,-1.5 L2,1.5 L-1,5",
}

_METHOD_NOTE = {
    "core": "rows ordered by a tree of the concatenated core orthogroups",
    "anchor": "rows ordered by a tree of the query's homologs alone",
    "bitscore": "nothing aligned; rows ordered by bit score to the query",
}


def write_svg(result: CorasonResult, outdir: Path) -> list[tuple[str, str]]:
    """Write ``figure.svg``. Returns a ``(path, note)`` row for the console summary."""
    path = outdir / "figure.svg"
    path.write_text(render_svg(result), encoding="utf-8")
    return [(str(path), "vector figure; opens in Inkscape, Illustrator, or a browser")]


def render_svg(result: CorasonResult, *, background: str | None = BACKGROUND) -> str:
    """The whole document, as one string.

    ``background=None`` leaves the canvas transparent, for a figure being composited onto
    a coloured panel. The default is white, because a transparent SVG dropped into a slide
    deck acquires whatever is behind it and the arrow outlines vanish.
    """
    figure = build_figure(result)
    panel = panels(figure)
    plan = _Vertical(figure, result, panel.width)

    # Ceil, not round: a canvas half a pixel short crops the descenders off the last note.
    width = math.ceil(panel.width + 2 * MARGIN)
    height = math.ceil(plan.height)
    title = _esc(f"CORASON: gene clusters around {result.query_id}")

    parts = [
        # The document carries "·", "—" and "…". XML defaults to UTF-8, but a declaration
        # costs 38 bytes and settles the question for whatever opens the file.
        '<?xml version="1.0" encoding="UTF-8"?>',
        f'<svg xmlns="http://www.w3.org/2000/svg" role="img" '
        f'viewBox="0 0 {width} {height}" width="{width}" height="{height}" '
        f'font-family="{FONT}">',
        f"<title>{title}</title>",
        f"<desc>{_esc(_description(result))}</desc>",
    ]
    if background:
        parts.append(f'<rect width="{width}" height="{height}" fill="{background}"/>')

    parts.append(f'<g transform="translate({MARGIN:.1f},{MARGIN:.1f})">')
    parts.append(_caption(result, panel.width))
    parts.append(f'<g class="figure" transform="translate(0,{CAPTION_HEIGHT:.1f})">')
    parts.append(_tree(figure))
    parts.extend(
        _row(row, panel.label_x, panel.label_width, panel.track_x, figure.track_width)
        for row in figure.rows
    )
    parts.append("</g>")

    if plan.has_scale:
        parts.append(_scale_bar(figure, panel.track_x, plan.scale_y))
    parts.append(_legend(result, plan))
    parts.append("</g></svg>")
    return "\n".join(part for part in parts if part) + "\n"


def _esc(text: object) -> str:
    return html_escape.escape(str(text), quote=True)


def _num(value: float) -> str:
    """One decimal, and never ``-0.0``."""
    return f"{value + 0.0:.1f}"


def _ellipsize(text: str, max_px: float, font_size: float) -> str:
    """Truncate to what will fit. SVG cannot do this for us."""
    budget = max(1, int(max_px / (font_size * CHAR_ASPECT)))
    if len(text) <= budget:
        return text
    return text[: budget - 1].rstrip() + "…"


# ---------------------------------------------------------------------------
# vertical plan
# ---------------------------------------------------------------------------


class _Vertical:
    """Where every band starts. Computed before rendering, because the ``<svg>`` header
    needs the total height and the legend needs to know how many columns it may use."""

    def __init__(self, figure: Figure, result: CorasonResult, width: float) -> None:
        self.families = result.families
        self.notes = reading_notes(figure, result)
        self.columns = max(1, int(width // LEGEND_COLUMN))
        self.rows = math.ceil(len(self.families) / self.columns) if self.families else 0

        # A run whose clusters are a single gene has no reach, and `bp_per_pixel` falls
        # back to 1.0; a bar would then claim a precision the layout does not have.
        self.has_scale = figure.bp_per_pixel > 0 and any(
            len(row.arrows) > 1 for row in figure.rows
        )

        bottom = CAPTION_HEIGHT + figure.height
        self.scale_y = bottom + SCALE_GAP
        if self.has_scale:
            bottom = self.scale_y + SCALE_HEIGHT

        self.legend_y = bottom + LEGEND_GAP
        self.entries_y = self.legend_y + LEGEND_HEADING
        bottom = self.entries_y + self.rows * LEGEND_ROW

        self.notes_y = bottom + NOTE_GAP
        if self.notes:
            bottom = self.notes_y + len(self.notes) * NOTE_ROW

        self.height = bottom + 2 * MARGIN


def _description(result: CorasonResult) -> str:
    kept = result.stats.clusters_kept
    method = _METHOD_NOTE.get(result.order_method, result.order_method)
    return (
        f"{kept} genomic neighbourhoods around homologs of {result.query_id}, "
        f"drawn to a common scale and centred on the query's homolog; {method}. "
        f"Produced by CORASON {result.version}."
    )


def _caption(result: CorasonResult, width: float) -> str:
    """One deletable line of provenance. A journal supplies the real caption."""
    text = (
        f"CORASON {result.version} · query {result.query_id} · "
        f"{result.stats.clusters_kept} clusters · "
        f"{_METHOD_NOTE.get(result.order_method, result.order_method)}"
    )
    return (
        f'<text class="caption" x="0" y="{CAPTION_SIZE:.1f}" '
        f'font-size="{CAPTION_SIZE}" fill="{MUTED}">'
        f"{_esc(_ellipsize(text, width, CAPTION_SIZE))}</text>"
    )


# ---------------------------------------------------------------------------
# the figure
# ---------------------------------------------------------------------------


def _tree(figure: Figure) -> str:
    if not figure.has_tree:
        return ""
    lines = "".join(
        f'<line x1="{_num(s.x1)}" y1="{_num(s.y1)}" '
        f'x2="{_num(s.x2)}" y2="{_num(s.y2)}"/>'
        for s in figure.segments
    )
    return (
        f'<g class="tree" fill="none" stroke="{TREE_STROKE}" stroke-width="1.2" '
        f'stroke-linecap="round">{lines}</g>'
    )


def _row(row: Row, label_x: float, label_width: float, track_x: float,
         track_width: float) -> str:
    label_right = label_x + label_width
    text_right = label_right - FLAG_COLUMN
    weight = ' font-weight="600"' if row.is_reference else ""
    label = _ellipsize(row.label, label_width - FLAG_COLUMN - 4, LABEL_SIZE)

    title = _esc(f"{row.label} — {row.organism} · {row.contig}")
    parts = [
        '<g class="row">',
        f"<title>{title}</title>",
        f'<text x="{_num(text_right)}" y="{_num(row.y)}" text-anchor="end" {BASELINE} '
        f'font-size="{LABEL_SIZE}" fill="{INK}"{weight}>{_esc(label)}</text>',
        _row_marks(row, label_right, row.y),
        f'<g transform="translate({_num(track_x)},0)">',
        f'<line x1="0" y1="{_num(row.y)}" x2="{_num(track_width)}" y2="{_num(row.y)}" '
        f'stroke="{RULE}" stroke-width="1"/>',
    ]
    parts.extend(_arrow(arrow) for arrow in row.arrows)
    parts.append("</g></g>")
    return "".join(part for part in parts if part)


def _row_marks(row: Row, label_right: float, y: float) -> str:
    """Truncation and mirroring, in the gutter between the label and the track.

    Both are things a reader must not miss: a truncated neighbourhood ran off the end of
    its contig, and its missing genes are absence of evidence, not evidence of absence.
    """
    kinds = [kind for kind, flag in (("break", row.truncated), ("mirror", row.mirrored))
             if flag]
    left = label_right - FLAG_COLUMN
    return "".join(
        _mark(kind, left + 7.0 + index * 10.5, y) for index, kind in enumerate(kinds)
    )


def _mark(kind: str, cx: float, cy: float) -> str:
    return (
        f'<g class="flag" transform="translate({_num(cx)},{_num(cy)})">'
        f"<title>{_esc(MARK_TITLE[kind])}</title>"
        f'<path d="{_MARK_PATH[kind]}" fill="none" stroke="{MUTED}" stroke-width="1.1" '
        f'stroke-linecap="round" stroke-linejoin="round"/></g>'
    )


def _arrow(arrow: ArrowShape) -> str:
    stroke = INK if arrow.is_anchor else arrow.stroke
    width = ANCHOR_STROKE_WIDTH if arrow.is_anchor else GENE_STROKE_WIDTH
    return (
        f'<polygon class="gene" points="{arrow.points}" fill="{arrow.fill}" '
        f'fill-opacity="{arrow.opacity}" stroke="{stroke}" stroke-width="{width}" '
        f'stroke-linejoin="round">'
        f"<title>{_esc(_gene_title(arrow))}</title></polygon>"
    )


def _gene_title(arrow: ArrowShape) -> str:
    bits = [arrow.gene_id]
    if arrow.product:
        bits.append(arrow.product)
    bits.append(f"{arrow.start}..{arrow.end} ({arrow.genomic_strand})")
    if arrow.family is None:
        bits.append("no homolog in the reference cluster")
    else:
        bits.append(f"family {arrow.family} · {arrow.identity:.1f}% identity")
    if arrow.is_anchor:
        bits.append("the query's homolog")
    return " · ".join(bits)


# ---------------------------------------------------------------------------
# the scale bar
# ---------------------------------------------------------------------------


def _scale_bar(figure: Figure, x: float, y: float) -> str:
    span = _nice_bp(figure.bp_per_pixel * SCALE_TARGET_PX)
    px = span / figure.bp_per_pixel
    path = (
        f"M{_num(x)},{_num(y - 3.5)} V{_num(y + 3.5)} "
        f"M{_num(x)},{_num(y)} H{_num(x + px)} "
        f"M{_num(x + px)},{_num(y - 3.5)} V{_num(y + 3.5)}"
    )
    return (
        f'<g class="scale"><path d="{path}" fill="none" stroke="{INK}" '
        f'stroke-width="1"/>'
        f'<text x="{_num(x + px / 2)}" y="{_num(y + 16)}" text-anchor="middle" '
        f'font-size="{NOTE_SIZE}" fill="{MUTED}">{_esc(_bp_label(span))}</text></g>'
    )


def _nice_bp(target: float) -> float:
    """The 1-2-5 round number nearest ``target``, so the bar reads ``10 kb``, not
    ``8.7 kb``."""
    if target <= 0:
        return 1.0
    base = 10.0 ** math.floor(math.log10(target))
    return min((step * base for step in (1.0, 2.0, 5.0, 10.0)),
               key=lambda candidate: abs(candidate - target))


def _bp_label(span: float) -> str:
    return f"{span / 1000:g} kb" if span >= 1000 else f"{span:g} bp"


# ---------------------------------------------------------------------------
# the legend
# ---------------------------------------------------------------------------


def _legend(result: CorasonResult, plan: _Vertical) -> str:
    parts = []
    if plan.families:
        parts.append(
            f'<text x="0" y="{_num(plan.legend_y + LEGEND_SIZE)}" '
            f'font-size="{LEGEND_SIZE}" font-weight="600" fill="{INK}">'
            f"Gene families ({len(plan.families)})</text>"
        )
        parts.extend(
            _swatch(family, index, plan, result.stats.clusters_kept)
            for index, family in enumerate(plan.families)
        )

    parts.extend(
        _note(text, mark, plan.notes_y + index * NOTE_ROW)
        for index, (mark, text) in enumerate(plan.notes)
    )
    return f'<g class="legend">{"".join(parts)}</g>' if parts else ""


def _swatch(family, index: int, plan: _Vertical, total: int) -> str:
    """Column-major, so reading down a column walks the reference cluster gene by gene."""
    column, row = divmod(index, plan.rows)
    x = column * LEGEND_COLUMN
    y = plan.entries_y + row * LEGEND_ROW
    middle = y + LEGEND_ROW / 2.0

    # A family in every surviving cluster is the core. That is the figure's claim, so it
    # gets the only bold numeral on the page.
    core = family.frequency == total and total > 0
    weight = ' font-weight="600"' if core else ""
    name = _ellipsize(family.product or "unnamed product", LEGEND_COLUMN - 90, LEGEND_SIZE)
    title = _esc(f"{family.product} — in {family.frequency} of {total} clusters")

    return (
        f'<g class="family"><title>{title}</title>'
        f'<rect x="{_num(x)}" y="{_num(middle - 6)}" width="12" height="12" rx="2" '
        f'fill="{family.fill}" stroke="{family.stroke}" stroke-width="1"/>'
        f'<text x="{_num(x + 19)}" y="{_num(middle)}" {BASELINE} '
        f'font-size="{LEGEND_SIZE}" fill="{MUTED}">{family.id}</text>'
        f'<text x="{_num(x + 40)}" y="{_num(middle)}" {BASELINE} '
        f'font-size="{LEGEND_SIZE}" fill="{INK}">{_esc(name)}</text>'
        f'<text x="{_num(x + LEGEND_COLUMN - 20)}" y="{_num(middle)}" text-anchor="end" '
        f'{BASELINE} font-size="{LEGEND_SIZE}" fill="{MUTED}"{weight}>'
        f"{family.frequency}/{total}</text></g>"
    )


def _note(text: str, mark: str | None, y: float) -> str:
    middle = y + NOTE_ROW / 2.0
    glyph = _mark(mark, 6.0, middle) if mark else ""
    return (
        f"{glyph}"
        f'<text x="{_num(16 if mark else 0)}" y="{_num(middle)}" {BASELINE} '
        f'font-size="{NOTE_SIZE}" fill="{MUTED}">{_esc(text)}</text>'
    )
