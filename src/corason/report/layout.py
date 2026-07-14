"""Geometry for the figure: arrow polygons and tree segments.

Pure functions over :class:`CorasonResult`, returning coordinates. ``html.py`` and
``svg.py`` both render from these, so the interactive report and the publication export
cannot drift apart.

Three departures from ``3_Draw.pl``:

**Arrows are a list, not a hash keyed by pixel.** ``3_Draw.pl:458`` stores each arrow as
``$ARROWS{$s1} = [...]`` -- keyed by its *rounded x coordinate*. Two genes beginning at
the same pixel silently overwrite each other, and the subsequent ``sort keys %ARROWS``
sorts those numeric keys **lexicographically**, so ``100`` precedes ``99``. Genes are
emitted here in the order they appear along the contig.

**Rows are centred on the anchor's midpoint.** The Perl set ``$X0`` to the anchor's
genomic *start* and mirrored minus-strand rows about the canvas centre (line 295), which
holds the start fixed. But on the minus strand the gene's 5' end is its ``end``, so
plus-strand and minus-strand rows were aligned on opposite ends of the query gene, offset
by its length. The midpoint is symmetric under mirroring.

**Mirroring is preserved.** ``$DirCont == -1`` flips a row whose query hit lies on the
minus strand, so the query arrow points right in every row and the eye can compare
neighbourhoods directly. That is worth keeping.
"""

from __future__ import annotations

import io
from dataclasses import dataclass, field

from Bio import Phylo

from .result import ClusterOut, CorasonResult, GeneOut

ROW_HEIGHT = 38.0
ARROW_HEIGHT = 17.0
HEAD_LENGTH = 9.0
MIN_ARROW_WIDTH = 3.0
TRACK_WIDTH = 900.0
TREE_WIDTH = 190.0
TOP_MARGIN = 24.0
GUTTER = 18.0

LABEL_WIDTH = 210.0
"""Floor for the label column, so a run of short names still looks deliberate."""

MAX_LABEL_WIDTH = 340.0
"""Ceiling. Past this a name is pathological and gets truncated rather than shoving the
tree and the arrows off the page."""

LABEL_SIZE = 12.5
LABEL_PAD = 30.0
"""Room after the longest label: the gap to the track, and the flag marks ``svg.py``
draws there."""

CHAR_ASPECT = 0.55
"""Mean glyph advance as a fraction of font size, for a humanist sans. Enough to size a
column: neither renderer can measure text, one because it emits a string and the other
because the browser has not laid it out yet."""


@dataclass(frozen=True, slots=True)
class ArrowShape:
    """One gene, as a polygon plus everything a tooltip needs."""

    gene_id: str
    product: str
    family: int | None
    identity: float
    is_anchor: bool
    start: int
    end: int
    strand: str
    """Strand *as drawn*: flipped when the row is mirrored. ``genomic_strand`` is not."""

    genomic_strand: str
    points: str
    """``x,y x,y ...``, ready for an SVG ``<polygon points>``."""

    fill: str
    stroke: str
    opacity: float


@dataclass(frozen=True, slots=True)
class Row:
    """One cluster, as one row of the figure."""

    cluster_id: str
    label: str
    organism: str
    contig: str
    is_reference: bool
    truncated: bool
    mirrored: bool
    query_identity: float
    y: float
    arrows: list[ArrowShape] = field(default_factory=list)


@dataclass(frozen=True, slots=True)
class Segment:
    """One straight line of the dendrogram."""

    x1: float
    y1: float
    x2: float
    y2: float


@dataclass(frozen=True, slots=True)
class Figure:
    rows: list[Row]
    segments: list[Segment]
    height: float
    track_width: float = TRACK_WIDTH
    tree_width: float = TREE_WIDTH
    bp_per_pixel: float = 0.0

    @property
    def has_tree(self) -> bool:
        return bool(self.segments)


@dataclass(frozen=True, slots=True)
class Panels:
    """Where each panel begins, left to right. ``width`` spans all three."""

    tree_x: float
    label_x: float
    label_width: float
    track_x: float
    width: float


def panels(figure: Figure) -> Panels:
    """The horizontal layout, computed once so both renderers place panels alike.

    A treeless run reclaims the tree's column rather than leaving it blank, and the label
    column grows to fit the longest name -- ``Streptomyces flavotricini JNXV01`` overruns
    any width chosen in advance, and a strain name truncated in a figure is the one thing
    a reader cannot recover from the figure.
    """
    label_x = figure.tree_width + GUTTER if figure.has_tree else 0.0
    label_width = _label_width(figure.rows)
    track_x = label_x + label_width + GUTTER
    return Panels(
        tree_x=0.0,
        label_x=label_x,
        label_width=label_width,
        track_x=track_x,
        width=track_x + figure.track_width + GUTTER,
    )


def _label_width(rows: list[Row]) -> float:
    longest = max((len(row.label) for row in rows), default=0)
    needed = longest * LABEL_SIZE * CHAR_ASPECT + LABEL_PAD
    return min(MAX_LABEL_WIDTH, max(LABEL_WIDTH, needed))


def build_figure(
    result: CorasonResult,
    *,
    track_width: float = TRACK_WIDTH,
    tree_width: float = TREE_WIDTH,
    row_height: float = ROW_HEIGHT,
) -> Figure:
    """Lay out every row, and the tree beside them."""
    rows = _rows(result, track_width=track_width, row_height=row_height)
    segments = _tree_segments(result, row_height=row_height, tree_width=tree_width)
    height = TOP_MARGIN + row_height * max(len(rows), 1)
    return Figure(
        rows=rows,
        segments=segments,
        height=height,
        track_width=track_width,
        tree_width=tree_width,
        bp_per_pixel=_bp_per_pixel(result, track_width),
    )


# ---------------------------------------------------------------------------
# arrows
# ---------------------------------------------------------------------------


def _anchor(cluster: ClusterOut) -> GeneOut:
    for gene in cluster.genes:
        if gene.is_anchor:
            return gene
    raise ValueError(f"cluster {cluster.id} has no anchor gene")


def _offsets(cluster: ClusterOut) -> tuple[list[tuple[float, float, int]], bool]:
    """Each gene as ``(start, end, strand)`` relative to the anchor, mirrored if needed."""
    anchor = _anchor(cluster)
    centre = (anchor.start + anchor.end) / 2.0
    mirrored = anchor.strand < 0

    placed: list[tuple[float, float, int]] = []
    for gene in cluster.genes:
        start, end = gene.start - centre, gene.end - centre
        strand = gene.strand
        if mirrored:
            start, end, strand = -end, -start, -strand
        placed.append((start, end, strand))
    return placed, mirrored


def _bp_per_pixel(result: CorasonResult, track_width: float) -> float:
    """One scale for every row, so a base pair is the same width in all of them."""
    reach = 0.0
    for cluster in result.clusters:
        for start, end, _ in _offsets(cluster)[0]:
            reach = max(reach, abs(start), abs(end))
    if reach <= 0:
        return 1.0
    return (2.0 * reach) / track_width


def _rows(result: CorasonResult, *, track_width: float, row_height: float) -> list[Row]:
    scale = _bp_per_pixel(result, track_width)
    centre_x = track_width / 2.0

    rows: list[Row] = []
    for index, cluster in enumerate(result.ordered_clusters()):
        placed, mirrored = _offsets(cluster)
        y = TOP_MARGIN + index * row_height + row_height / 2.0

        arrows = [
            _arrow(gene, strand, centre_x + start / scale, centre_x + end / scale, y)
            for gene, (start, end, strand) in zip(cluster.genes, placed)
        ]
        rows.append(
            Row(
                cluster_id=cluster.id,
                label=cluster.label,
                organism=cluster.organism,
                contig=cluster.contig,
                is_reference=cluster.is_reference,
                truncated=cluster.truncated,
                mirrored=mirrored,
                query_identity=cluster.query_identity,
                y=y,
                arrows=arrows,
            )
        )
    return rows


def _arrow(gene: GeneOut, strand: int, x1: float, x2: float, y: float) -> ArrowShape:
    if x2 - x1 < MIN_ARROW_WIDTH:  # a 90 bp CDS must not vanish at this scale
        midpoint = (x1 + x2) / 2.0
        x1, x2 = midpoint - MIN_ARROW_WIDTH / 2.0, midpoint + MIN_ARROW_WIDTH / 2.0

    return ArrowShape(
        gene_id=gene.id,
        product=gene.product,
        family=gene.family,
        identity=gene.identity,
        is_anchor=gene.is_anchor,
        start=gene.start,
        end=gene.end,
        strand="+" if strand >= 0 else "-",
        genomic_strand="+" if gene.strand >= 0 else "-",
        points=_polygon(x1, x2, y, strand),
        fill=gene.fill,
        stroke=gene.stroke,
        opacity=gene.opacity,
    )


def _polygon(x1: float, x2: float, y: float, strand: int) -> str:
    """A gene arrow. The head shrinks rather than inverting when the gene is short."""
    half = ARROW_HEIGHT / 2.0
    head = min(HEAD_LENGTH, x2 - x1)
    top, bottom = y - half, y + half

    if strand >= 0:
        corners = [(x1, top), (x2 - head, top), (x2, y), (x2 - head, bottom), (x1, bottom)]
    else:
        corners = [(x2, top), (x1 + head, top), (x1, y), (x1 + head, bottom), (x2, bottom)]
    return " ".join(f"{x:.1f},{y:.1f}" for x, y in corners)


# ---------------------------------------------------------------------------
# the tree
# ---------------------------------------------------------------------------


def _tree_segments(
    result: CorasonResult, *, row_height: float, tree_width: float
) -> list[Segment]:
    """A rectangular dendrogram whose tips sit exactly on the rows they label.

    Returns ``[]`` when no tree was inferred -- the ``bitscore`` ordering -- so the
    report simply omits the panel rather than drawing a misleading comb.
    """
    if not result.newick or not result.tip_labels:
        return []

    tree = Phylo.read(io.StringIO(result.newick), "newick")
    row_of = {
        cluster_id: TOP_MARGIN + index * row_height + row_height / 2.0
        for index, cluster_id in enumerate(result.order)
    }

    lengths = [c.branch_length for c in tree.find_clades() if c.branch_length]
    depths = tree.depths(unit_branch_lengths=not lengths)
    deepest = max(depths.values()) or 1.0
    scale = tree_width / deepest

    def y_of(clade) -> float | None:
        if clade.is_terminal():
            cluster_id = result.tip_labels.get(clade.name or "")
            return row_of.get(cluster_id) if cluster_id else None
        children = [y for y in (y_of(child) for child in clade.clades) if y is not None]
        return sum(children) / len(children) if children else None

    segments: list[Segment] = []

    def add(x1: float, y1: float, x2: float, y2: float) -> None:
        # The root's own "branch" has zero length, as does the spine of an unbranched
        # node. A zero-length <line> renders as nothing and clutters the SVG.
        if abs(x1 - x2) > 1e-9 or abs(y1 - y2) > 1e-9:
            segments.append(Segment(x1, y1, x2, y2))

    def walk(clade, parent_x: float) -> None:
        x = depths.get(clade, 0.0) * scale
        y = y_of(clade)
        if y is None:
            return
        add(parent_x, y, x, y)

        child_ys = [cy for cy in (y_of(child) for child in clade.clades) if cy is not None]
        if len(child_ys) > 1:
            add(x, min(child_ys), x, max(child_ys))
        for child in clade.clades:
            walk(child, x)

    walk(tree.root, 0.0)
    return segments


# ---------------------------------------------------------------------------
# how to read the figure
# ---------------------------------------------------------------------------
#
# Both renderers mark the same rows and must describe them with the same words. Kept here
# rather than in either one, because a reader who compares report.html against figure.svg
# is entitled to find the figure explained identically in both.


MARK_TITLE = {
    "break": "neighbourhood truncated at a contig edge",
    "mirror": "row mirrored: the query hit lies on the minus strand",
}
"""Row mark -> what it means. ``svg.py`` draws these as paths, ``html.py`` as glyphs."""


def reading_notes(figure: Figure, result: CorasonResult) -> list[tuple[str | None, str]]:
    """``(mark, sentence)`` pairs explaining the figure, in reading order.

    Only the marks that actually appear are explained: a key that describes a truncation
    glyph on a figure with no truncated rows teaches the reader to look for something
    that is not there. ``mark`` is ``None`` for a note with no glyph of its own.
    """
    notes: list[tuple[str | None, str]] = []
    if result.families:
        notes.append((None, "Arrow opacity encodes percent identity to the reference "
                            "gene of its family; grey arrows have no homolog there."))
    notes.append((None, "A dark outline marks the query's homolog, on which every row "
                        "is centred."))
    if any(row.is_reference for row in figure.rows):
        notes.append((None, "The reference cluster, whose genes define the families, is "
                            "labelled in bold."))
    if any(row.truncated for row in figure.rows):
        notes.append(("break", MARK_TITLE["break"].capitalize() + "."))
    if any(row.mirrored for row in figure.rows):
        notes.append(("mirror", MARK_TITLE["mirror"].capitalize() + "."))
    return notes
