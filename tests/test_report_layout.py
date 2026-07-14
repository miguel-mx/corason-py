"""Figure geometry: arrow polygons, row mirroring, and the dendrogram."""

from __future__ import annotations

import pytest

from corason.report.layout import (
    ARROW_HEIGHT,
    GUTTER,
    LABEL_WIDTH,
    MAX_LABEL_WIDTH,
    MIN_ARROW_WIDTH,
    TOP_MARGIN,
    build_figure,
    panels,
)


def points_of(arrow) -> list[tuple[float, float]]:
    return [tuple(float(v) for v in pair.split(",")) for pair in arrow.points.split()]


def xs(arrow) -> list[float]:
    return [x for x, _ in points_of(arrow)]


def gene_of(result, cluster_id: str, index: int):
    """`result.clusters` is in stage-1 order [A, B]; `figure.rows` is in figure order
    [B, A]. Reach for a gene by cluster id, never by position."""
    return next(c for c in result.clusters if c.id == cluster_id).genes[index]


def row_of(figure, cluster_id: str):
    return next(row for row in figure.rows if row.cluster_id == cluster_id)


# ---------------------------------------------------------------------------
# rows
# ---------------------------------------------------------------------------


def test_one_row_per_cluster_in_figure_order(result):
    figure = build_figure(result)
    assert [row.cluster_id for row in figure.rows] == ["B", "A"]


def test_rows_are_evenly_spaced_and_start_below_the_margin(result):
    figure = build_figure(result)
    assert figure.rows[0].y > TOP_MARGIN
    assert figure.rows[1].y > figure.rows[0].y
    assert figure.height > figure.rows[-1].y


def test_the_reference_row_is_flagged(result):
    figure = build_figure(result)
    assert figure.rows[1].is_reference  # cluster A, drawn second
    assert not figure.rows[0].is_reference


def test_every_gene_becomes_one_arrow(result):
    figure = build_figure(result)
    for row, cluster in zip(figure.rows, result.ordered_clusters()):
        assert len(row.arrows) == len(cluster.genes)


def test_arrows_keep_contig_order(result):
    """3_Draw.pl keyed arrows by rounded pixel and then sorted those keys as strings."""
    figure = build_figure(result)
    ids = [arrow.gene_id for arrow in figure.rows[1].arrows]
    assert ids == [gene.id for gene in result.cluster("A").genes]


# ---------------------------------------------------------------------------
# centring and scale
# ---------------------------------------------------------------------------


def test_the_anchor_is_centred_in_every_row(result):
    figure = build_figure(result)
    centre = figure.track_width / 2.0

    for row in figure.rows:
        anchor = next(a for a in row.arrows if a.is_anchor)
        midpoint = (min(xs(anchor)) + max(xs(anchor))) / 2.0
        assert midpoint == pytest.approx(centre, abs=0.6)


def test_one_base_pair_is_the_same_width_in_every_row(result):
    figure = build_figure(result)
    assert figure.bp_per_pixel > 0

    widths = []
    for row in figure.rows:
        anchor = next(a for a in row.arrows if a.is_anchor)
        widths.append(max(xs(anchor)) - min(xs(anchor)))
    assert widths[0] == pytest.approx(widths[1], abs=0.1)


def test_arrows_stay_inside_the_track(result):
    figure = build_figure(result)
    for row in figure.rows:
        for arrow in row.arrows:
            assert min(xs(arrow)) >= -0.5
            assert max(xs(arrow)) <= figure.track_width + 0.5


def test_a_tiny_gene_is_still_drawn(result):
    """A 90 bp CDS across a 20 kb window is a fraction of a pixel wide."""
    tiny = result.model_copy(deep=True)
    gene = gene_of(tiny, "B", 2)
    object.__setattr__(gene, "start", 2001)
    object.__setattr__(gene, "end", 2003)

    arrow = row_of(build_figure(tiny), "B").arrows[2]
    assert max(xs(arrow)) - min(xs(arrow)) >= MIN_ARROW_WIDTH - 0.01


# ---------------------------------------------------------------------------
# mirroring (3_Draw.pl's $DirCont)
# ---------------------------------------------------------------------------


def test_a_plus_strand_anchor_is_not_mirrored(result):
    figure = build_figure(result)
    assert not figure.rows[0].mirrored
    assert next(a for a in figure.rows[0].arrows if a.is_anchor).strand == "+"


def test_a_minus_strand_anchor_mirrors_its_row(result):
    """So the query arrow points right in every row, and rows can be compared."""
    flipped = result.model_copy(deep=True)
    object.__setattr__(gene_of(flipped, "B", 0), "strand", -1)

    row = row_of(build_figure(flipped), "B")

    assert row.mirrored
    drawn = next(a for a in row.arrows if a.is_anchor)
    assert drawn.strand == "+"  # drawn pointing right ...
    assert drawn.genomic_strand == "-"  # ... but its true strand is preserved


def test_mirroring_reverses_the_order_of_neighbours_on_screen(result):
    flipped = result.model_copy(deep=True)
    object.__setattr__(gene_of(flipped, "B", 0), "strand", -1)

    upright = row_of(build_figure(result), "B")
    mirrored = row_of(build_figure(flipped), "B")

    # The third gene sits to the right of the anchor normally, to its left when mirrored.
    assert min(xs(upright.arrows[2])) > max(xs(upright.arrows[0]))
    assert max(xs(mirrored.arrows[2])) < min(xs(mirrored.arrows[0]))


def test_mirroring_keeps_the_anchor_centred(result):
    flipped = result.model_copy(deep=True)
    object.__setattr__(gene_of(flipped, "B", 0), "strand", -1)

    figure = build_figure(flipped)
    row = row_of(figure, "B")
    anchor = next(a for a in row.arrows if a.is_anchor)
    midpoint = (min(xs(anchor)) + max(xs(anchor))) / 2.0
    assert midpoint == pytest.approx(figure.track_width / 2.0, abs=0.6)


def test_an_unmirrored_row_keeps_its_genomic_strand(result):
    figure = build_figure(result)
    row = row_of(figure, "B")
    assert all(a.strand == a.genomic_strand for a in row.arrows)


# ---------------------------------------------------------------------------
# arrow shape
# ---------------------------------------------------------------------------


def test_an_arrow_is_a_five_point_polygon(result):
    figure = build_figure(result)
    assert len(points_of(row_of(figure, "B").arrows[0])) == 5


def test_the_arrow_head_points_along_the_strand(result):
    figure = build_figure(result)
    row = row_of(figure, "B")
    tip = max(points_of(row.arrows[0]), key=lambda p: p[0])
    assert tip[1] == pytest.approx(row.y)  # the point is on the centreline


def test_a_minus_strand_gene_points_left(result):
    reversed_ = result.model_copy(deep=True)
    object.__setattr__(gene_of(reversed_, "B", 2), "strand", -1)

    figure = build_figure(reversed_)
    row = row_of(figure, "B")
    tip = min(points_of(row.arrows[2]), key=lambda p: p[0])
    assert tip[1] == pytest.approx(row.y)


def test_the_arrow_is_the_right_height(result):
    figure = build_figure(result)
    ys = [y for _, y in points_of(row_of(figure, "B").arrows[0])]
    assert max(ys) - min(ys) == pytest.approx(ARROW_HEIGHT)


def test_a_short_gene_shrinks_its_head_rather_than_inverting(result):
    tiny = result.model_copy(deep=True)
    object.__setattr__(gene_of(tiny, "B", 2), "start", 2001)
    object.__setattr__(gene_of(tiny, "B", 2), "end", 2003)

    arrow = row_of(build_figure(tiny), "B").arrows[2]
    assert min(xs(arrow)) <= max(xs(arrow))  # no negative-width body


# ---------------------------------------------------------------------------
# the tree
# ---------------------------------------------------------------------------


def test_a_tree_is_laid_out_when_one_was_inferred(result):
    figure = build_figure(result)
    assert figure.has_tree
    assert figure.segments


def test_every_tip_lands_on_the_row_it_labels(result):
    """nw_display spaced leaves 40px apart and hoped they matched the arrow rows."""
    figure = build_figure(result)
    row_ys = {row.y for row in figure.rows}

    horizontal = [s for s in figure.segments if s.y1 == s.y2]
    tip_ys = {s.y1 for s in horizontal}
    assert row_ys <= tip_ys


def test_tips_follow_tip_labels_not_leaf_order(result):
    """The whole reason `tip_labels` exists.

    Here the Newick lists A before B while the rows run B then A. Placing tip *i* at
    row *i* -- which is what `nw_display -v 40` effectively did, and what zipping
    `leaf_order(newick)` against `order` would do -- puts every tip on the wrong row.
    The branch lengths differ, so each tip's horizontal segment is identifiable by
    where it ends.
    """
    swapped = result.model_copy(
        update={
            "newick": "(Organism_A:0.1,Organism_B:0.2);",
            "tip_labels": {"Organism_A": "A", "Organism_B": "B"},
        }
    )
    figure = build_figure(swapped)
    tips = {round(s.x2, 1): s.y1 for s in figure.segments if s.y1 == s.y2}

    # B has the longer branch, so its tip reaches the full panel width.
    assert tips[round(figure.tree_width, 1)] == pytest.approx(row_of(figure, "B").y)
    assert tips[round(figure.tree_width / 2.0, 1)] == pytest.approx(row_of(figure, "A").y)


def test_the_tree_stays_within_its_panel(result):
    figure = build_figure(result)
    for segment in figure.segments:
        assert 0 <= segment.x1 <= figure.tree_width + 0.01
        assert 0 <= segment.x2 <= figure.tree_width + 0.01


def test_no_tree_means_no_segments(result):
    treeless = result.model_copy(update={"newick": None, "tip_labels": {}})
    figure = build_figure(treeless)

    assert not figure.has_tree
    assert figure.segments == []
    assert figure.rows  # the arrows are still drawn


def test_a_tree_without_tip_labels_is_not_guessed_at(result):
    """Zipping leaf order against row order would silently misalign the rows."""
    unmapped = result.model_copy(update={"tip_labels": {}})
    assert build_figure(unmapped).segments == []


def test_a_cladogram_is_laid_out_when_branch_lengths_are_absent(result):
    unlengthed = result.model_copy(update={"newick": "(Organism_B,Organism_A);"})
    figure = build_figure(unlengthed)

    assert figure.has_tree
    assert max(s.x2 for s in figure.segments) == pytest.approx(figure.tree_width)


def test_a_tip_absent_from_the_tree_leaves_its_row_undrawn(result):
    """Stage 4 appends such a cluster and warns; the tree simply has no tip for it."""
    partial = result.model_copy(
        update={"newick": "(Organism_A:0.1);", "tip_labels": {"Organism_A": "A"}}
    )
    figure = build_figure(partial)

    row_a = next(r for r in figure.rows if r.cluster_id == "A")
    tip_ys = {s.y1 for s in figure.segments if s.y1 == s.y2}
    assert tip_ys == {row_a.y}
    assert len(figure.rows) == 2  # both rows still drawn


# ---------------------------------------------------------------------------
# panels: the horizontal geometry html.py and svg.py share
# ---------------------------------------------------------------------------


def test_the_panels_run_tree_then_labels_then_track(result):
    panel = panels(build_figure(result))

    assert panel.tree_x < panel.label_x < panel.track_x
    assert panel.label_x == pytest.approx(build_figure(result).tree_width + GUTTER)


def test_a_treeless_run_reclaims_the_trees_column(result):
    treeless = build_figure(result.model_copy(update={"newick": None, "tip_labels": {}}))
    panel = panels(treeless)

    assert not treeless.has_tree
    assert panel.label_x == 0.0
    assert panel.width < panels(build_figure(result)).width


def test_short_labels_do_not_shrink_the_label_column_below_its_floor(result):
    terse = result.model_copy(deep=True)
    for cluster in terse.clusters:
        object.__setattr__(cluster, "label", "A")

    assert panels(build_figure(terse)).label_width == LABEL_WIDTH


def test_the_label_column_grows_to_fit_the_longest_name(result):
    """`Streptomyces flavotricini JNXV01` overruns any width chosen in advance."""
    verbose = result.model_copy(deep=True)
    object.__setattr__(verbose.clusters[0], "label", "Streptomyces flavotricini JNXV01")

    panel = panels(build_figure(verbose))
    assert LABEL_WIDTH < panel.label_width <= MAX_LABEL_WIDTH


def test_a_pathological_name_is_clamped_rather_than_shoving_the_track_off_the_page(result):
    absurd = result.model_copy(deep=True)
    object.__setattr__(absurd.clusters[0], "label", "Streptomyces " * 40)

    assert panels(build_figure(absurd)).label_width == MAX_LABEL_WIDTH
