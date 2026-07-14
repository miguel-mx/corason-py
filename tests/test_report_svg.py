"""figure.svg: standalone, well-formed, editable, and honest about what it draws."""

from __future__ import annotations

import re
from xml.etree import ElementTree

import pytest

from corason.report.svg import (
    INK,
    _bp_label,
    _nice_bp,
    render_svg,
    write_svg,
)

SVG = "http://www.w3.org/2000/svg"


def parse(document: str) -> ElementTree.Element:
    return ElementTree.fromstring(document)


def find(root: ElementTree.Element, tag: str) -> list[ElementTree.Element]:
    return root.findall(f".//{{{SVG}}}{tag}")


def group(root: ElementTree.Element, klass: str) -> list[ElementTree.Element]:
    return [g for g in find(root, "g") if g.get("class") == klass]


def texts(root: ElementTree.Element) -> list[str]:
    return [t.text for t in find(root, "text") if t.text]


@pytest.fixture()
def document(result) -> str:
    return render_svg(result)


@pytest.fixture()
def root(document) -> ElementTree.Element:
    return parse(document)


# ---------------------------------------------------------------------------
# a standalone document
# ---------------------------------------------------------------------------


def test_it_is_a_well_formed_standalone_svg(document, root):
    assert document.startswith('<?xml version="1.0" encoding="UTF-8"?>')
    assert root.tag == f"{{{SVG}}}svg"


def test_the_canvas_is_whole_pixels_and_matches_the_viewbox(root):
    width, height = root.get("width"), root.get("height")
    assert root.get("viewBox") == f"0 0 {width} {height}"
    assert width.isdigit() and height.isdigit()  # no fractional canvas to crop a descender


def test_nothing_is_fetched_and_nothing_is_scripted(document):
    """It must survive a publisher's asset pipeline, which strips scripts and CSS."""
    assert "<script" not in document
    assert "<style" not in document
    assert "@import" not in document
    assert set(re.findall(r"https?://[^\s\"']+", document)) == {SVG}


def test_the_document_names_itself_for_a_screen_reader(root, result):
    title = find(root, "title")[0].text
    desc = find(root, "desc")[0].text
    assert result.query_id in title
    assert result.version in desc


def test_the_same_result_renders_the_same_bytes(result):
    """No timestamp and no rand(): the file can be committed and diffed."""
    assert render_svg(result) == render_svg(result)


def test_the_background_is_white_by_default_and_omittable(result, root):
    assert find(root, "rect")[0].get("fill") == "#ffffff"

    transparent = parse(render_svg(result, background=None))
    rects = find(transparent, "rect")
    assert all(rect.get("width") != root.get("width") for rect in rects)


# ---------------------------------------------------------------------------
# the arrows
# ---------------------------------------------------------------------------


def test_one_polygon_per_gene(root, result):
    assert len(find(root, "polygon")) == sum(len(c.genes) for c in result.clusters)


def test_every_arrow_carries_its_own_colour_rather_than_a_css_class(root):
    for arrow in find(root, "polygon"):
        assert arrow.get("fill").startswith("#")
        assert arrow.get("stroke").startswith("#")
        assert arrow.get("fill-opacity")


def test_every_arrow_has_a_title_child_not_a_title_attribute(root):
    """``3_Draw.pl`` emitted ``title=`` attributes, which mean nothing in SVG, then
    rewrote them with two ``perl -p -i -e`` passes over its own output."""
    arrows = find(root, "polygon")
    assert arrows
    for arrow in arrows:
        assert arrow.get("title") is None
        assert len(arrow.findall(f"{{{SVG}}}title")) == 1


def test_a_gene_title_names_it_and_places_it(root):
    titles = [t.text for t in find(root, "title")]
    assert any("A_g0" in t and "1..900 (+)" in t for t in titles)


def test_the_anchor_arrow_is_outlined_in_ink(root, result):
    anchors = [a for a in find(root, "polygon") if a.get("stroke") == INK]
    assert len(anchors) == len(result.clusters)
    assert all(float(a.get("stroke-width")) > 2 for a in anchors)


def test_a_gene_with_no_family_says_so_rather_than_going_silent(root):
    titles = [t.text for t in find(root, "title")]
    assert any("no homolog in the reference cluster" in t for t in titles)


def test_rows_are_drawn_top_to_bottom_in_the_result_order(document, result):
    first, second = (result.cluster(cid).label for cid in result.order)
    assert document.index(f">{first}<") < document.index(f">{second}<")


# ---------------------------------------------------------------------------
# the tree
# ---------------------------------------------------------------------------


def test_the_tree_is_drawn_beside_the_rows(root):
    assert group(root, "tree")
    assert find(root, "line")


def test_a_run_without_a_tree_omits_the_panel_and_narrows_the_canvas(result, root):
    treeless = parse(render_svg(result.model_copy(update={"newick": None, "tip_labels": {}})))

    assert not group(treeless, "tree")
    assert find(treeless, "polygon")  # the arrows survive
    assert int(treeless.get("width")) < int(root.get("width"))


# ---------------------------------------------------------------------------
# the scale bar
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    ("target", "expected"),
    [(653.0, 500.0), (1100.0, 1000.0), (8700.0, 10000.0), (3.0, 2.0), (0.0, 1.0)],
)
def test_the_bar_snaps_to_a_round_number(target, expected):
    assert _nice_bp(target) == expected


@pytest.mark.parametrize(
    ("span", "label"), [(500.0, "500 bp"), (1000.0, "1 kb"), (10000.0, "10 kb")]
)
def test_the_bar_is_labelled_in_the_larger_unit(span, label):
    assert _bp_label(span) == label


def test_the_figure_carries_a_scale_bar(root):
    """``--rescale`` left the reader no way to recover how many bp a pixel was worth."""
    bar = group(root, "scale")
    assert len(bar) == 1
    assert bar[0].findall(f"{{{SVG}}}text")[0].text.endswith("bp")


# ---------------------------------------------------------------------------
# things a reader must not miss
# ---------------------------------------------------------------------------


def test_the_reference_row_is_the_only_bold_label(root, result):
    labels = [t for t in find(root, "text") if t.text in {c.label for c in result.clusters}]
    bold = [t for t in labels if t.get("font-weight")]
    assert len(bold) == 1
    assert bold[0].text == result.cluster(result.reference_cluster_id).label


def test_an_untruncated_unmirrored_run_draws_no_marks(root, document):
    assert not group(root, "flag")
    assert "truncated at a contig edge" not in document


def test_a_truncated_row_is_marked_and_the_mark_is_explained(result):
    truncated = result.model_copy(deep=True)
    object.__setattr__(truncated.clusters[0], "truncated", True)

    root = parse(render_svg(truncated))
    assert len(group(root, "flag")) == 2  # one on the row, one keying the note
    assert "Neighbourhood truncated at a contig edge." in texts(root)


def test_a_mirrored_row_is_marked_and_the_mark_is_explained(result):
    flipped = result.model_copy(deep=True)
    anchor = next(c for c in flipped.clusters if c.id == "B").genes[0]
    object.__setattr__(anchor, "strand", -1)

    root = parse(render_svg(flipped))
    assert len(group(root, "flag")) == 2
    assert "Row mirrored: the query hit lies on the minus strand." in texts(root)


def test_the_marks_are_drawn_not_typed(result):
    """U+21C4 and U+21AF are absent from Helvetica; a tofu box would reach the typesetter."""
    marked = result.model_copy(deep=True)
    object.__setattr__(marked.clusters[0], "truncated", True)
    object.__setattr__(next(c for c in marked.clusters if c.id == "B").genes[0], "strand", -1)

    document = render_svg(marked)
    assert len(group(parse(document), "flag")) == 4  # two rows, two legend keys
    assert "⇄" not in document and "↯" not in document
    assert find(parse(document), "path")


# ---------------------------------------------------------------------------
# the legend
# ---------------------------------------------------------------------------


def test_the_legend_lists_every_family_with_its_colour(root, result):
    families = group(root, "family")
    assert len(families) == len(result.families)

    fills = {f.findall(f"{{{SVG}}}rect")[0].get("fill") for f in families}
    assert fills == {f.fill for f in result.families}


def test_the_legend_explains_how_to_read_an_arrow(root):
    notes = " ".join(texts(root))
    assert "Arrow opacity encodes percent identity" in notes
    assert "dark outline marks the query's homolog" in notes
    assert "labelled in bold" in notes


def test_a_long_product_is_truncated_rather_than_overrunning_its_column(result):
    verbose = result.model_copy(deep=True)
    object.__setattr__(verbose.families[0], "product", "hypothetical protein " * 12)

    assert "…" in render_svg(verbose)


def test_a_long_organism_label_is_truncated_rather_than_running_across_the_tree(result):
    verbose = result.model_copy(deep=True)
    object.__setattr__(verbose.clusters[0], "label", "Streptomyces " * 20)

    labels = [t.text for t in find(parse(render_svg(verbose)), "text")]
    assert any(t and t.endswith("…") for t in labels)


# ---------------------------------------------------------------------------
# escaping
# ---------------------------------------------------------------------------


def test_a_product_containing_markup_cannot_break_the_document(result):
    nasty = result.model_copy(deep=True)
    gene = next(c for c in nasty.clusters if c.id == "A").genes[0]
    object.__setattr__(gene, "product", '<script>alert("x")</script>')

    document = render_svg(nasty)
    assert "<script>" not in document
    titles = [t.text for t in find(parse(document), "title")]
    assert any('<script>alert("x")</script>' in t for t in titles)


def test_a_label_with_an_ampersand_survives_a_round_trip(result):
    amp = result.model_copy(deep=True)
    object.__setattr__(amp.clusters[0], "label", "Strep A & B")

    labels = [t.text for t in find(parse(render_svg(amp)), "text")]
    assert "Strep A & B" in labels


# ---------------------------------------------------------------------------
# writing
# ---------------------------------------------------------------------------


def test_write_svg_reports_its_path(result, tmp_path):
    path, note = write_svg(result, tmp_path)[0]

    assert (tmp_path / "figure.svg").is_file()
    assert path.endswith("figure.svg")
    assert note


def test_the_written_file_is_the_rendered_document(result, tmp_path):
    write_svg(result, tmp_path)
    assert (tmp_path / "figure.svg").read_text(encoding="utf-8") == render_svg(result)
