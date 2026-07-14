"""report.html: self-contained, offline, and faithful to the result it renders."""

from __future__ import annotations

import functools
import re
from html import escape as _escape
from html.parser import HTMLParser
from types import SimpleNamespace
from xml.etree import ElementTree

import pytest

from corason.report.html import _fasta_record, render, write_html
from corason.report.layout import build_figure, reading_notes
from corason.report.svg import render_svg

escape = functools.partial(_escape, quote=True)
"""Both renderers escape with ``quote=True``, so `query's` reaches the page as `query&#x27;s`."""


class Collector(HTMLParser):
    """Enough of a parser to assert on tags and attributes without a dependency."""

    def __init__(self) -> None:
        super().__init__()
        self.tags: list[tuple[str, dict[str, str]]] = []

    def handle_starttag(self, tag, attrs):
        self.tags.append((tag, dict(attrs)))

    handle_startendtag = handle_starttag

    def of(self, tag: str) -> list[dict[str, str]]:
        return [attrs for name, attrs in self.tags if name == tag]

    def with_class(self, tag: str, klass: str) -> list[dict[str, str]]:
        return [a for a in self.of(tag) if klass in a.get("class", "").split()]


@pytest.fixture()
def page(result) -> str:
    return render(result)


@pytest.fixture()
def parsed(page) -> Collector:
    collector = Collector()
    collector.feed(page)
    return collector


# ---------------------------------------------------------------------------
# self-containment
# ---------------------------------------------------------------------------


def test_the_page_is_valid_enough_to_parse(page):
    assert page.startswith("<!doctype html>")
    assert page.rstrip().endswith("</html>")


def test_nothing_is_fetched_from_the_network(page):
    """It must open from a USB stick on a machine that has never seen the internet.

    Nothing may *load* from the network: no subresource, no `@import`, no `url(http…)`.
    An `<a href>` is not a load — the DOI link in the footer is followed only if a reader
    clicks it — so anchors are exempt, and only anchors.
    """
    assert not re.search(r"<(script|link|img|iframe)[^>]*\s(src|href)=", page)
    assert "@import" not in page
    assert not re.search(r"url\(\s*['\"]?https?:", page)

    anchors = set(re.findall(r'<a[^>]*\shref="(https?://[^"]+)"', page))
    urls = set(re.findall(r"https?://[^\s\"']+", page))
    assert urls - anchors == {"http://www.w3.org/2000/svg"}


def test_the_styles_and_script_are_inlined(parsed):
    assert parsed.of("style")
    assert parsed.of("script")


def test_the_page_declares_its_encoding_and_viewport(parsed):
    metas = parsed.of("meta")
    assert any(m.get("charset") == "utf-8" for m in metas)
    assert any(m.get("name") == "viewport" for m in metas)


# ---------------------------------------------------------------------------
# the figure
# ---------------------------------------------------------------------------


def test_the_svg_is_well_formed(page):
    svg = re.search(r"<svg id=\"figure\".*?</svg>", page, re.S)
    assert svg
    ElementTree.fromstring(svg.group(0))  # raises on malformed XML


def test_one_polygon_per_gene(parsed, result):
    genes = parsed.with_class("polygon", "gene")
    assert len(genes) == sum(len(c.genes) for c in result.clusters)


def test_every_arrow_carries_what_the_tooltip_needs(parsed):
    for arrow in parsed.with_class("polygon", "gene"):
        assert arrow["points"].count(",") == 5
        for key in ("data-gene", "data-product", "data-organism", "data-contig"):
            assert arrow[key]
        assert arrow["fill"].startswith("#")


def test_the_anchor_arrow_is_marked(parsed, result):
    anchors = [a for a in parsed.with_class("polygon", "gene") if a.get("data-anchor")]
    assert len(anchors) == len(result.clusters)
    assert all("anchor" in a["class"] for a in anchors)


def test_a_gene_without_a_family_carries_no_family_attribute(parsed):
    unassigned = [
        a for a in parsed.with_class("polygon", "gene") if not a.get("data-family")
    ]
    assert unassigned
    assert all(not a.get("data-identity") for a in unassigned)


def test_rows_are_labelled_and_ordered(page, result):
    """The label of the first row must appear before the label of the second."""
    first, second = (result.cluster(cid).label for cid in result.order)
    assert page.index(f">{first}<") < page.index(f">{second}<")


def test_the_tree_is_drawn_beside_the_rows(parsed):
    assert parsed.of("line")
    assert parsed.with_class("g", "tree")


def test_a_run_without_a_tree_omits_the_panel(result):
    treeless = result.model_copy(update={"newick": None, "tip_labels": {}})
    collector = Collector()
    collector.feed(render(treeless))

    assert not collector.with_class("g", "tree")
    assert collector.with_class("polygon", "gene")  # the arrows survive


def test_the_ordering_method_is_stated(page, result):
    assert result.order_method in page
    assert "concatenated core orthogroups" in page


def test_a_bitscore_ordering_says_nothing_aligned(result):
    fallback = result.model_copy(
        update={"order_method": "bitscore", "newick": None, "tip_labels": {}}
    )
    assert "nothing aligned" in render(fallback)


# ---------------------------------------------------------------------------
# things a reader must not miss
# ---------------------------------------------------------------------------


def test_a_truncated_row_is_flagged(result):
    truncated = result.model_copy(deep=True)
    object.__setattr__(truncated.clusters[0], "truncated", True)
    assert "truncated at a contig edge" in render(truncated)


def test_a_mirrored_row_is_flagged(result):
    flipped = result.model_copy(deep=True)
    anchor = next(c for c in flipped.clusters if c.id == "B").genes[0]
    object.__setattr__(anchor, "strand", -1)
    assert "minus strand" in render(flipped)


def test_an_untruncated_unmirrored_run_shows_no_flags(page):
    assert "truncated at a contig edge" not in page
    assert "minus strand" not in page


# ---------------------------------------------------------------------------
# how to read the figure
# ---------------------------------------------------------------------------


def test_the_key_explains_the_figure(page):
    assert '<ul class="key">' in page
    assert "Arrow opacity encodes percent identity" in page
    assert escape("A dark outline marks the query's homolog") in page
    assert "reference cluster, whose genes define the families, is labelled in bold" in page


def test_the_key_and_the_svg_say_the_same_thing(result):
    """report.html and figure.svg explain one figure; they may not describe it differently.

    Both render `layout.reading_notes`, so this fails the moment either grows a private
    copy of the wording.
    """
    notes = reading_notes(build_figure(result), result)
    assert notes

    page, drawing = render(result), render_svg(result)
    for _, sentence in notes:
        assert escape(sentence) in page
        assert escape(sentence) in drawing


def test_the_key_only_explains_marks_that_appear(result):
    """A glyph explained but never drawn teaches the reader to hunt for nothing."""
    flipped = result.model_copy(deep=True)
    object.__setattr__(flipped.clusters[0], "truncated", True)

    assert "Neighbourhood truncated at a contig edge." not in render(result)
    assert "Neighbourhood truncated at a contig edge." in render(flipped)


def test_warnings_are_on_the_page(page):
    assert "Warnings (1)" in page
    assert "lower --min-shared-families" in page


def test_warnings_are_collapsed_but_present(parsed, page):
    """Collapsed, not omitted: the caveats travel with the file, and Ctrl+F finds them."""
    assert parsed.with_class("section", "warnings")
    assert parsed.of("details")
    assert parsed.of("summary")
    assert "open" not in parsed.of("details")[0]


def test_a_run_without_warnings_has_no_disclosure(result):
    """The footer's BibTeX is a <details> too, so name the warnings section explicitly."""
    clean = result.model_copy(update={"warnings": []})
    assert 'class="warnings"' not in render(clean)


# ---------------------------------------------------------------------------
# the theme toggle
# ---------------------------------------------------------------------------


def test_the_three_theme_choices_are_offered(parsed):
    buttons = parsed.with_class("button", "theme-btn")
    assert [b["data-theme-choice"] for b in buttons] == ["light", "auto", "dark"]
    assert all(b["aria-pressed"] == "false" for b in buttons)


def test_auto_is_the_absence_of_an_override(page):
    """An untouched page must still follow the OS, so `auto` writes no data-theme."""
    assert "prefers-color-scheme: dark" in page
    assert ':root:not([data-theme="light"])' in page
    assert ':root[data-theme="dark"]' in page


def test_the_dark_override_outranks_the_media_query(page):
    """Equal specificity, so source order decides: the explicit rule must come last."""
    media = page.index(':root:not([data-theme="light"])')
    override = page.index(':root[data-theme="dark"] {')
    assert media < override


def test_the_stored_theme_is_applied_before_the_body_paints(page):
    """A boot script in <head>, or a dark-mode reader gets a white flash on every open."""
    boot = page.index("corason-theme")
    body = page.index("<body>")
    assert boot < body


def test_dropped_clusters_are_named(page):
    assert "Clusters not shown (1)" in page
    assert "Organism C" in page


def test_a_dropped_cluster_is_identified_by_its_anchor_not_its_cluster_id(page, result):
    """`C__C_g0` prefixes the anchor with a genome id the organism column already shows.

    The anchor is the query's homolog: the one identifier a reader can look up in their
    own annotation of that genome.
    """
    dropped = result.dropped[0]
    assert dropped.cluster_id != dropped.anchor_id  # or the test proves nothing
    assert f"<td><code>{dropped.anchor_id}</code></td>" in page
    assert f"<td>{dropped.cluster_id}</td>" not in page


# ---------------------------------------------------------------------------
# protein sequences
# ---------------------------------------------------------------------------


def fasta_of(page: str) -> str:
    return page[page.index('<section class="sequences"') : page.index("<footer")]


def test_every_translated_gene_appears_once_as_fasta(page, result):
    block = fasta_of(page)
    genes = [g for c in result.clusters for g in c.genes if g.translation]
    assert genes  # the fixture must actually carry sequences, or this proves nothing

    for gene in genes:
        assert block.count(f"&gt;{gene.id} ") == 1


@pytest.mark.parametrize("length", [1, 59, 60, 61, 120, 1365])
def test_the_fasta_is_wrapped_at_sixty_residues(length):
    """Every parser expects it, and an unwrapped 1,365 aa line breaks the layout."""
    gene = SimpleNamespace(id="peg.1", product="an enzyme", translation="M" * length)
    header, *lines = _fasta_record(gene).split("\n")

    assert header == ">peg.1 an enzyme"
    assert "".join(lines) == gene.translation
    assert all(len(line) == 60 for line in lines[:-1])
    assert 0 < len(lines[-1]) <= 60


def test_a_gene_without_a_translation_is_skipped(result):
    """`>id` with an empty body is not FASTA, and no parser agrees on what it means."""
    bare = result.model_copy(deep=True)
    silent = bare.clusters[0].genes[0]
    object.__setattr__(silent, "translation", "")

    block = fasta_of(render(bare))
    assert f"&gt;{silent.id} " not in block
    assert f"&gt;{bare.clusters[0].genes[1].id} " in block  # its neighbours survive


def test_the_appendix_holds_the_only_copy_of_the_residues(result):
    """The inspector indexes this DOM; a second copy on the arrows would be dead weight."""
    unique = "WWYYCCMMHH" * 6  # 60 residues that appear nowhere else in the fixture
    tagged = result.model_copy(deep=True)
    gene = tagged.clusters[0].genes[0]
    object.__setattr__(gene, "translation", unique)

    page = render(tagged)
    assert 'class="sequences"' in page
    assert "Protein sequences (" in page
    assert page.count(unique) == 1
    assert f'data-seq="{unique}"' not in page


def test_the_inspector_starts_hidden_and_empty(parsed, page):
    inspector = [s for s in parsed.of("section") if s.get("id") == "inspector"]
    assert len(inspector) == 1
    assert "hidden" in inspector[0]
    assert '<pre class="fasta" id="inspector-seq"></pre>' in page


def test_clicking_a_gene_still_highlights_its_family(page):
    """Inspecting is additive: the figure's core interaction must survive."""
    assert "select(gene.getAttribute('data-family') || null);" in page
    assert "inspect(gene);" in page


# ---------------------------------------------------------------------------
# how to cite
# ---------------------------------------------------------------------------


def test_the_article_is_cited_with_its_verified_metadata(page):
    """Checked against Crossref. The print issue is 2020; it appeared online in 2019."""
    assert "How to cite" in page
    assert "A computational framework to explore large-scale biosynthetic diversity" in page
    assert "Nat. Chem. Biol. 16, 60–68 (2020)." in page
    assert "10.1038/s41589-019-0400-9" in page
    assert "2019)" not in page


def test_the_doi_is_a_link_that_opens_safely(parsed):
    doi = [a for a in parsed.of("a") if "doi.org" in a.get("href", "")]
    assert len(doi) == 1
    assert doi[0]["href"] == "https://doi.org/10.1038/s41589-019-0400-9"
    assert "noopener" in doi[0]["rel"]


def footer_of(page: str) -> str:
    return page[page.index("<footer") :]


def test_both_citation_formats_are_copyable(page):
    footer = footer_of(page)
    targets = set(re.findall(r'data-copy="([^"]+)"', footer))
    assert targets == {"citation-text", "bibtex-text"}
    for target in targets:  # every button must have something to copy
        assert f'id="{target}"' in page


def test_every_copy_button_on_the_page_points_at_a_real_element(page, parsed):
    """Sequences, the inspector, and the footer all use `.copy`; none may dangle."""
    buttons = parsed.with_class("button", "copy")
    assert len(buttons) > 2
    ids = set(re.findall(r'id="([^"]+)"', page))
    assert {b["data-copy"] for b in buttons} <= ids


def test_the_bibtex_entry_names_every_author(page):
    """Twenty authors, in order: a truncated author list is a wrong citation.

    Parsed out of the rendered page rather than matched as a substring, so prose
    elsewhere containing " and " cannot satisfy it.
    """
    assert "@article{navarromunoz2020computational," in page
    start = page.index("@article{")
    entry = page[start : page.index("</pre>", start)]
    authors = re.search(r"author\s*=\s*\{(.*?)\},", entry, re.S).group(1)
    names = re.split(r"\s+and\s+", authors.strip())

    assert len(names) == 20
    assert names[0] == "Navarro-Muñoz, Jorge C."
    assert names[-1] == "Medema, Marnix H."
    assert all("," in name for name in names)  # every entry is "Family, Given"


def test_the_backends_are_recorded(page):
    assert "BLAST+" in page
    assert "2.16.0" in page


# ---------------------------------------------------------------------------
# the legend
# ---------------------------------------------------------------------------


def test_the_legend_lists_every_family(parsed, result):
    swatches = parsed.with_class("button", "swatch")
    assert len(swatches) == len(result.families)
    assert {s["data-family"] for s in swatches} == {str(f.id) for f in result.families}


def test_a_family_present_in_every_cluster_is_marked_core(parsed):
    swatches = parsed.with_class("button", "swatch")
    core = [s for s in swatches if "core" in s["class"].split()]
    assert len(core) == 2  # both families sit in both surviving clusters


def test_the_legend_explains_the_interaction(page):
    assert "Click a family" in page
    assert "Escape" in page


# ---------------------------------------------------------------------------
# escaping
# ---------------------------------------------------------------------------


def test_a_product_containing_markup_is_escaped(result):
    nasty = result.model_copy(deep=True)
    gene = next(c for c in nasty.clusters if c.id == "A").genes[0]
    object.__setattr__(gene, "product", '<script>alert("x")</script>')

    page = render(nasty)
    assert "<script>alert" not in page
    assert "&lt;script&gt;" in page


def test_an_organism_name_with_a_quote_does_not_break_an_attribute(result):
    nasty = result.model_copy(deep=True)
    object.__setattr__(nasty.clusters[0], "organism", 'Strep "odd" sp.')

    collector = Collector()
    collector.feed(render(nasty))
    organisms = {a["data-organism"] for a in collector.with_class("polygon", "gene")}
    assert 'Strep "odd" sp.' in organisms


def test_a_label_with_an_ampersand_survives(result):
    amp = result.model_copy(deep=True)
    object.__setattr__(amp.clusters[0], "label", "Strep A & B")

    page = render(amp)
    assert "A &amp; B" in page
    assert "A & B" not in page


# ---------------------------------------------------------------------------
# writing
# ---------------------------------------------------------------------------


def test_write_html_reports_its_path(result, tmp_path):
    written = write_html(result, tmp_path)
    path, note = written[0]

    assert (tmp_path / "report.html").is_file()
    assert path.endswith("report.html")
    assert note


def test_the_written_file_is_the_rendered_page(result, tmp_path):
    write_html(result, tmp_path)
    assert (tmp_path / "report.html").read_text(encoding="utf-8") == render(result)
