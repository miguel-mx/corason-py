"""``report.html`` -- a self-contained, offline replacement for the SVG.

The contract asks for a better output than ``Contextos.svg``. What the Perl produced was
a fixed-width raster of arrows beside a tree rendered by ``nw_display``, with the two
panels laid out by guesswork: ``3_Draw.pl`` scaled the arrows by ``--rescale`` (default
85000 bp across the canvas) while ``nw_display -v 40`` spaced the tree's leaves 40 pixels
apart, and nothing guaranteed a leaf landed on the row it labelled.

This report keeps the same two panels and makes them share one coordinate system: both
are generated from :mod:`corason.report.layout`, so tip *i* of the dendrogram sits at the
centre of row *i* of the arrow diagram by construction.

What it adds over the SVG:

* hovering a gene names it, its product, its coordinates, and its identity to the
  reference cluster;
* clicking a gene -- or a swatch in the legend -- highlights that gene family across
  every row at once, which is the question the figure exists to answer and the one the
  static image could not be asked;
* the reference row, truncated neighbourhoods, and mirrored rows are marked, so a reader
  is not silently misled by a cluster that ran off the end of a contig;
* the run's warnings and dropped clusters are on the page, not in a `_Report` file
  nobody opens -- the warnings collapsed, since most runs of a draft assembly emit a
  handful of contig-edge truncations that must be available without being shouted;
* the palette follows the reader's system, and a header toggle overrides it;
* every protein sequence is on the page -- one gene at a time in the inspector a click
  opens, or as plain FASTA in a collapsed appendix -- so BLASTing a neighbour does not
  mean going back to the source annotation.

No CDN, no external stylesheet, no fonts to fetch: the file opens from a USB stick on a
sequencer that has never seen the internet. ``corason.json`` sits beside it and holds
everything the page draws.

``svg.py`` renders the same :class:`~corason.report.layout.Figure` for publication.
"""

from __future__ import annotations

import html as html_escape
import logging
from pathlib import Path

from .layout import MARK_TITLE, Figure, build_figure, panels, reading_notes
from .result import CorasonResult

logger = logging.getLogger(__name__)

_METHOD_NOTE = {
    "core": "rows ordered by a tree of the concatenated core orthogroups",
    "anchor": "no core large enough to concatenate; rows ordered by a tree of the "
    "query's homologs alone",
    "bitscore": "nothing aligned; rows ordered by each cluster's bit score to the query",
}


def write_html(result: CorasonResult, outdir: Path) -> list[tuple[str, str]]:
    """Write ``report.html``. Returns a ``(path, note)`` row for the console summary."""
    path = outdir / "report.html"
    path.write_text(render(result), encoding="utf-8")
    return [(str(path), "self-contained figure; open in any browser")]


def render(result: CorasonResult) -> str:
    """The whole page, as one string."""
    figure = build_figure(result)
    return _PAGE.format(
        title=_esc(f"CORASON — {result.query_id}"),
        css=_CSS,
        boot=_BOOT,
        header=_header(result),
        figure=_figure(result, figure),
        inspector=_inspector(),
        legend=_legend(result),
        details=_details(result),
        sequences=_sequences(result),
        footer=_footer(result),
        script=_SCRIPT,
    )


def _esc(text: object) -> str:
    return html_escape.escape(str(text), quote=True)


# ---------------------------------------------------------------------------
# header
# ---------------------------------------------------------------------------


def _header(result: CorasonResult) -> str:
    stats = result.stats
    facts = [
        ("query", result.query_id),
        ("clusters", f"{stats.clusters_kept} kept of {stats.clusters_found} found"),
        ("genomes", f"{stats.genomes_kept} of {stats.genomes}"),
        ("gene families", stats.gene_families),
        ("core orthogroups", stats.core_orthogroups),
    ]
    if stats.supermatrix_columns:
        facts.append(("supermatrix", f"{stats.supermatrix_columns} columns"))

    items = "".join(
        f'<div class="fact"><dt>{_esc(k)}</dt><dd>{_esc(v)}</dd></div>' for k, v in facts
    )
    note = _METHOD_NOTE.get(result.order_method, result.order_method)
    return (
        f'<header><div class="title"><h1>CORASON</h1>{_theme_toggle()}</div>'
        f'<dl class="facts">{items}</dl>'
        f'<p class="method"><span class="badge">{_esc(result.order_method)}</span>'
        f"{_esc(note)}</p></header>"
    )


_THEMES = [
    ("light", "☀", "Light"),
    ("auto", "◐", "Match the system"),
    ("dark", "☾", "Dark"),
]


def _theme_toggle() -> str:
    """Three states, not two: ``auto`` must stay reachable once a reader leaves it."""
    buttons = "".join(
        f'<button class="theme-btn" type="button" data-theme-choice="{choice}" '
        f'aria-pressed="false" title="{_esc(title)}" aria-label="{_esc(title)}">'
        f"{glyph}</button>"
        for choice, glyph, title in _THEMES
    )
    return f'<div class="theme" role="group" aria-label="Colour theme">{buttons}</div>'


# ---------------------------------------------------------------------------
# the figure
# ---------------------------------------------------------------------------


def _figure(result: CorasonResult, figure: Figure) -> str:
    panel = panels(figure)
    tree_x, label_x, track_x, width = (
        panel.tree_x,
        panel.label_x,
        panel.track_x,
        panel.width,
    )
    label_right = label_x + panel.label_width

    parts = [
        f'<svg id="figure" viewBox="0 0 {width:.0f} {figure.height:.0f}" '
        f'width="{width:.0f}" height="{figure.height:.0f}" '
        'xmlns="http://www.w3.org/2000/svg" role="img" '
        'aria-label="Gene cluster comparison">'
    ]

    if figure.has_tree:
        parts.append(f'<g class="tree" transform="translate({tree_x:.1f},0)">')
        for segment in figure.segments:
            parts.append(
                f'<line x1="{segment.x1:.1f}" y1="{segment.y1:.1f}" '
                f'x2="{segment.x2:.1f}" y2="{segment.y2:.1f}"/>'
            )
        parts.append("</g>")

    for row in figure.rows:
        classes = "row" + (" reference" if row.is_reference else "")
        parts.append(f'<g class="{classes}" data-cluster="{_esc(row.cluster_id)}">')

        parts.append(
            f'<text class="label" x="{label_right:.1f}" y="{row.y:.1f}" '
            f'text-anchor="end" dominant-baseline="central">{_esc(row.label)}</text>'
        )
        parts.append(_row_flags(row, label_right, row.y))

        parts.append(f'<g transform="translate({track_x:.1f},0)">')
        parts.append(
            f'<line class="axis" x1="0" y1="{row.y:.1f}" '
            f'x2="{figure.track_width:.1f}" y2="{row.y:.1f}"/>'
        )
        for arrow in row.arrows:
            parts.append(_arrow_svg(arrow, row))
        parts.append("</g></g>")

    parts.append("</svg>")
    return (
        '<div class="figure-wrap">'
        + "".join(parts)
        + "</div>"
        + _key(figure, result)
        + _tooltip()
    )


_FLAG_GLYPH = {"break": "↯", "mirror": "⇄"}
"""``svg.py`` draws these as paths, because Helvetica lacks U+21AF and U+21C4. A browser
has fallback fonts, so the characters themselves are fine here."""


def _row_flags(row, x: float, y: float) -> str:
    """Marks a reader must not miss: truncation, and a mirrored row."""
    kinds = [k for k, on in (("break", row.truncated), ("mirror", row.mirrored)) if on]
    return "".join(
        f'<text class="flag" x="{x + 10 + index * 13:.1f}" y="{y:.1f}" '
        f'dominant-baseline="central"><title>{_esc(MARK_TITLE[kind])}</title>'
        f"{_FLAG_GLYPH[kind]}</text>"
        for index, kind in enumerate(kinds)
    )


def _key(figure: Figure, result: CorasonResult) -> str:
    """How to read the figure, in the words ``figure.svg`` prints beneath its own.

    The glyphs carry ``<title>`` tooltips, but a mark you must hover to identify is a
    mark you do not know is there. The static export says this outright; so should this.
    """
    notes = reading_notes(figure, result)
    if not notes:
        return ""

    items = []
    for mark, text in notes:
        glyph = f'<span class="glyph">{_FLAG_GLYPH[mark]}</span>' if mark else ""
        items.append(f"<li>{glyph}{_esc(text)}</li>")
    return f'<ul class="key">{"".join(items)}</ul>'


def _arrow_svg(arrow, row) -> str:
    family = "" if arrow.family is None else str(arrow.family)
    identity = "" if arrow.family is None else f"{arrow.identity:.1f}"
    anchor = "1" if arrow.is_anchor else ""
    classes = "gene" + (" anchor" if arrow.is_anchor else "")
    return (
        f'<polygon class="{classes}" points="{arrow.points}" '
        f'fill="{arrow.fill}" stroke="{arrow.stroke}" fill-opacity="{arrow.opacity}" '
        f'data-family="{family}" data-gene="{_esc(arrow.gene_id)}" '
        f'data-product="{_esc(arrow.product)}" data-identity="{identity}" '
        f'data-strand="{arrow.genomic_strand}" data-start="{arrow.start}" '
        f'data-end="{arrow.end}" data-organism="{_esc(row.organism)}" '
        f'data-contig="{_esc(row.contig)}" data-anchor="{anchor}"/>'
    )


def _tooltip() -> str:
    return '<div id="tooltip" role="tooltip" hidden></div>'


# ---------------------------------------------------------------------------
# legend and details
# ---------------------------------------------------------------------------


def _legend(result: CorasonResult) -> str:
    if not result.families:
        return ""
    total = result.stats.clusters_kept
    swatches = []
    for family in result.families:
        core = " core" if family.frequency == total and total else ""
        swatches.append(
            f'<button class="swatch{core}" data-family="{family.id}" '
            f'title="{_esc(family.product)} — in {family.frequency} of {total} clusters">'
            f'<span class="chip" style="background:{family.fill};'
            f'border-color:{family.stroke}"></span>'
            f'<span class="chip-id">{family.id}</span>'
            f'<span class="chip-name">{_esc(family.product)}</span>'
            f'<span class="chip-freq">{family.frequency}/{total}</span></button>'
        )
    return (
        '<section class="legend"><h2>Gene families</h2>'
        '<p class="hint">Click a family, or any arrow, to highlight it across every row. '
        "Press Escape to clear.</p>"
        f'<div class="swatches">{"".join(swatches)}</div></section>'
    )


def _details(result: CorasonResult) -> str:
    blocks = [_warnings(result), _dropped(result), _backends(result)]
    return "".join(block for block in blocks if block)


def _warnings(result: CorasonResult) -> str:
    """Collapsed by default: a truncated contig should not outshout the figure.

    Still in the file, and still in the DOM -- a reader who ships the page to a colleague
    ships the caveats with it, and Ctrl+F finds text inside a closed ``<details>``.
    """
    if not result.warnings:
        return ""
    rows = "".join(
        f"<li><b>{_esc(w.scope)}</b> {_esc(w.message)}"
        + (f' <span class="remedy">{_esc(w.remedy)}</span>' if w.remedy else "")
        + "</li>"
        for w in result.warnings
    )
    return (
        '<section class="warnings"><details><summary>'
        f"<h2>Warnings ({len(result.warnings)})</h2></summary>"
        f"<ul>{rows}</ul></details></section>"
    )


def _dropped(result: CorasonResult) -> str:
    if not result.dropped:
        return ""
    # The anchor, not the cluster id: the id prefixes the anchor with the genome id,
    # which the organism column already carries.
    rows = "".join(
        f"<tr><td>{_esc(d.organism)}</td><td><code>{_esc(d.anchor_id)}</code></td>"
        f"<td>{d.shared_families}</td></tr>"
        for d in result.dropped
    )
    return (
        f'<section><h2>Clusters not shown ({len(result.dropped)})</h2>'
        f"<p class=\"hint\">Fewer than {result.min_shared_families} gene families shared "
        "with the reference cluster, so these are not homologous neighbourhoods.</p>"
        "<table><thead><tr><th>organism</th><th>query's homolog</th>"
        f"<th>shared families</th></tr></thead><tbody>{rows}</tbody></table></section>"
    )


def _backends(result: CorasonResult) -> str:
    if not result.backends:
        return ""
    rows = "".join(
        f"<tr><td>{_esc(k)}</td><td>{_esc(v.name)}</td><td>{_esc(v.version)}</td></tr>"
        for k, v in result.backends.items()
    )
    return (
        '<section><h2>How this was produced</h2><table><thead><tr><th>step</th>'
        f"<th>tool</th><th>version</th></tr></thead><tbody>{rows}</tbody></table>"
        f'<p class="hint">CORASON {_esc(result.version)}. The full invocation is in '
        "<code>params.json</code>; the data behind this page is in "
        "<code>corason.json</code>.</p></section>"
    )


# ---------------------------------------------------------------------------
# protein sequences
# ---------------------------------------------------------------------------
#
# Sequences are stored exactly once, as FASTA in the appendix. The inspector parses that
# same DOM at load rather than carrying a second copy on the arrows: 83 kB of residues is
# cheap, two copies of it are wasteful, and only text in the document is reachable by the
# browser's own find. The appendix is therefore also the no-JavaScript fallback.

_FASTA_WIDTH = 60
"""Residues per line. The FASTA convention since fasta(1); every parser expects it."""


def _wrap(sequence: str) -> str:
    return "\n".join(
        sequence[i : i + _FASTA_WIDTH] for i in range(0, len(sequence), _FASTA_WIDTH)
    )


def _fasta_record(gene) -> str:
    return f">{gene.id} {gene.product}".rstrip() + "\n" + _wrap(gene.translation)


def _sequences(result: CorasonResult) -> str:
    """Every surviving cluster's proteins, as FASTA, collapsed.

    Ordered by cluster and then by position on the contig -- the order of the figure's
    arrows -- so a block reads left to right along its row.
    """
    blocks = []
    total = 0
    for index, cluster in enumerate(result.clusters):
        genes = [g for g in cluster.genes if g.translation]
        if not genes:
            continue
        total += len(genes)
        records = "\n".join(_fasta_record(gene) for gene in genes)
        blocks.append(
            f'<article class="fasta-block"><h3>{_esc(cluster.label)}'
            f'<span class="dim"> · {len(genes)} genes</span></h3>'
            f'<button class="copy" type="button" data-copy="fasta-{index}">'
            "Copy FASTA</button>"
            f'<pre class="fasta" id="fasta-{index}">{_esc(records)}</pre></article>'
        )

    if not blocks:
        return ""
    return (
        '<section class="sequences"><details><summary>'
        f"<h2>Protein sequences ({total} genes)</h2></summary>"
        '<p class="hint">Click any gene in the figure to inspect one. The blocks below are '
        "plain FASTA — searchable, selectable, and copyable without JavaScript.</p>"
        f'{"".join(blocks)}</details></section>'
    )


def _inspector() -> str:
    """The panel a gene click fills. Empty and hidden until then; never a modal."""
    return (
        '<section class="inspector" id="inspector" hidden aria-live="polite">'
        '<div class="inspector-head"><h2 id="inspector-product"></h2>'
        '<button type="button" class="inspector-close" id="inspector-close" '
        'aria-label="Close">×</button></div>'
        '<p class="inspector-meta" id="inspector-meta"></p>'
        '<pre class="fasta" id="inspector-seq"></pre>'
        '<div class="cite-actions">'
        '<button class="copy" type="button" data-copy="inspector-raw">'
        "Copy sequence</button>"
        '<button class="copy" type="button" data-copy="inspector-fasta">'
        "Copy FASTA</button></div>"
        # The visible block is wrapped for reading; these hold what actually gets copied.
        '<pre id="inspector-raw" hidden></pre><pre id="inspector-fasta" hidden></pre>'
        "</section>"
    )


# ---------------------------------------------------------------------------
# how to cite
# ---------------------------------------------------------------------------
#
# Metadata verified against Crossref (api.crossref.org/works/10.1038/s41589-019-0400-9).
# The print issue is 2020; the paper appeared online 2019-11-25, and citing the online
# year is a common way to get this one wrong.

_DOI = "10.1038/s41589-019-0400-9"

_CITATION = (
    "Navarro-Muñoz, J. C. et al. A computational framework to explore large-scale "
    "biosynthetic diversity. Nat. Chem. Biol. 16, 60–68 (2020)."
)

_BIBTEX = """@article{navarromunoz2020computational,
  title   = {A computational framework to explore large-scale biosynthetic diversity},
  author  = {Navarro-Muñoz, Jorge C. and Selem-Mojica, Nelly and Mullowney, Michael W.
             and Kautsar, Satria A. and Tryon, James H. and Parkinson, Elizabeth I.
             and De Los Santos, Emmanuel L. C. and Yeong, Marley and Cruz-Morales, Pablo
             and Abubucker, Sahar and Roeters, Arne and Lokhorst, Wouter
             and Fernandez-Guerra, Antonio and Cappelini, Luciana Teresa Dias
             and Goering, Anthony W. and Thomson, Regan J. and Metcalf, William W.
             and Kelleher, Neil L. and Barona-Gomez, Francisco and Medema, Marnix H.},
  journal = {Nature Chemical Biology},
  volume  = {16},
  number  = {1},
  pages   = {60--68},
  year    = {2020},
  doi     = {10.1038/s41589-019-0400-9},
}"""


def _footer(result: CorasonResult) -> str:
    """The method's article, and the two formats a reader actually pastes somewhere.

    A hyperlink is not a fetch: nothing here loads unless the reader clicks it, so the
    page still opens on a machine that has never seen the internet.
    """
    return (
        '<footer class="cite"><h2>How to cite</h2>'
        '<p class="hint">CORASON is the method of Navarro-Muñoz <i>et al.</i> Cite the '
        "article — this page is only a rendering of one run of it.</p>"
        f'<blockquote id="citation-text">{_esc(_CITATION)}</blockquote>'
        f'<p><a href="https://doi.org/{_DOI}" target="_blank" rel="noopener noreferrer">'
        f"doi:{_DOI}</a></p>"
        '<div class="cite-actions">'
        '<button class="copy" type="button" data-copy="citation-text">Copy citation</button>'
        '<button class="copy" type="button" data-copy="bibtex-text">Copy BibTeX</button>'
        "</div>"
        f'<details class="bibtex"><summary>BibTeX</summary>'
        f'<pre id="bibtex-text">{_esc(_BIBTEX)}</pre></details>'
        f'<p class="hint">Figure produced with CORASON {_esc(result.version)}, a Python '
        "reimplementation of the original Perl.</p></footer>"
    )


# ---------------------------------------------------------------------------
# static assets, inlined
# ---------------------------------------------------------------------------

_CSS = """
/* Three states. `auto` is the absence of data-theme, so an untouched page still
   follows the OS; the explicit rules must outrank the media query, hence the
   [data-theme] attribute selectors and their ordering. */
:root, :root[data-theme="light"] {
  color-scheme: light;
  --bg: #ffffff; --fg: #1a1a1a; --muted: #666; --line: #d8d8d8;
  --panel: #f7f7f7; --accent: #2b6cb0; --warn: #8a6d00; --warn-bg: #fff8e1;
}
@media (prefers-color-scheme: dark) {
  :root:not([data-theme="light"]) {
    color-scheme: dark;
    --bg: #16181d; --fg: #e6e6e6; --muted: #9aa0a6; --line: #343841;
    --panel: #1e2128; --accent: #7fb2f0; --warn: #e0c169; --warn-bg: #2a2416;
  }
}
:root[data-theme="dark"] {
  color-scheme: dark;
  --bg: #16181d; --fg: #e6e6e6; --muted: #9aa0a6; --line: #343841;
  --panel: #1e2128; --accent: #7fb2f0; --warn: #e0c169; --warn-bg: #2a2416;
}
* { box-sizing: border-box; }
body {
  margin: 0; padding: 2rem 1.5rem 4rem; background: var(--bg); color: var(--fg);
  font: 15px/1.55 system-ui, -apple-system, "Segoe UI", Roboto, sans-serif;
}
main { max-width: 1500px; margin: 0 auto; }
h1 { font-size: 1.35rem; margin: 0; letter-spacing: .02em; }
h2 { font-size: 1rem; margin: 2rem 0 .6rem; }
.hint { color: var(--muted); font-size: .85rem; margin: .2rem 0 .8rem; }

.title { display: flex; align-items: center; justify-content: space-between;
  gap: 1rem; margin-bottom: .75rem; }
.theme { display: inline-flex; border: 1px solid var(--line); border-radius: 5px;
  overflow: hidden; background: var(--panel); }
.theme-btn { padding: .2rem .5rem; border: none; background: none; color: var(--muted);
  font: inherit; font-size: .9rem; line-height: 1.4; cursor: pointer; }
.theme-btn + .theme-btn { border-left: 1px solid var(--line); }
.theme-btn:hover { color: var(--fg); }
.theme-btn[aria-pressed="true"] { background: var(--bg); color: var(--accent); }
.theme-btn:focus-visible { outline: 2px solid var(--accent); outline-offset: -2px; }

.facts { display: flex; flex-wrap: wrap; gap: 0 2rem; margin: 0; }
.fact dt { color: var(--muted); font-size: .72rem; text-transform: uppercase;
  letter-spacing: .06em; }
.fact dd { margin: 0 0 .5rem; font-variant-numeric: tabular-nums; }
.method { color: var(--muted); font-size: .85rem; margin: .4rem 0 0; }
.badge { display: inline-block; padding: .1rem .45rem; margin-right: .5rem;
  border: 1px solid var(--line); border-radius: 3px; background: var(--panel);
  color: var(--fg); font-size: .75rem; }

.figure-wrap { overflow-x: auto; margin: 1.25rem 0; padding-bottom: .5rem; }
svg#figure { display: block; }
.tree line { stroke: var(--muted); stroke-width: 1.2; fill: none; }
.axis { stroke: var(--line); stroke-width: 1; }
.label { fill: var(--fg); font-size: 12.5px; }
.row.reference .label { font-weight: 650; }
.flag { fill: var(--muted); font-size: 12px; cursor: help; }

.key { list-style: none; margin: .3rem 0 0; padding: 0; color: var(--muted);
  font-size: .82rem; }
.key li { margin: .15rem 0; }
.key .glyph { display: inline-block; width: 1.3em; color: var(--fg); }

.gene { stroke-width: 1; cursor: pointer; transition: fill-opacity .12s ease; }
.gene.anchor { stroke-width: 2.2; stroke: var(--fg); }
svg#figure.has-selection .gene:not(.match) { fill-opacity: .08 !important; stroke-opacity: .25; }
.gene.match { stroke-width: 2; }

.swatches { display: grid; gap: .25rem;
  grid-template-columns: repeat(auto-fill, minmax(260px, 1fr)); }
.swatch { display: flex; align-items: center; gap: .5rem; padding: .3rem .45rem;
  border: 1px solid transparent; border-radius: 4px; background: none;
  color: inherit; font: inherit; font-size: .84rem; text-align: left; cursor: pointer; }
.swatch:hover { background: var(--panel); }
.swatch[aria-pressed="true"] { border-color: var(--accent); background: var(--panel); }
.chip { width: 15px; height: 15px; border-radius: 3px; border: 1px solid;
  flex: none; }
.chip-id { color: var(--muted); font-variant-numeric: tabular-nums; min-width: 1.6em; }
.chip-name { overflow: hidden; text-overflow: ellipsis; white-space: nowrap; flex: 1; }
.chip-freq { color: var(--muted); font-variant-numeric: tabular-nums; }
.swatch.core .chip-freq { color: var(--accent); font-weight: 600; }

#tooltip { position: fixed; z-index: 10; pointer-events: none; max-width: 22rem;
  padding: .5rem .6rem; border: 1px solid var(--line); border-radius: 5px;
  background: var(--bg); color: var(--fg); font-size: .8rem; line-height: 1.4;
  box-shadow: 0 4px 14px rgba(0,0,0,.18); }
#tooltip b { display: block; margin-bottom: .15rem; }
#tooltip .dim { color: var(--muted); }

table { border-collapse: collapse; font-size: .85rem; }
th, td { text-align: left; padding: .3rem .9rem .3rem 0;
  border-bottom: 1px solid var(--line); }
th { color: var(--muted); font-weight: 500; }
.warnings { background: var(--warn-bg); border: 1px solid var(--line);
  border-radius: 5px; margin: 2rem 0; }
.warnings summary { padding: .1rem 1rem; cursor: pointer; }
.warnings summary:focus-visible { outline: 2px solid var(--accent); outline-offset: -3px; }
.warnings summary h2 { display: inline; color: var(--warn); }
.warnings ul { margin: 0; padding: 0 1rem 1rem 2.1rem; font-size: .85rem; }
.warnings li { margin: .3rem 0; }
.remedy { color: var(--muted); }
code { background: var(--panel); padding: .05rem .3rem; border-radius: 3px;
  font-size: .85em; }

.dim { color: var(--muted); font-weight: 400; }

.inspector { margin: 1rem 0 1.5rem; padding: .8rem 1rem 1rem; border: 1px solid var(--line);
  border-radius: 5px; background: var(--panel); }
.inspector-head { display: flex; align-items: baseline; justify-content: space-between;
  gap: 1rem; }
.inspector h2 { margin: 0; }
.inspector-close { border: none; background: none; color: var(--muted); font: inherit;
  font-size: 1.2rem; line-height: 1; cursor: pointer; padding: 0 .2rem; }
.inspector-close:hover { color: var(--fg); }
.inspector-meta { margin: .25rem 0 .6rem; color: var(--muted); font-size: .84rem; }
.inspector .cite-actions { margin-bottom: 0; }

.fasta { overflow: auto; max-height: 15rem; margin: 0; padding: .6rem .7rem;
  border-radius: 4px; background: var(--bg); border: 1px solid var(--line);
  font-size: .78rem; line-height: 1.5; white-space: pre; }
.sequences .fasta { max-height: 22rem; }
.sequences summary { cursor: pointer; }
.sequences summary h2 { display: inline; }
.fasta-block { margin: 1.2rem 0; }
.fasta-block h3 { display: inline-block; margin: 0 .8rem .4rem 0; font-size: .88rem; }

.cite { margin-top: 2.5rem; padding-top: 1.25rem; border-top: 1px solid var(--line); }
.cite blockquote { margin: .4rem 0; padding-left: .8rem; font-size: .88rem;
  border-left: 2px solid var(--line); }
.cite p { margin: .4rem 0; font-size: .88rem; }
.cite-actions { display: flex; gap: .5rem; margin: .8rem 0; }
.copy { padding: .3rem .7rem; border: 1px solid var(--line); border-radius: 4px;
  background: var(--panel); color: var(--fg); font: inherit; font-size: .82rem;
  cursor: pointer; }
.copy:hover { border-color: var(--accent); color: var(--accent); }
.copy:focus-visible { outline: 2px solid var(--accent); outline-offset: 1px; }
.bibtex summary { font-size: .85rem; color: var(--muted); cursor: pointer; }
.bibtex pre { overflow-x: auto; margin: .5rem 0 0; padding: .7rem; border-radius: 4px;
  background: var(--panel); font-size: .78rem; line-height: 1.45; }
"""

_BOOT = """
// In <head>, before the body paints: a stored choice must not flash the other theme.
(function () {
  try {
    var saved = localStorage.getItem('corason-theme');
    if (saved === 'light' || saved === 'dark') {
      document.documentElement.setAttribute('data-theme', saved);
    }
  } catch (e) { /* file:// with storage denied; `auto` is a fine fallback */ }
})();
"""

_SCRIPT = """
(function () {
  var root = document.documentElement;
  var buttons = Array.prototype.slice.call(document.querySelectorAll('.theme-btn'));

  function theme(choice) {
    if (choice === 'auto') root.removeAttribute('data-theme');
    else root.setAttribute('data-theme', choice);
    try {
      if (choice === 'auto') localStorage.removeItem('corason-theme');
      else localStorage.setItem('corason-theme', choice);
    } catch (e) { /* storage denied: the choice lasts for this page view only */ }
    buttons.forEach(function (button) {
      button.setAttribute('aria-pressed',
        String(button.getAttribute('data-theme-choice') === choice));
    });
  }

  theme(root.getAttribute('data-theme') || 'auto');
  buttons.forEach(function (button) {
    button.addEventListener('click', function () {
      theme(button.getAttribute('data-theme-choice'));
    });
  });
})();

(function () {
  // navigator.clipboard needs a secure context. file:// counts in current browsers, but
  // not in every one a lab still runs, hence the execCommand fallback.
  function fallback(text) {
    var box = document.createElement('textarea');
    box.value = text;
    box.setAttribute('readonly', '');
    box.style.position = 'fixed';
    box.style.opacity = '0';
    document.body.appendChild(box);
    box.select();
    var ok = false;
    try { ok = document.execCommand('copy'); } catch (e) { ok = false; }
    document.body.removeChild(box);
    return ok;
  }

  function flash(button, message) {
    if (button.dataset.busy) return;
    var original = button.textContent;
    button.dataset.busy = '1';
    button.textContent = message;
    setTimeout(function () {
      button.textContent = original;
      delete button.dataset.busy;
    }, 1400);
  }

  Array.prototype.forEach.call(document.querySelectorAll('.copy'), function (button) {
    button.addEventListener('click', function () {
      var source = document.getElementById(button.getAttribute('data-copy'));
      if (!source) return;
      var text = source.textContent.trim();
      var ok = function () { flash(button, 'Copied'); };
      var no = function () { flash(button, fallback(text) ? 'Copied' : 'Press Ctrl+C'); };
      if (navigator.clipboard && navigator.clipboard.writeText) {
        navigator.clipboard.writeText(text).then(ok, no);
      } else {
        no();
      }
    });
  });
})();

(function () {
  var figure = document.getElementById('figure');
  var tooltip = document.getElementById('tooltip');
  if (!figure) return;
  var genes = Array.prototype.slice.call(figure.querySelectorAll('.gene'));
  var swatches = Array.prototype.slice.call(document.querySelectorAll('.swatch'));
  var selected = null;

  function select(family) {
    selected = (family && family === selected) ? null : family;
    figure.classList.toggle('has-selection', selected !== null);
    genes.forEach(function (gene) {
      gene.classList.toggle('match', selected !== null &&
        gene.getAttribute('data-family') === selected);
    });
    swatches.forEach(function (swatch) {
      swatch.setAttribute('aria-pressed',
        String(selected !== null && swatch.getAttribute('data-family') === selected));
    });
  }

  function describe(gene) {
    var d = function (name) { return gene.getAttribute('data-' + name); };
    var family = d('family');
    var lines = [
      '<b>' + (d('product') || 'unnamed product') + '</b>',
      '<span class="dim">' + d('gene') + '</span>',
      d('organism') + ' · ' + d('contig'),
      d('start') + '..' + d('end') + ' (' + d('strand') + ')'
    ];
    if (family) {
      lines.push('family ' + family + ' · ' + d('identity') +
        '% identity to the reference');
    } else {
      lines.push('<span class="dim">no homolog in the reference cluster</span>');
    }
    if (d('anchor')) lines.push('<span class="dim">the query\\'s homolog</span>');
    return lines.join('<br>');
  }

  function place(event) {
    var pad = 14;
    var box = tooltip.getBoundingClientRect();
    var x = event.clientX + pad;
    var y = event.clientY + pad;
    if (x + box.width > window.innerWidth) x = event.clientX - box.width - pad;
    if (y + box.height > window.innerHeight) y = event.clientY - box.height - pad;
    tooltip.style.left = Math.max(0, x) + 'px';
    tooltip.style.top = Math.max(0, y) + 'px';
  }

  // One copy of the residues lives in the FASTA appendix; index it rather than duplicate.
  var sequences = {};
  Array.prototype.forEach.call(document.querySelectorAll('.sequences pre.fasta'),
    function (block) {
      var id = null;
      var buffer = [];
      block.textContent.split('\\n').forEach(function (line) {
        if (line.charAt(0) === '>') {
          if (id) sequences[id] = buffer.join('');
          id = line.slice(1).split(' ')[0];
          buffer = [];
        } else if (line) {
          buffer.push(line);
        }
      });
      if (id) sequences[id] = buffer.join('');
    });

  var panel = document.getElementById('inspector');
  var close = document.getElementById('inspector-close');

  function wrap(sequence) {
    var lines = [];
    for (var i = 0; i < sequence.length; i += 60) lines.push(sequence.slice(i, i + 60));
    return lines.join('\\n');
  }

  function inspect(gene) {
    if (!panel) return;
    var d = function (name) { return gene.getAttribute('data-' + name); };
    var id = d('gene');
    var sequence = sequences[id] || '';
    var family = d('family');

    var meta = [id, d('organism'), d('contig'),
      d('start') + '..' + d('end') + ' (' + d('strand') + ')'];
    if (sequence) meta.push(sequence.length + ' aa');
    meta.push(family
      ? 'family ' + family + ' · ' + d('identity') + '% identity to the reference'
      : 'no homolog in the reference cluster');
    if (d('anchor')) meta.push("the query's homolog");

    document.getElementById('inspector-product').textContent =
      d('product') || 'unnamed product';
    document.getElementById('inspector-meta').textContent = meta.join(' · ');
    document.getElementById('inspector-seq').textContent =
      sequence ? wrap(sequence) : 'no translation for this gene';
    document.getElementById('inspector-raw').textContent = sequence;
    document.getElementById('inspector-fasta').textContent =
      '>' + id + ' ' + (d('product') || '') + '\\n' + wrap(sequence);
    panel.hidden = false;
  }

  if (close) close.addEventListener('click', function () { panel.hidden = true; });

  genes.forEach(function (gene) {
    gene.addEventListener('mouseenter', function (event) {
      tooltip.innerHTML = describe(gene);
      tooltip.hidden = false;
      place(event);
    });
    gene.addEventListener('mousemove', place);
    gene.addEventListener('mouseleave', function () { tooltip.hidden = true; });
    gene.addEventListener('click', function () {
      // Click still means "highlight this family" -- the question the figure exists to
      // answer. Inspecting the gene is additive, not a replacement.
      select(gene.getAttribute('data-family') || null);
      inspect(gene);
    });
  });

  swatches.forEach(function (swatch) {
    swatch.addEventListener('click', function () {
      select(swatch.getAttribute('data-family'));
    });
  });

  document.addEventListener('keydown', function (event) {
    if (event.key !== 'Escape') return;
    select(null);
    if (panel) panel.hidden = true;
  });
})();
"""

_PAGE = """<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>{title}</title>
<style>{css}</style>
<script>{boot}</script>
</head>
<body>
<main>
{header}
{figure}
{inspector}
{legend}
{details}
{sequences}
{footer}
</main>
<script>{script}</script>
</body>
</html>
"""
