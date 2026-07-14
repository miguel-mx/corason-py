# Usage

CORASON takes **one query protein** and **a set of annotated genomes**. It finds the
query's homologs, extracts the gene neighbourhood around each one, works out which genes
those neighbourhoods share, and builds a phylogeny from the shared core — so that
clusters which are genuinely related sit next to each other in the figure.

```bash
corason run --query ctg2_515.faa \
            --genomes ./genomes/ \
            --reference 'Streptomyces sp. H021' \
            --out ./results/

open results/report.html
```

Installation: [installation.md](installation.md). Differences from the Perl:
[perl-differences.md](perl-differences.md).

---

## The three arguments that matter

**`--query`** — a FASTA file with the protein you care about. If it holds more than one
record, the first is used and CORASON warns.

**`--genomes`** — a directory, a glob, or explicit files. Repeatable. The format is
detected: `.gbk`/`.gbff`/`.gb` are GenBank; a directory of `.faa` + `.txt` pairs is legacy
RAST. GenBank is the primary format and needs no side table of organism names — they come
from the record's `SOURCE`/`ORGANISM`.

**`--reference`** — *the genome the query protein came from*. This is the one argument
people get wrong, and it is load-bearing: the reference genome's copy of the query anchors
the **reference cluster**, and every gene family in the figure is defined by BLASTing the
reference cluster's genes against everything else. Get it wrong and the colours mean
something else.

It accepts a filename stem, an accession, or an organism name, case-insensitively:

```bash
--reference 501926
--reference LGDR01
--reference 'Streptomyces sp. H021'
```

(The Perl's `-s` took a bare RAST job id and nothing else. `-s` and `--special_org` still
work.)

---

## A worked example

The ten-genome dataset published with the paper. The original invocation was

```bash
../CORASON/corason.pl -q ctg2_515.query -rast_ids Example.Ids -s 501926
```

which still works, spelled as a `corason run`:

```bash
corason run -q ctg2_515.query -g ./GENOMES/ --rast_ids Example.Ids -s 501926 -o ./results/
```

or in modern flags:

```bash
corason run --query ctg2_515.query \
            --genomes ./GENOMES/ \
            --names Example.Ids \
            --reference 501926 \
            --out ./results/
```

Real output, with defaults, in about ten seconds:

```
CORASON 0.1.0

  Query       ctg2_515.query
  Genomes     10 files
  Reference   501926
  Output      ./results

Backends
  search      BLAST+ 2.17.0+               /opt/conda/envs/corason/bin/blastp
  aligner     pyfamsa 0.7.0                in-process
  trimmer     pytrimal (automated1) 0.8.5  in-process
  tree        FastTree 2.2.0               /opt/conda/envs/corason/bin/FastTree

[1/5]  Loading genomes                     10 genomes · 71,687 CDS · reference Streptomyces sp. H021 LGDR01
[2/5]  Finding homologs and neighborhoods  13 hits @ e <= 1e-15 · ±10 genes · 16 gene families
[3/5]  Filtering clusters                  9 kept of 13 · >= 2 shared families
[4/5]  Detecting the core                  22 orthogroups · 3 core · in >= 9 of 9 clusters
[5/5]  Building tree and report            9 taxa · 881 aa supermatrix · concatenated core supermatrix

Warnings (9)
  Salinispora pacifica CNT003 AZWE01     neighborhood truncated: contig AZWE01000038.1
                                         holds 36 CDS, wanted 21, kept 13
  Nocardia sp. NRRL S-836 LGDY01         dropped: shares 0 gene families with the reference
                                         cluster, needs 2; this genome now contributes
                                         nothing to the tree
                                         (lower --min-shared-families, or raise --e_cluster)
  ... 7 more

Summary
  Clusters    9 retained of 13 candidates
  Core genes  3
  Tree        concatenated core supermatrix

  results/report.html     self-contained figure; open in any browser
  results/figure.svg      vector figure; opens in Inkscape, Illustrator, or a browser
  results/corason.json    canonical result; report.html is generated from it
  ...

Completed in 10.2s
```

Every number answers a question people actually ask: *did it find my gene, in how many
genomes, how many clusters survived filtering, why is that organism missing.* The Perl
answered none of them without reading its own temporary files — and deleted most of those
on the way out.

Note the last warning in particular. `Nocardia sp. NRRL S-836` has a homolog of the query,
but its genomic context shares nothing with the reference cluster — so it is dropped, it
disappears from the figure entirely, and CORASON says so rather than leaving you to notice
a missing row. The other eight are explained under [Warnings](#warnings); none of them
requires you to do anything.

---

## Reading the output

```
results/
├── report.html          open this
├── figure.svg           the same figure, static — put this in the paper
├── corason.json         everything the report draws, protein sequences included
├── clusters.tsv         one row per gene, in figure order
├── tree.newick          leaf order is the row order of the figure
├── params.json          exact invocation + backend versions, for reproducibility
├── core/                per-orthogroup alignments + the concatenated supermatrix
└── gbk/                 one GenBank record per cluster (feeds clinker, Artemis)
```

### report.html

Self-contained: no CDN, no external stylesheet, no fonts. It opens from a USB stick on a
machine that has never seen the internet. The only outbound link is the DOI in the footer,
and nothing follows it until you click.

- Each **row** is one cluster, centred on the query's homolog.
- Each **arrow** is a gene, coloured by its **gene family** — its homolog in the reference
  cluster. Grey means *no homolog in the reference cluster*. Opacity encodes percent
  identity.
- **Click any arrow, or any swatch in the legend**, to highlight that gene family across
  every row at once. This is the question the figure exists to answer, and the one the
  Perl's static SVG could not be asked. Press <kbd>Escape</kbd> to clear.
- **Hover** an arrow for its identifier, product, coordinates and identity.
- **Clicking** an arrow also opens an inspector below the figure with that gene's amino-acid
  sequence, and buttons to copy it bare or as FASTA — enough to paste straight into BLAST.
  <kbd>Escape</kbd>, or the `×`, closes it.
- **Protein sequences**, near the foot of the page, holds every gene of every surviving
  cluster as plain FASTA, one block per row, wrapped at 60 residues, with a *Copy FASTA*
  button each. It is collapsed, but it is real text — <kbd>Ctrl</kbd>+<kbd>F</kbd> finds any
  `peg` id or motif, it selects and prints, and it is the only copy of the residues on the
  page: the inspector reads its sequences from these blocks rather than carrying a second
  copy. It is also the path that works with JavaScript disabled.
- The **tree** on the left is aligned row-by-row to the arrows: tip *i* sits on row *i* by
  construction.
- A **key** sits directly beneath the figure, naming only the marks this figure actually
  draws. It is the same text `figure.svg` prints beneath its own — both render
  `layout.reading_notes`, so the two cannot describe one figure differently.
- `↯` marks a **truncated** neighbourhood — the window ran off the end of a contig, so
  that row has fewer genes than it should. `⇄` marks a **mirrored** row: the query hit
  lies on the minus strand, so the row is flipped to make every query arrow point right.
  Each arrow still reports its true genomic strand. Both glyphs also carry a hover tooltip.
- The run's **warnings** sit below the legend as a collapsed `▸ Warnings (n)` disclosure.
  They travel with the file — expand it, or just <kbd>Ctrl</kbd>+<kbd>F</kbd>, which
  searches inside a closed disclosure.
- **Clusters not shown** lists what the filter dropped, naming each by its **query's
  homolog** — the anchor gene, the one identifier you can look up in your own annotation.
- The **theme** follows your system by default. The `☀ ◐ ☾` control in the header pins it
  to light or dark; the choice is remembered per browser.
- **How to cite** closes the page: the method's article, its DOI, and one-click copy of the
  citation or of a BibTeX entry. Cite Navarro-Muñoz *et al.* — CORASON is their method, and
  this page is a rendering of one run of it.

A **row is labelled by its organism**. When one genome contributes two or more surviving
clusters — paralogous neighbourhoods — each row is suffixed with its anchor gene, since
the organism name alone no longer identifies the row. Clusters that the filter dropped keep
their suffix in the warnings and in *Clusters not shown*, so a warning can always be traced
to the exact neighbourhood that raised it.

The banner states which of three methods ordered the rows — see
[When there is no core](#when-there-is-no-core).

### figure.svg

The same figure, static, for a manuscript. It is rendered from the same geometry as
`report.html` — and explained by the same words — so the two cannot disagree about where a
gene sits or what a mark means.

- **Vector, and editable.** Every arrow carries its own `fill` and `stroke` as ordinary
  SVG attributes rather than a CSS class, so you can select one gene family in Inkscape or
  Illustrator and recolour it without touching a stylesheet. Text stays text.
- **A scale bar**, in round numbers. The Perl scaled the canvas by `--rescale` (default
  85 000 bp) and printed nothing, so a pixel could not be measured against anything.
- **Byte-identical for identical input** — no timestamp, no unseeded `rand()`. Commit it
  and diff it.
- **A legend** naming every gene family, its frequency across the surviving clusters, and
  how to read an arrow. Truncated and mirrored rows are marked with small *drawn* glyphs
  and each mark is explained beneath the legend — in the same sentences `report.html` puts
  beneath its figure, since both render `layout.reading_notes`. Only the marks a figure
  actually draws are explained. (`report.html` uses the characters `↯` and `⇄`; the export
  draws them as paths, because neither exists in Helvetica and a typesetter's PDF would
  show an empty box.)
- The top line is a one-line provenance caption — version, query, cluster count, ordering
  method. Delete it if your journal supplies its own.

What it deliberately does not have is interactivity. Hover and click-to-highlight live in
`report.html`; a static file carrying dead JavaScript into a publisher's asset pipeline
helps nobody.

### corason.json

The canonical result. `report.html`, `clusters.tsv` and `gbk/` are all generated *from*
it, so anything you can see you can also compute on.

```jsonc
{
  "query_id": "...", "reference_cluster_id": "...",
  "order": ["cluster_id", ...],          // top to bottom
  "order_method": "core",                // core | anchor | bitscore
  "newick": "(...);",
  "tip_labels": {"newick_tip": "cluster_id"},   // how the tree maps onto the rows
  "clusters": [{"id": "...", "genes": [{"family": 5, "identity": 97.8, ...}]}],
  "families": [{"id": 1, "product": "...", "frequency": 2, "fill": "#56d27a"}],
  "core":     [{"id": 5, "members": {"cluster_id": "gene_id"}}],
  "dropped":  [{"cluster_id": "...", "anchor_id": "...", "shared_families": 1}],
  "stats":    {"clusters_kept": 3, "core_orthogroups": 3, "supermatrix_columns": 634},
  "warnings": [{"scope": "...", "message": "...", "remedy": "..."}]
}
```

Coordinates in every emitted file are **1-based inclusive**, as in GenBank.

Stream it to another tool with `--emit-json`, which moves progress to stderr so the pipe
stays clean:

```bash
corason run ... --emit-json | jq '.stats.core_orthogroups'
```

### gbk/

One GenBank record per cluster, with coordinates local to the cluster, each CDS carrying
its `/translation`, gene family and percent identity. Feed them straight to
[clinker](https://github.com/gamcil/clinker):

```bash
clinker results/gbk/*.gbk -p clinker.html
```

The nucleotide sequence is `N` — neither input format retains contig DNA — and a `/note`
on the `source` feature says so, along with the true coordinates on the original contig.

---

## Warnings

Warnings never stop a run. They print to the console and are collapsed into
`▸ Warnings (n)` in `report.html`. A draft assembly reliably produces a handful, and most
of them need no action.

### Truncated neighbourhoods

```
Streptomyces flavotricini JNXV01   neighborhood truncated: contig JNXV01001027.1
                                   holds 3 CDS, wanted 21, kept 3
```

The `2r + 1` window ran off the end of a contig. CORASON never walks across a contig
boundary — genes on the far side of a break are not known to be neighbours — so that row
carries fewer arrows and is marked `↯` in the figure. Nothing is wrong: `JNXV01001027.1`
holds three genes in total, so 21 were never available. This is what draft assemblies look
like; the ten `EXAMPLE/` genomes span 2,586 contigs.

### A truncated reference

The same warning against the **reference** cluster says more, because the reference is what
defines the gene families every other row is coloured and scored against:

```
Streptomyces sp. H021 LGDR01   neighborhood truncated: contig gi|925499314|gb|LGDR01000273.1|
                               holds 113 CDS, wanted 21, kept 16; it defines the gene
                               families, so every other cluster is compared against the
                               fewer families this window holds
                               (no --radius recovers genes past a contig edge; to define
                               more families, pick a reference whose homolog sits further
                               from one (-s), or a more contiguous assembly of this genome)
```

In the example, the reference's homolog is the 6th CDS on its contig, so the window takes
5 genes upstream instead of 10 and defines 16 families rather than 21. Two consequences
worth knowing:

- Every row is compared against those 16, so `--min-shared-families` is a fraction of a
  smaller whole.
- **Lowering `--radius` does not help.** The upstream genes are past the end of the contig;
  no window reaches them. A smaller window merely defines fewer families — it silences the
  warning by deepening what the warning is about.

What does help is a different reference: `-s` an organism whose homolog sits away from a
contig edge, or a more contiguous assembly of the same one. Where neither exists — as here
— accept the 16 and read `--min-shared-families` accordingly.

### Dropped clusters

```
Nocardia sp. NRRL S-836 LGDY01   dropped: shares 0 gene families with the reference cluster,
                                 needs 2; this genome now contributes nothing to the tree
                                 (lower --min-shared-families, or raise --e_cluster)
```

The query has a homolog here, but its genomic context shares nothing with the reference
cluster, so the neighbourhood is not homologous and the row is dropped. That is the
distinction the filter exists to draw: *this genome has the enzyme* is not *this genome has
the cluster*. The final clause is added only when the genome loses its last cluster and
disappears from the figure entirely — the case a reader would otherwise notice as a missing
row and have to investigate. Every dropped cluster is also listed under **Clusters not
shown** in `report.html`, identified by its anchor — the query's homolog in that genome.
Its sequence is not on the page, but it is in `corason.json` and in the source annotation.

---

## Tuning the run

Defaults reproduce the original method. Reach for these in order.

### `--min-shared-families` (default 2)

How many gene families a cluster must share with the reference cluster — *excluding the
query's own family* — to be considered a homologous neighbourhood rather than a lone
enzyme in unrelated context.

Raise it to be stricter. Lower it to `1` for small or distant datasets. `0` keeps
everything.

If every cluster is dropped, CORASON tells you how close the best one came:

```
Error: every one of the 2 clusters besides the reference was dropped: none shares 99 gene
       families with the reference cluster (the best manages 15). ...
```

### `--core-fraction` (default 1.0)

The fraction of surviving clusters an orthogroup must appear in to count as *core*. `1.0`
means "present in every cluster", which is what the Perl hardcoded.

That is brittle on draft genomes: **one** cluster truncated at a contig edge collapses the
core to nothing, and the run silently falls back to a weaker tree. If you see

```
Warnings (1)
  core   no orthogroup is present in every cluster (found 0); the tree will be built from
         the query's homologs alone, not from a concatenated core
         (lower --core-fraction, or raise --e_core to admit weaker reciprocal hits)
```

try `--core-fraction 0.8`.

### `--radius` (default 10)

Genes on each side of the query's homolog. The window is **symmetric**: `2r + 1` genes,
centred on the query. (The Perl drew `2r` and coloured `2r + 1`, so the reference row was
missing a gene whose colour its neighbours displayed.)

Widen it for large clusters. Narrowing it makes fewer windows run off a contig edge, at the
cost of genes in every row — but it does **not** help a truncated *reference*: the missing
genes lie past the end of the contig, where no radius reaches them, and a smaller reference
window defines fewer gene families for every other row to be scored against. See
[A truncated reference](#a-truncated-reference).

### E-values

| flag | default | governs |
|---|---|---|
| `--e-value` | `1e-15` | which homologs of the query anchor a cluster |
| `--e-cluster` | `1e-3` | which neighbours get assigned to a reference gene family |
| `--e-core` | `1e-3` | the all-vs-all search that builds orthogroups |

Raise `--e-value` if the query has no homolog anywhere. Raise `--e-cluster` if arrows that
ought to be coloured are grey. Raise `--e-core` if the core is empty.

---

## Presets

```bash
--preset default        # BLAST+ · FAMSA · trimAl · FastTree     (recommended)
--preset pure-python    # BLAST+ · FAMSA · trimAl · Biopython NJ (no FastTree)
--preset legacy         # BLAST+ · MUSCLE · Gblocks · FastTree   (the 2019 toolchain)
```

Any individual backend overrides the preset:

```bash
corason run ... --preset legacy --tree nj
```

Use `--preset legacy` when comparing against a historical Perl run. It will not reproduce
it exactly — several Perl bugs are fixed rather than replicated — but it removes the
aligner and trimmer as variables.

Switching preset does not change which clusters are found. On the `EXAMPLE/` dataset,
`default` and `legacy` return the same 9 clusters, the same anchors, the same 3-gene core,
and a byte-identical `clusters.tsv` apart from the row-order column. Only the tree moves:
every clade supported at ≥ 0.95 survives the switch, and the nodes that do rearrange are
all supported at ≤ 0.76. Gblocks trims about a third more columns than trimAl, which is
where that last bit of resolution goes.

---

## When there is no core

Row order comes from one of three methods, each tried only when the one above it fails.
`report.html` and `corason.json` both say which one ran.

| `order_method` | what it means |
|---|---|
| `core` | rows ordered by a tree of the concatenated core orthogroups — the method the paper describes |
| `anchor` | fewer than two core orthogroups; rows ordered by a tree of the query's homologs alone |
| `bitscore` | nothing aligned; rows ordered by each cluster's bit score to the query |

`anchor` and `bitscore` are not failures — the figure is still valid and the arrows still
mean what they say. But the *ordering* carries less information, so it is stated plainly
rather than left to be inferred. If you land on `anchor`, lower `--core-fraction` first.

---

## Reproducibility

The same input always gives the same figure: the same gene-family numbering, the same
colours, the same leaf order. This is worth stating because it was *not* true of the Perl,
which numbered gene families by iterating a Perl hash (randomised per process since 5.18)
and coloured them with an unseeded `rand()` — so the same data recoloured on every run.

`params.json` records the exact invocation and the resolved version of every backend.

---

## All options

Run `corason run --help`. In brief:

| | |
|---|---|
| `-q, --query` | FASTA file holding the query protein **(required)** |
| `-g, --genomes` | directories, globs, or genome files; repeatable **(required)** |
| `-s, --reference` | the genome the query came from **(required)** |
| `-o, --out` | output directory (default `./results`) |
| `--names` | TSV overriding organism names; only for poor GenBank metadata |
| `-e, --e-value` | significance for the query's homologs (default `1e-15`) |
| `-b, --bitscore` | minimum bit score for the query's homologs (default `0`, disabled) |
| `-c, --radius` | genes each side of the hit (default `10`) |
| `--e-cluster` | significance for gene-family assignment (default `1e-3`) |
| `--e-core` | significance for the orthogroup search (default `1e-3`) |
| `--core-fraction` | fraction of clusters an orthogroup must span (default `1.0`) |
| `--min-shared-families` | families a cluster must share with the reference (default `2`) |
| `--preset` | `default` \| `legacy` \| `pure-python` |
| `--search` `--aligner` `--trim` `--tree` | override one backend |
| `--trim-method` | trimAl method (default `automated1`) |
| `-t, --threads` | threads for the search (default `1`) |
| `--keep-work` | keep the scratch directory (BLAST databases) |
| `--quiet` `-v, --verbose` | less / more console output |
| `--log-format` | `text` \| `json` (one event per line) |
| `--emit-json` | write `corason.json` to stdout; progress moves to stderr |

**Legacy spellings** are accepted so the published tutorial keeps working: `-q`, `-s`,
`--special_org`, `--rast_ids`, `--e_value`, `--cluster_radio`, `--e_cluster`, `--e_core`.

`--list` is **not** accepted. It was documented as taking genome indices with ranges
(`1,2,4:6`), but the Perl then opened `GENOMES/4.faa`, so it only ever worked when passed
full job ids — for which range expansion is meaningless. Use `--genomes` with paths.

---

## Exit codes

| code | meaning |
|---|---|
| `0` | success |
| `1` | the run could not complete — no homolog in the reference genome, every cluster filtered out, a missing binary. The message carries the remedy. |
| `2` | bad arguments, caught before any work begins |

Anything else is a bug; please report it with the traceback.
