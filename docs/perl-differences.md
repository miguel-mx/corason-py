# Differences from the Perl implementation

CORASON-py reimplements the method of
[Navarro-Muñoz *et al.* 2020](https://www.nature.com/articles/s41589-019-0400-9), not the
Perl source. Where the two disagree, this file says why. Anyone comparing a Python run
against a historical Perl run should read it first.

Line references are to
[`corason-conda`](https://github.com/miguel-mx/corason-conda) as of this writing.

Entries marked **[verified]** were reproduced against the bundled `EXAMPLE/` dataset.

---

## Bugs fixed

### The neighborhood window was asymmetric, and disagreed with the coloring window **[verified]**

`1_Context_text.pl:269` — `ContextArray()` draws the neighborhood with

```perl
for (my $i=$iniciar; $i < $peg+$ClusterSize; $i++) { ... }
```

which yields **2·r** genes: *r* upstream, *r−1* downstream. The cluster is therefore never
centered on the query. Meanwhile `getGenesContigReference()` — which BLASTs the reference
cluster to define the gene families ("colors") — uses

```perl
while ($peg <= $pegRef + $clusterSize) { ... }
```

covering **2·r + 1** genes.

The consequence is subtle. The reference gene at `pegRef + r` defines a color family that
is never drawn in the reference row, while homologs of it *are* drawn and colored in every
other cluster. The reference row visibly lacks a gene its neighbours display, and the
gene-family frequency chart counts a family the reference never shows.

Confirmed on the example query (`ctg2_515`, whose best hit in the reference genome `501926`
is `fig|6666666.279397.peg.231`, a GCN5-related N-acetyltransferase). With `-c 10` the
query's contig begins at `peg.226`:

| | window | genes |
|---|---|---|
| Perl, drawn | `peg.226`–`peg.240` | 15 |
| Perl, colored | `peg.226`–`peg.241` | 16 |
| CORASON-py | `peg.226`–`peg.241` | 16 |

`peg.241` is the gene the Perl colors but never draws.

Confirmed a second time, independently of the source, against the figure the project
publishes for this example
([`Joined.png`](https://github.com/miguel-mx/corason-conda-documentation/blob/main/Joined.png)).
Its reference row is read by gene size rather than by colour, since sizes are unambiguous
at that resolution. Walking outward from the query arrow, the published widths run
`1503, 471, 2991, 144, 1863, 3291, …` bp — a 144 bp sliver fourth and the 3,291 bp gene
sixth. That is `peg.240, 239, 238, 237, 236, 235`: the row begins at `peg.240`. A row
beginning at `peg.241` would lead with a 2,298 bp arrow, and none is drawn. Meanwhile the
published legend carries 16 swatches, and `peg.241` is the reference gene of the
sixteenth — *Superfamily I DNA and RNA helicase*, which CORASON-py finds in 6 of the 9
clusters. The published figure therefore omits from its reference row a gene that defines
one of its own legend entries, exactly as the source predicts.

**Now:** one symmetric window, `2·r + 1` genes, used by both the drawing and the coloring
step. `Contig.neighborhood()` is the single implementation.

### `specialCluster()` never selected the best cluster

`CoreCluster.pl:288` initializes `my $score = 0`, tests `if ($score <= $sp[7])`, and never
assigns `$score` again — so the test is always true and the loop keeps the **last** file in
`ls` order. Separately, `$sp[7]` is column 7 of the `.input` file, which holds *percent
identity*, not the bit score the variable name implies. This function chooses the reference
cluster whose gene functions are written into the report.

**Now:** the reference cluster is the query's best hit in the genome named by
`--reference`, ranked by bit score, and it is chosen once — in stage 1, where the gene
families are defined from it. Stage 4 reads `Cluster.is_reference` rather than
re-deriving the choice from files on disk.

*Implemented in `steps/context.py`; the stage-4 caller was removed rather than ported.*

### Gene family 100 rendered as white

`3_Draw.pl:529` computes `$color = $color % 100` against a palette keyed `1..100`, mapping
family 100 to 0 — which `fillColor()` treats as "no hit" and paints white.

**Now:** hues come from the golden angle, `(family_id * 137.508) % 360`. There is no
palette to exhaust and no modulus over the family id, so no family can land on the
no-hit sentinel. Genes without a family are drawn a neutral grey, distinct from every
generated hue — the Perl painted them white, i.e. invisible on a white page and
identical to family 100.

*Implemented in `report/colors.py`.*

### Colors were non-deterministic

`3_Draw.pl:514` — `Fill_Colors()` calls `rand()` with no seed, so the same data produces
different colors on every run.

**Now:** a family's colour is a pure function of its identifier, and the identifier is a
pure function of the reference gene's position. The same input always yields the same
figure. Because successive identifiers are *adjacent genes*, the golden angle also
guarantees that neighbouring arrows never share a hue: any two families within ten of
each other differ by at least 15° of hue, and the nearest pair sharing a colour is 377
identifiers apart — far outside any cluster, which spans `2·r + 1` genes.

*Implemented in `report/colors.py`.*

### Gene-family identifiers were non-deterministic **[verified]**

Distinct from the palette bug above, and not fixed by seeding `rand()`.

`1_Context_text.pl:759` — `BlastColor()` numbers the gene families by walking the reference
cluster in Perl hash order:

```perl
my $count=2;
for my $seq (keys %clusterGenes) {
        ...
        my $color=$count;
        ...
        $count++;
}
```

Perl has randomized hash iteration order per process since 5.18. Two runs over the same
eight keys on this machine:

```
6,3,7,8,1,5,4,2
1,4,8,6,2,7,3,5
```

So the integer naming a gene family is reassigned on every run. Which genes *group
together* is stable — BLAST decides that — but the **label** is not, therefore neither is
the palette index. The figure recolors on every run, and the `Frequency` table's family
numbers mean nothing across runs. Seeding `rand()` would have fixed the palette while
leaving the labels shuffled.

**Now:** a gene family is identified by the position of its reference gene along the
contig. Deterministic, and adjacent genes receive adjacent identifiers, which the palette
uses to keep neighbouring families visually distinct.

*Implemented in `steps/context.py`.*

### The cluster filter counted its own sentinels **[verified]**

`ReadingInputs.pl:21,41` keeps a cluster when column 4 of its `.input` holds at least three
distinct values:

```perl
my $coincidences=3; ## Becouse 0, and 1 are already coincidences
...
if (@unique>=$coincidences){ ... }
```

Column 4 holds `0` where a gene has no homolog in the reference cluster (`setColor()`
returns `$colorF=0`), `1` for the query hit itself (hardcoded at `1_Context_text.pl:252`),
and `2..N` for the gene families.

The comment shows the intent: "at least two real shared families." But `0` appears only
when the cluster *happens to contain* a gene with no homolog, so it is not a constant
offset:

| cluster (column 4) | real shared families | Perl verdict |
|---|---|---|
| `1, 5, 0` — one shared family, one no-hit gene | 1 | **kept** |
| `1, 5, 5` — one shared family, every gene has a hit | 1 | **dropped** |
| `1, 5, 6` — two shared families, no no-hit gene | 2 | kept |
| `1, 0, 0` — query only | 0 | dropped |

Rows 1 and 2 carry the same biological signal. The Perl keeps the one containing an
unrelated gene and discards the better-conserved one, because the no-hit sentinel counts
toward the threshold.

**Now:** shared gene families are counted explicitly, excluding the query's own family and
the no-homolog sentinel. The threshold is `--min-shared-families`, default 2, matching the
original's stated intent rather than its arithmetic.

*Implemented in `steps/filter.py`.*

### The exported GenBank records were structurally invalid **[verified]**

`GbkCreator.pl:44` builds every cluster's record around a seven-base sequence:

```perl
my $seq_obj = Bio::Seq->new(-seq => "aaaaaaa", -display_id => "$originalcontig");
```

while annotating its CDS features at their true coordinates on the source contig —
routinely in the hundreds of thousands. Every feature therefore lies outside the
sequence. Biopython and Artemis reject the file; `clinker` reads the features and ignores
the sequence, which is the only reason the export was ever usable.

**Now:** features are shifted so the cluster begins at position 1, and the record's length
is the cluster's span, so nothing lies outside the sequence. The bases are `N`, because
neither loader retains contig DNA — RAST `.txt` has no nucleotide column, and the GenBank
loader keeps translations. A `/note` on the `source` feature states this, along with the
true coordinates on the original contig, so the file cannot be mistaken for an assembly.
Each CDS keeps its `/translation`, its gene family, and its percent identity.

### Unreachable paralog branch

`allvsall.pl:135` — `if ($sp[2] > …) {…} elsif ($sp[2] > …) {…}`, with identical
conditions. The `elsif` was intended to retain paralogs with equal scores; it never
executes. The comment above it concedes the arbitrary choice:

```perl
if($sp[2] > $BH->{$sp[0]}{$o2}[0]) {
        $BH->{$sp[0]}{$o2} = [$sp[2], $sp[1]]; ## If the score is the same
                                               ## I will lost paralogs (same score and choose arbitrary one)
                                               ## It would be a good idea to improve this part
} elsif($sp[2] > $BH->{$sp[0]}{$o2}[0]) {
        push(@{$BH->{$sp[0]}{$o2}}, $sp[1]);
}
```

Because the surviving comparison is a strict `>`, an exact tie keeps whichever line
BLAST happened to print first — which is not a defined order among equal-scoring hits.

**Now:** reciprocal best hits are edges in a graph, and an exact tie resolves to the
lexicographically smaller member key, so the graph is identical on every run.

*Implemented in `steps/orthogroups.py`.*

### Arrows keyed by x-coordinate

`3_Draw.pl:458` stores each arrow in a hash keyed by its *rounded pixel x*:

```perl
if($dir eq '+'){ $ARROWS{$s1}=[$s1,$e1,$key,$dir,$color,…]; }
else           { $ARROWS{$e1}=[$s1,$e1,$key,$dir,$color,…]; }
```

Two genes beginning at the same pixel — routine at 85,000 bp across a fixed-width canvas —
silently overwrite each other, and one simply vanishes from the figure. The subsequent
`sort keys %ARROWS` then sorts those numeric keys **lexicographically**, so `100` is drawn
before `99`.

**Now:** `layout.py` returns arrows as a list, in the order the genes occur along the
contig. Nothing is keyed by a coordinate, so nothing can collide.

*Implemented in `report/layout.py`.*

### The tree's leaves are pinned to the arrow rows

`3_Draw.pl` scaled the arrow panel by `--rescale` (85,000 bp across the canvas) while
`nw_display -v 40` spaced the tree's leaves 40 pixels apart. Two independent coordinate
systems, laid beside each other, with nothing guaranteeing that leaf *i* sat on row *i*.

**Now:** both panels are generated from one `Figure`, and a tip's `y` is looked up from
the row of the cluster it labels — not from its position in the leaf list. Those differ
whenever stage 4 has to append a cluster absent from the tree, which is precisely the
case it already warns about.

This is what `tip_labels` (Newick tip token → cluster id) is for. Newick tips carry
sanitized labels, so no consumer can recover the mapping from the tree alone. Zipping
`leaf_order(newick)` against the row order would agree most of the time and misalign
every row after the first appended cluster.

### Rows are centred on the query gene's midpoint

`3_Draw.pl:420` sets `$X0` to the anchor's genomic *start*, and line 295 mirrors
minus-strand rows about the canvas centre (`$u = -$u + $w`), which holds that start fixed.
But on the minus strand a gene's 5' end is its `end`, so plus-strand and minus-strand rows
were aligned on opposite ends of the query gene — offset by its length, typically a
kilobase.

**Now:** rows are centred on the anchor's midpoint, which is invariant under mirroring.
The mirroring itself (`$DirCont == -1`) is kept: it makes the query arrow point right in
every row, so neighbourhoods can be compared by eye. Mirrored rows are marked as such, and
each arrow reports its true genomic strand as well as the one it is drawn with.

### `report.html` replaces `Contextos.svg`

The contract asks for a better output. The HTML report is self-contained and offline — no
CDN, no external stylesheet, no fonts — and adds what a static image cannot have: hovering
a gene names it, its product, coordinates and identity; clicking a gene or a legend swatch
highlights that family across every row at once, which is the question the figure exists
to answer. Truncated neighbourhoods and mirrored rows are flagged rather than left to
mislead, a key beneath the figure says what every mark means, and the run's warnings and
dropped clusters are on the page instead of in a `_Report` file nobody opens. Every protein
sequence is on the page too — one gene at a time in the inspector a click opens, and in
bulk as a collapsed FASTA appendix — so BLASTing a neighbour does not send the reader back
to the source annotation. The page closes with the method's citation and its DOI.

`corason.json` sits beside it and holds everything the page draws.

`figure.svg` is the publication export, rendered from the same geometry — and described by
the same sentences, both renderers calling `layout.reading_notes` — so the two figures
cannot disagree about where a gene sits or what a mark means. Four things separate it from
`Contextos.svg`:

- **One coordinate system.** `3_Draw.pl` drew the arrows itself and shelled out to
  `nw_display` for the tree, then spliced that foreign SVG in as raw XML. The panels had
  unrelated scales — `--rescale` (85000 bp across the canvas) against `-v 40` (pixels per
  leaf) — and nothing made a leaf land on the row it labelled.
- **`<title>` children are written, not patched in.** The Perl emitted `title=`
  *attributes*, which mean nothing in SVG, then ran two `perl -p -i -e` regexes over its
  own output to rewrite them as elements. A product containing `"` broke the regex.
- **A scale bar.** With `--rescale` and no bar, the reader could not recover how many base
  pairs a pixel was worth.
- **Byte-identical for identical input** — no timestamp, and none of `Fill_Colors()`'s
  unseeded `rand()`.

### Misreported defaults

`corason.pl:311` prints a `cluster_radio` default of 15 while `GetOptions` sets 10;
`corason.pl:314` prints a `rescale` default of 8500 while `GetOptions` sets 85000. Both are
unreachable-branch artifacts of comparing a value against the wrong constant.

**Now:** defaults live in one place (`corason.config.RunParams`) and are printed from it.

---

## Behavioral changes

### The query's homologs are ranked by bit score, not percent identity **[verified]**

`1_Context_text.pl:BestHits()` keeps, per organism, the hit with the greatest percent
identity:

```perl
if($refHits->{$name}{$org}[0]<$percent){
        $refHits->{$name}{$org}=[$percent,$peg];
}
```

Percent identity is computed over the aligned region alone, so a short, near-identical
local alignment outranks a full-length homolog at 40% identity. Bit score accounts for
alignment length, and is the standard criterion. The same confusion appears twice more:
in `CoreCluster.pl:specialCluster()`, where the variable is named `$score` but reads the
percent-identity column, and in `allvsall.pl:bestHit()`, which ranks the all-vs-all hits
that become reciprocal best hits — and therefore the orthogroups, and therefore the core
— by `$sp[2]`, column 3 of `outfmt 6`, again percent identity.

This matters more than it looks. The reference genome's best hit is the gene the reference
cluster is centred on, and the reference cluster is what defines every gene family. Picking
the wrong gene there re-colours the entire figure.

**Now:** anchors are ranked by bit score, with ties broken on contig and gene position so
that a run is reproducible.

### Every hit anchors a cluster; multiple HSPs do not **[verified]**

`ContextArray()` is called once per *hit*, not once per organism, so a genome carrying
three paralogs of the query contributes three rows. That behaviour is preserved.

BLAST's `outfmt 6` emits one line per HSP, so a single subject protein can appear several
times. The Perl pushed each line onto `@{$AllHits{...}}` and called `ContextArray()` for
each, writing the same `$orgs_$peg.input` file repeatedly — harmless only because the
filename collides.

**Now:** hits are collapsed to the best-scoring HSP per subject before anchoring, so one
homolog yields one cluster.

### Neighborhoods are positional, not arithmetic **[verified]**

The Perl locates a gene's neighborhood by integer arithmetic on its identifier: given a hit
at `peg.515`, it reads `peg.505` through `peg.524`. This works only because RAST numbers
CDS features sequentially along each contig — verified on `501926.txt`, where pegs 1..7283
are contiguous and coordinate-ordered, with contig boundaries at pegs 26, 47, 71, … across
188 contigs.

No other annotation source numbers genes this way. NCBI, Prokka, antiSMASH, and funannotate
all use opaque locus tags.

**Now:** CDS are indexed by position along their contig and the neighborhood is a slice.
The contig-boundary check — which the Perl bolted inside its loop as
`if ($contig0 eq $contig)` — falls out of the data structure.

### Gene identifiers are never parsed for integers **[verified]**

`fig|<genome>.peg.<N>` appears as a regex throughout the Perl. Identifiers now fall back
`locus_tag` → `protein_id` → `gene` → synthesized `{accession}_cds_{n}`, and no integer is
ever extracted from one.

### Compound locations are retained **[verified]**

Spliced eukaryotic CDS use `join(...)`. The Perl reads two integer columns from a flat
table and cannot represent an intron — which is why `run_funannotate_pipeline.sh`, clearly
intended for fungal genomes, sits unused in the original repository.

**Now:** `Gene.parts` holds the exon extents and `Gene.is_compound` flags them; the extents
reach `corason.json` as `GeneOut.parts` and the `gbk/` export writes `join(...)`.

Verified on five *Saccharomyces* genomes (28,114 CDS, 881 spliced, up to eight exons). A
spliced CDS emitted as one interval spanning its introns has a span that contradicts its
own `/translation` — yeast `RPS17A` becomes 809 bp of feature for a 136 aa protein needing
411 — and anything that re-translates the record gets nonsense. All 210 CDS exported from
the fungal run now have exon lengths matching their proteins exactly.

### Several CDS may share one `locus_tag` **[verified]**

Real NCBI annotation records *isoforms* of a locus as separate CDS features sharing its
`locus_tag` and differing only in `protein_id`. *E. coli* K-12 (`NC_000913.3`) has nine
such loci: alternative start codons (`mrcB`/PBP-1Bγ, `clpB`/ClpB80, `cobB`/CobB-S, and
`infB`, which has three) and programmed ribosomal frameshifts (`dnaX` τ/γ, `copA`, both
carrying `join()` locations). *S. paradoxus* has four.

Nothing in the Perl could hit this — RAST peg identifiers are unique by construction — and
neither the identifier fallback chain nor `Gene.index` anticipated it. The first run
against real NCBI data aborted with `duplicate gene identifier 'b0149'`.

Keeping both features would be wrong twice over. `Gene.index` is the gene's *ordinal along
its contig*, so a duplicated locus pushes every later gene along and a `--radius 10` window
spans fewer real genes than it claims; and the figure would draw two overlapping arrows for
one locus.

**Now:** CDS sharing an identifier collapse to one gene, keeping the longest product — the
primary, full-length isoform in every case above — with coordinates breaking ties so the
choice never depends on the order features appear in the file. The count is reported.

### Non-standard genetic codes and alternative start codons are honored **[verified]**

When a CDS carries no `/translation` — the funannotate and bare-Prokka case — the sequence
is translated from the contig. Two details decide whether the result is right, and the
Perl, which only ever read a precomputed amino-acid column, encodes neither.

**`/transl_table`.** *Mycoplasma* uses genetic code 4, where `TGA` is tryptophan rather
than a stop. Verified against *Mycoplasmoides genitalium* G37 (`NC_000908.2`, all 524 CDS
declaring `transl_table=4`, 285 of the first 400 containing an internal `TGA`): translating
under the bacterial default truncates 142 of the first 200 proteins.

**The initiator.** A CDS may open with `GTG`, `TTG`, `ATT` or `CTG`, all of which encode
methionine *as an initiator* and valine, leucine or isoleucine anywhere else. GenBank
writes `M`. A naive `translate()` writes the literal residue, differing from the record's
own `/translation` in exactly the first position — for *M. genitalium*, in 61 of 504
proteins. `/codon_start` is honored too, for a CDS truncated by a contig edge.

**Now:** with `/translation` stripped from all 504 *M. genitalium* CDS, every derived
protein matches the original exactly.

### Features that would poison the BLAST database are skipped **[verified]**

* **Pseudogenes** (`/pseudo`, `/pseudogene`) are dropped rather than translated.
* **CDS lying entirely in an assembly gap** are dropped. A CDS annotated across a run of
  `N` translates to `XXXXXXXX…`; Biopython returns this without complaint, and draft
  genomes are full of them.
* **RNA features** are excluded. The Perl's lookup pattern,
  `fig|[0-9]*.[0-9]*.[a-z]*.$peg\t`, has `[a-z]*` matching either `peg` or `rna`, and is
  unanchored with an unescaped `.`.

Each is counted and reported once, not per feature.

### The reference cluster can never be filtered out

`ReadingInputs.pl` treats the reference like any other `.input` file. It normally passes —
it shares every family but the query's own with itself, since it is what defines them — but
a reference whose neighborhood is truncated against a short contig defines fewer families
than the threshold demands, and the Perl would `rm` the very cluster the rest of the
pipeline is written against.

**Now:** the reference cluster is retained unconditionally. Falling below the threshold
raises a warning naming the likely cause rather than deleting it.

### Filtering is a decision, not a deletion

`ReadingInputs.pl` deleted each rejected cluster's `.input`, `.input2` and `MINI/*.faa`
with backtick `rm`, shelled out to `GbkCreator.pl` once per survivor, and returned its
verdict by printing `"$relevant\t$list"` on stdout for `corason.pl` to parse. A rejected
cluster left no trace, so a user asking why an organism is absent from the figure had
nothing to read.

**Now:** stage 2 is a pure function returning kept clusters, dropped clusters, and the
shared-family count of each. Every drop is warned, and a genome that loses its last
cluster — and so vanishes from the tree entirely — is named as such. Writing GenBank files
belongs to the report layer.

### The frequency table is a result, not a file

`$outname/Frequency` was written by `ReadingInputs.pl` and read by nothing. It is now part
of the stage's return value, and reaches `corason.json`. As in the Perl it counts *clusters
containing* a family, not genes: a cluster holding three members of one family contributes
one. Families defined by the reference but surviving in no cluster are reported with a
count of zero rather than omitted.

### Orthogroups are connected components, not cliques

This is the largest methodological change in the port, and it makes CORASON-py's core
slightly **more inclusive** than the Perl's.

`allvsall.pl:SelecGroup()` emits, for each gene, a row of its bidirectional best-hit
partners across every cluster. `2_OrthoGroups.pl:196` then reduces those rows with

```sh
cut -f2-$COLS OUTSTAR/Out.Ortho | sort | uniq -c | awk '$1 > $MIN'
```

where `$MIN` is `NUM-1`. A row survives only if `NUM` *identical* copies of it exist —
one emitted by each member gene. Two members emit the same row only when their partner
tables agree, so surviving the `uniq -c` requires every member to be the reciprocal best
hit of every other. The routine is called `Star()`, but what it computes is a **clique**
in the reciprocal-best-hit graph.

Connected components admit a group in which one pairwise best hit disagrees — say
`a--b--c` with no `a--c` edge, which arises routinely when `c` is the most diverged of
the three. The Perl silently discarded such a gene from the core. That is a defensible
choice, but it is not the one its own documentation describes, and it costs core genes
precisely in the divergent clusters that carry the most phylogenetic signal.

**Now:** orthogroups are the connected components of the reciprocal-best-hit graph
(`networkx`). The relaxation is bounded by the single-copy requirement below.

**Consequence:** a run may find core genes the Perl would have missed, giving a longer
supermatrix and, potentially, a different leaf order. This compounds with the aligner and
trimmer changes noted under *Toolchain changes*: **results are not bit-identical to the
2019 paper.**

### An orthogroup holding two genes of one cluster cannot be core

Reciprocal best hits only ever join genes of *different* clusters, but components chain:
`a1--b1`, `a2--b2`, `b2--c1`, `c1--a1` is one component containing both `a1` and `a2`.
Each core orthogroup becomes one block of the concatenated supermatrix, where a cluster
is a row — so a group offering two candidate sequences for one row, and no rule to choose
between them, cannot be used.

The Perl never faced this: its clique requirement excludes such groups as a side effect,
since `a1` and `a2` are not each other's best hits.

**Now:** components are checked for single copy per cluster. Those that fail are reported
with the clusters they duplicate, and excluded from the core — not from the output, so a
user can see why a promising group was skipped and lower `--e_core` if the chaining looks
spurious.

### Presence in every cluster is a parameter, not a constant

`awk '$1 > $NUM-1'` hardcodes "the orthogroup must appear in all `NUM` clusters." One
cluster truncated against a contig edge — common; the ten example genomes span 2,586
contigs — therefore collapses the core to zero, and `CoreCluster.pl:153` silently
downgrades the run to a single-gene tree.

**Now:** `--core-fraction`, default `1.0`, reproduces the original. Lower it for draft
genomes. A core too small to concatenate warns and names the remedy rather than passing
an empty file downstream.

### Cluster membership is carried, not parsed out of a header

`allvsall.pl:bestHit()` recovers which group a sequence belongs to with

```perl
if($sp[0] =~ m/\|(\d+\_\d+)$/) { $o1 = $1; }
```

against headers that `header2.pl` built as `<peg>|<rast_job>_<peg>`. The captured value
is a *cluster* id, despite the variable being named `$org` — and the pattern only matches
digit-underscore-digit, so it is RAST-specific in the same way the peg arithmetic was.

**Now:** membership is a dict from surrogate id to cluster, and no identifier is parsed.

### A gene's own cluster is skipped

`bestHit()` contains `#if($o1 eq $o2) { next; }`, commented out. Every gene is therefore
its own best hit within its own cluster, and trivially bidirectional with itself, so the
Perl builds self-loops it then ignores. Same-cluster pairs are now skipped outright.

### A cluster missing from an orthogroup becomes gaps, not a deleted row

Each core orthogroup is one block of the concatenated supermatrix, and each cluster is
one row. `multiAlign_gb.pl:81-87` writes the block by looping over the expected clusters
and interpolating a hash it may not have populated:

```perl
for (my $i=0;$i<$num;$i++){
        print ORDEN "$hashFastaH{$sorted_clust[$i]}";
}
```

A cluster absent from that orthogroup's alignment interpolates the empty string. The row
is not gapped — it is *deleted*, and every row below it shifts up by one within the
block, silently pairing each cluster's sequence with the wrong neighbour's from that
point on. The Perl never hit this, because its clique-plus-all-clusters core rule
guarantees every cluster is present in every block. Relaxing either rule exposes it.

**Now:** blocks are keyed by cluster and padded explicitly with `-` to the block width.
`reconcile_trim()` guarantees trimming cannot remove a row either. The count of all-gap
block-rows is reported, since a supermatrix that is mostly gaps is a weak tree.

### The fallback ladder is climbed lazily

`CoreCluster.pl:117-139` builds the `PrincipalHits` tree — align, Gblocks, FastTree,
`nw_display` — *unconditionally*, writing `$queries_tree.svg`, before it has any idea
whether a core exists. Lines 195-205 then rebuild the tree from the core and overwrite
the same SVG. The first tree is discarded whenever the analysis succeeds.

**Now:** three ordering methods, each attempted only when the one above it fails:

| method | when | source |
|---|---|---|
| `core` | ≥ 2 core orthogroups | supermatrix tree |
| `anchor` | core too small, or the supermatrix would not align | tree of the query's homologs |
| `bitscore` | nothing aligns | no tree; rank by the query's bit score |

A backend failure on one rung is a warning and a fallback, not a crash. `TreeResult.method`
records which rung produced the row order, so the report can say so.

### Gblocks' "unshaved" retry is subsumed

Lines 131-139 rebuild the anchor tree from the *untrimmed* alignment when the trimmed one
yields no tree — the Perl's comment calls it "last hope, if the enzyme tree cant be
produced this may be due tu the shave". `reconcile_trim()` already returns the untrimmed
alignment whenever a trimmer removes every column, so there is one code path where the
Perl had two, and it applies to the core blocks as well as the anchor alignment.

### Leaf labels are made Newick-safe before inference, not after

`Rename_Ids_Star_Tree.pl` substitutes organism names into the finished Newick string.
Organism names routinely contain spaces, dots, and parentheses — `Streptomyces sp. H021`,
`Streptomyces sp. (draft)` — and parentheses are structural in Newick, so the substituted
tree can fail to reparse.

**Now:** tips carry sanitized tokens through alignment and inference, and are mapped back
to cluster ids afterwards. Two labels that sanitize to the same token are suffixed apart,
because a collision would merge two rows of the figure.

### The bit-score fallback does not shell out to `grep`

`blast_sort()` reconstructs a `peg.N|org` string from each `.input` filename, then runs
`grep -n -m1` against the BLAST output and sorts clusters by the matching *line number*.
The bit score is already known. Ties, which `grep` resolved by file order, now break on
cluster id.

### Organism names are made unique **[verified]**

Names become Newick leaf labels, where duplicates make the tree ambiguous and silently
collapse rows in the figure. Genomes sharing an organism name are disambiguated by
accession, or by filename when the accession does not separate them.

### A paralog's suffix is decided after filtering, not before

An organism name does not identify a row when one genome contributes several paralogous
neighbourhoods, so such rows are suffixed with their anchor gene:
`Streptomyces virginiae LGUV01 [fig|6666666.279409.peg.4339]`.

Stage 1 cannot know which of those rows survive. Deciding there — as the label's first
implementation did — suffixes a genome's clusters as soon as it yields two *candidates*,
and stage 2 then drops the paralogs that share too little with the reference. The survivor
keeps a suffix that distinguishes it from rows nobody can see, and from nothing in the
figure. In the `EXAMPLE/` run this disfigured three of the nine rows.

**Now:** stage 2 relabels its survivors. A genome left with one cluster is labelled by its
organism alone; genomes keeping two or more retain the suffix, which there earns its place.
The rows, the legend, and `tree.newick` all carry the relabelled name.

Warnings are the exception, and deliberately: they are emitted *before* the relabelling and
keep the full suffix, as does the dropped-cluster table. Two truncation warnings against the
same genome must be attributable to the neighbourhood that raised each one.

### The `.faa` file is no longer read **[verified]**

A RAST genome is a `{id}.faa` / `{id}.txt` pair, but column 12 of the `.txt` already holds
the amino-acid sequence. Verified: `501926.faa` contains exactly the 7,283 records that
`501926.txt` describes as `peg` features. Only the `.txt` is parsed; the `.faa` is used
solely to recognize the directory as RAST-formatted.

---

## Interface changes

### `--reference` replaces `-s` and accepts more than a job id **[verified]**

The Perl's `--special_org` took a bare RAST job id. `--reference` matches a filename stem,
any accession, or the organism name, case-insensitively. `-s` remains as an alias.

### `--list` is removed

Documented as accepting genome indices with ranges — `1,2,4:6` — but `get_lista()` validates
the elements as bare integers and expands the ranges, while `makeDB()` then opens
`GENOMES/$element.faa`. So `4:6` looked for `GENOMES/4.faa`, and the syntax only ever
worked when passed full job ids, for which range expansion is meaningless.

**Now:** `--genomes` accepts a directory, a glob, or explicit paths.

### The pipeline is a library call, not a chain of scripts

`corason.pl` shells out to `CoreCluster.pl`, which shells out to `1_Context_text.pl`,
`ReadingInputs.pl`, `2_OrthoGroups.pl`, `multiAlign_gb.pl`, `Concatenador.pl` and
`3_Draw.pl`. Each stage hands the next a set of files in the output directory, parsed back
with `cut`, `grep` and `split(/\t/)`. `system(...)` return codes are never checked, so a
missing MUSCLE produces an empty file and the run continues to a meaningless tree.
`1_Context_text.pl` hardcodes the relative path `GENOMES/`, so the tool only runs if you
`cd EXAMPLE` first.

**Now:** `corason.run.run(params) -> RunOutcome`. No `cwd` dependence, no globals, one
serialization point. The CLI is a thin translation of arguments into `RunParams`; a future
FastAPI worker calls the same function. Every backend is constructed and version-probed
*before* stage 1, so an absent binary is a startup error with an install command attached
rather than a failure forty minutes in.

Scratch space is a temporary directory, removed on exit unless `--keep-work`. The Perl's
`cleanFiles()` deleted eleven intermediates from the *output* directory, among them
`rm $outname_dir/*.txt` — which takes any file the user had put there.

### Exit codes distinguish misuse from failure

`corason.pl` exits 0 whatever happens. Now: `2` for bad arguments (validated against
`RunParams` before any work begins), `1` for a run that could not complete — no homolog in
the reference genome, every cluster below `--min-shared-families`, a missing binary — each
carrying the remedy in its message, and `0` on success. Anything else keeps its traceback,
because it is a defect rather than the user's problem.

### GenBank is the primary input format

RAST `.faa`/`.txt` pairs remain supported and are autodetected. Both loaders produce
identical `Gene` and `Contig` objects, so nothing downstream can tell them apart — this is
asserted directly in `tests/test_loader_equivalence.py`.

---

## Toolchain changes

| Original | Now | Why |
|---|---|---|
| MUSCLE (v3 *and* v5 CLIs) | `pyfamsa`, in-process | `CoreCluster.pl:122` calls `muscle -align`, which is v5 syntax, while `corason.yml` pins no version. The committed Perl cannot run against the conda environment shipped beside it. |
| Gblocks 0.91b | `pytrimal`, in-process | A 2002 binary, vendored as a `.tar.Z`, which exits non-zero on success, writes a stray `.htm`, and hangs on any malformed invocation. |
| `nw_display`, `nw_labels`, `nw_topology` | `Bio.Phylo` | Removes the `newick_utils` dependency entirely. |
| `blastp`, `makeblastdb` | unchanged | The only remaining required binary. |
| `FastTree` | unchanged, optional | `--tree nj` falls back to Biopython, giving a pure-Python path. |

`--preset legacy` selects MUSCLE + Gblocks + FastTree for anyone who needs the original
toolchain. Backends are constructed and version-probed *before* any stage runs, so a
missing binary is a startup error with a remedy attached rather than a failure forty
minutes into a job.

### Every external invocation carries a deadline **[verified]**

Gblocks invoked with no arguments — or with `-h`, with `-?`, or with a filename that does
not exist — opens an interactive menu and waits. It keeps waiting even when stdin is
`/dev/null`, because it re-prompts on EOF rather than exiting. A naive version probe
therefore hangs forever.

Measured: `Gblocks`, `Gblocks -h`, `Gblocks -?`, and `Gblocks nonexistent.faa` all fail to
terminate within 5 s. Only a readable alignment file makes it exit — and it prints no
version string in that case, which is why `GblocksTrimmer` reports its version as
`unknown` and is never invoked to ask.

**Now:** `run()` accepts a timeout and raises `ToolTimeout`, version probes are bounded at
10 s and degrade to `"unknown"`, and Gblocks and MUSCLE run under a 600 s ceiling. The
Perl's `system(...)` had no deadline and no way to notice.

### Tool version strings are parsed with a lookbehind, not `\b` **[verified]**

MUSCLE v3 announces itself as `MUSCLE v3.8.1551 by Robert C. Edgar`. There is no word
boundary between `v` and `3`, so a `\b`-anchored version pattern begins matching at the
*second* number and extracts `8.1551` — which parses to major version 8, selecting the v5
command-line interface for a v3 binary. This is the precise failure that motivated
replacing MUSCLE in the first place, and it is easy to reintroduce while trying to detect
it. The pattern is anchored with `(?<![\d.])` and tested against the real banner strings of
MUSCLE v3, MUSCLE v5, BLAST+, FastTree, DIAMOND, and Gblocks.

### Identifiers are surrogated before every subprocess **[verified]**

BLAST parses `|` as a seqid separator and rewrites headers containing it. The Perl built
its identifiers around exactly that character — `fig|6666666.279397.peg.231|501926` — and
also relied on MUSCLE and Gblocks preserving header text they are both known to mangle.

**Now:** sequences are renamed `s0, s1, …` before any binary sees them, and restored
afterwards. No tool ever observes a real identifier.

### Trimming may remove columns but never sequences **[verified]**

trimAl silently drops rows that consist only of gaps in the retained columns, and an
aggressive method (`strict`, `nogaps`, `automated1`) can remove every column outright.
Each orthogroup alignment becomes one block of a concatenated supermatrix, so a vanished
row would shift every row after it and corrupt the tree.

**Now:** `reconcile_trim()` guarantees the output sequence set and order match the input.
Zero columns left → the untrimmed alignment is kept. Sequences dropped → they are
reinstated as all-gap rows, which is what "no data in these columns" honestly means. Both
paths warn.

**Consequence:** FAMSA is not MUSCLE and trimAl is not Gblocks. Different alignments
produce different supermatrices, hence different branch lengths and occasionally a
different leaf order — which is the row order of the figure. **Results are not bit-identical
to the 2019 paper.** Defaults were chosen for correctness and installability.
