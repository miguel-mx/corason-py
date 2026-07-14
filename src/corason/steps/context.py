"""Stage 1 -- find the query's homologs, extract their neighborhoods, assign gene families.

Re-derived from ``1_Context_text.pl``, which does three things in one pass:

1. Concatenate every protein of every genome into one BLAST database, and search the
   query against it. Each surviving hit anchors a cluster.
2. Take the neighborhood of the *reference* genome's hit -- the reference cluster --
   and search each of its genes back against the same database. This is what assigns
   every gene of every cluster to a **gene family**, and it is why homologous genes
   line up in columns across the rows of the figure.
3. Emit one ``.input`` file per cluster.

Four departures from the Perl, each recorded in docs/perl-differences.md:

**One window, symmetric.** ``ContextArray()`` drew ``[peg-r, peg+r-1]`` while
``getGenesContigReference()`` colored ``[peg-r, peg+r]``. The reference row therefore
lacked a gene whose family its neighbours displayed. Both now use
:meth:`Genome.neighborhood_of`.

**Deterministic family ids.** The Perl numbered families from ``$count=2`` while
iterating ``keys %clusterGenes`` -- randomized per process since Perl 5.18, so families
were relabelled on every run. Here a family's id is its reference gene's 1-based
position along the reference cluster.

**No ``0`` sentinel.** A gene with no homolog in the reference cluster has
``family=None``, not family ``0`` in the same integer column as real families. The
Perl's cluster filter then counted that sentinel as a shared family.

**Anchors are chosen by bit score.** ``BestHits()`` ranked a genome's hits by percent
identity, so a short, high-identity local alignment outranked a full-length homolog at
40%. Bit score accounts for alignment length and is the standard choice.

One speedup falls out for free. The Perl ran one ``makeblastdb`` + ``blastp`` per gene
of the reference cluster (21 invocations at the default radius), and shelled out to
``grep`` once per gene per genome to look coordinates up. Here the reference genes are
one multi-FASTA query in a single search, and coordinates are already in memory.
"""

from __future__ import annotations

import logging
from dataclasses import dataclass
from pathlib import Path
from typing import Callable, Iterable

from ..backends import Database, Hit, SearchBackend, Sequence, from_fasta
from ..config import RunParams
from ..models import Cluster, ClusterGene, Gene, GeneFamily, Genome

logger = logging.getLogger(__name__)

WarnFn = Callable[..., None]
"""``(scope, message, remedy="") -> None``. :meth:`corason.console.Console.warn` fits."""

_KEY_SEP = "::"


class ContextError(RuntimeError):
    """Stage 1 cannot produce a usable set of clusters."""


@dataclass(frozen=True, slots=True)
class ContextResult:
    """Everything stage 1 hands to stage 2."""

    query: Sequence
    clusters: list[Cluster]
    reference_cluster: Cluster
    families: dict[int, GeneFamily]
    database: Database

    @property
    def n_hits(self) -> int:
        return len(self.clusters)

    @property
    def genomes_hit(self) -> int:
        return len({c.genome_id for c in self.clusters})


def gene_key(genome_id: str, gene_id: str) -> str:
    """A run-unique handle for a gene.

    Gene ids are unique within a genome but not across genomes -- two GenBank files
    both numbering their CDS ``cds_1`` is normal. Backends surrogate this string away
    before any subprocess sees it, so it is free to contain whatever the annotation did.
    """
    return f"{genome_id}{_KEY_SEP}{gene_id}"


def load_query(path: Path, warn: WarnFn | None = None) -> Sequence:
    """Read the query protein. Extra records are ignored, with a warning."""
    records = from_fasta(path.read_text())
    if not records:
        raise ContextError(f"{path}: no FASTA records found")
    if len(records) > 1 and warn:
        warn(
            path.name,
            f"query file holds {len(records)} records; using the first ({records[0].id})",
            "split the file and run CORASON once per query",
        )
    if not records[0].seq:
        raise ContextError(f"{path}: query record {records[0].id!r} has no sequence")
    return records[0]


def build_context(
    *,
    query: Sequence,
    genomes: list[Genome],
    reference: Genome,
    params: RunParams,
    search: SearchBackend,
    workdir: Path,
    warn: WarnFn | None = None,
) -> ContextResult:
    """Run stage 1. See the module docstring for how it differs from the Perl."""
    proteins, index = _protein_index(genomes)
    logger.debug("indexed %d proteins from %d genomes", len(proteins), len(genomes))

    database = search.make_db(proteins, workdir / "proteins")

    anchors = _find_anchors(
        query=query,
        database=database,
        index=index,
        params=params,
        search=search,
    )
    _warn_genomes_without_hits(genomes, anchors, index, warn)

    reference_anchor = _reference_anchor(anchors, index, reference, query)
    reference_genes, _ = reference.neighborhood_of(reference_anchor, params.radius)

    families = {
        family_id: GeneFamily(id=family_id, reference_gene_id=gene.id, product=gene.product)
        for family_id, gene in enumerate(reference_genes, start=1)
    }
    assignment = _assign_families(
        reference_genes=reference_genes,
        database=database,
        params=params,
        search=search,
    )

    clusters = _build_clusters(
        anchors=anchors,
        index=index,
        assignment=assignment,
        reference_anchor=reference_anchor,
        params=params,
        warn=warn,
    )
    reference_cluster = next(c for c in clusters if c.is_reference)
    return ContextResult(
        query=query,
        clusters=clusters,
        reference_cluster=reference_cluster,
        families=families,
        database=database,
    )


# ---------------------------------------------------------------------------
# 1. every protein, once
# ---------------------------------------------------------------------------


def _protein_index(
    genomes: Iterable[Genome],
) -> tuple[list[Sequence], dict[str, tuple[Genome, Gene]]]:
    sequences: list[Sequence] = []
    index: dict[str, tuple[Genome, Gene]] = {}

    for genome in genomes:
        for gene in genome.genes():
            key = gene_key(genome.id, gene.id)
            if key in index:
                raise ContextError(
                    f"{genome.id}: duplicate gene identifier {gene.id!r}. "
                    "Identifiers must be unique within a genome."
                )
            index[key] = (genome, gene)
            sequences.append(Sequence(key, gene.translation))

    if not sequences:
        raise ContextError("no proteins found in any genome")
    return sequences, index


# ---------------------------------------------------------------------------
# 2. the query's homologs -- one cluster each
# ---------------------------------------------------------------------------


def _find_anchors(
    *,
    query: Sequence,
    database: Database,
    index: dict[str, tuple[Genome, Gene]],
    params: RunParams,
    search: SearchBackend,
) -> dict[str, Hit]:
    """The best hit on each subject gene, keyed by :func:`gene_key`.

    Every hit anchors its own cluster -- a genome with three paralogs of the query
    contributes three rows, as in the Perl, which called ``ContextArray()`` once per
    hit rather than once per organism.

    A single subject may appear on several lines of ``outfmt 6`` when BLAST reports
    more than one HSP. Those are one homolog, not several, so they collapse to their
    best-scoring row.
    """
    hits = search.search(
        [query],
        database,
        evalue=params.evalue,
        min_bitscore=params.min_bitscore,
        threads=params.threads,
        max_targets=database.size,
    )
    if not hits:
        raise ContextError(
            f"the query {query.id!r} has no homolog at e <= {params.evalue:g} "
            f"in any of the {len({g.id for g, _ in index.values()})} genomes. "
            "Raise --e_value, or check that the query is a protein sequence."
        )

    best: dict[str, Hit] = {}
    for hit in hits:
        if hit.subject not in index:
            continue  # defensive: a subject the database has but we do not
        incumbent = best.get(hit.subject)
        if incumbent is None or hit.bitscore > incumbent.bitscore:
            best[hit.subject] = hit
    return best


def _reference_anchor(
    anchors: dict[str, Hit],
    index: dict[str, tuple[Genome, Gene]],
    reference: Genome,
    query: Sequence,
) -> Gene:
    """The gene of the reference genome the query came from.

    Ranked by bit score. The Perl ranked by percent identity (``BestHits()``), which
    prefers a short, near-identical local alignment over a full-length homolog.
    """
    candidates = [
        (hit, index[key][1]) for key, hit in anchors.items() if index[key][0] is reference
    ]
    if not candidates:
        raise ContextError(
            f"the query {query.id!r} has no homolog in the reference genome "
            f"{reference.name!r} ({reference.id}). The reference must be the genome the "
            "query was taken from -- check --reference, or raise --e_value."
        )
    # Sort, not max(): a tie must resolve the same way on every run.
    candidates.sort(key=lambda pair: (-pair[0].bitscore, pair[1].contig, pair[1].index))
    return candidates[0][1]


def _warn_genomes_without_hits(
    genomes: list[Genome],
    anchors: dict[str, Hit],
    index: dict[str, tuple[Genome, Gene]],
    warn: WarnFn | None,
) -> None:
    if warn is None:
        return
    with_hits = {index[key][0].id for key in anchors}
    for genome in genomes:
        if genome.id not in with_hits:
            warn(genome.name, "no homolog of the query; contributes no cluster")


# ---------------------------------------------------------------------------
# 3. gene families, from the reference cluster
# ---------------------------------------------------------------------------


def _assign_families(
    *,
    reference_genes: list[Gene],
    database: Database,
    params: RunParams,
    search: SearchBackend,
) -> dict[str, tuple[int, float]]:
    """Map every gene in the run to ``(family_id, percent_identity)``.

    One search with the reference cluster as a multi-FASTA query, rather than the
    Perl's one ``makeblastdb`` + ``blastp`` per reference gene.

    A gene may hit several reference genes -- paralogs within the cluster. The Perl's
    ``setColor()`` kept the family with the highest percent identity; so do we, and a
    tie resolves to the lower family id so the result does not depend on hit order.
    """
    queries = [
        Sequence(str(family_id), gene.translation)
        for family_id, gene in enumerate(reference_genes, start=1)
    ]
    hits = search.search(
        queries,
        database,
        evalue=params.e_cluster,
        threads=params.threads,
        max_targets=database.size,
    )

    assignment: dict[str, tuple[int, float]] = {}
    for hit in hits:
        family = int(hit.query)
        incumbent = assignment.get(hit.subject)
        if incumbent is None:
            assignment[hit.subject] = (family, hit.identity)
            continue
        held_family, held_identity = incumbent
        if hit.identity > held_identity or (
            hit.identity == held_identity and family < held_family
        ):
            assignment[hit.subject] = (family, hit.identity)
    return assignment


# ---------------------------------------------------------------------------
# 4. the clusters themselves
# ---------------------------------------------------------------------------


def _build_clusters(
    *,
    anchors: dict[str, Hit],
    index: dict[str, tuple[Genome, Gene]],
    assignment: dict[str, tuple[int, float]],
    reference_anchor: Gene,
    params: RunParams,
    warn: WarnFn | None,
) -> list[Cluster]:
    ordered = sorted(
        anchors.items(),
        key=lambda item: (index[item[0]][0].id, index[item[0]][1].contig, index[item[0]][1].index),
    )
    per_genome = _count_per_genome(anchors, index)

    clusters: list[Cluster] = []
    for key, hit in ordered:
        genome, anchor = index[key]
        genes, truncated = genome.neighborhood_of(anchor, params.radius)

        cluster_genes = []
        for gene in genes:
            family, identity = assignment.get(gene_key(genome.id, gene.id), (None, 0.0))
            cluster_genes.append(
                ClusterGene(
                    gene=gene,
                    family=family,
                    identity=identity,
                    is_anchor=gene is anchor,
                )
            )
        cluster = Cluster(
            id=f"{genome.id}__{anchor.id}",
            label=_label(genome, anchor, ambiguous=per_genome[genome.id] > 1),
            genome_id=genome.id,
            organism=genome.name,
            contig=anchor.contig,
            genes=cluster_genes,
            anchor_id=anchor.id,
            query_identity=hit.identity,
            query_evalue=hit.evalue,
            query_bitscore=hit.bitscore,
            truncated=truncated,
            is_reference=anchor is reference_anchor,
        )
        clusters.append(cluster)

        if warn is not None:
            _warn_about(cluster, genome, anchor, params, warn)

    return clusters


def _count_per_genome(
    anchors: dict[str, Hit], index: dict[str, tuple[Genome, Gene]]
) -> dict[str, int]:
    counts: dict[str, int] = {}
    for key in anchors:
        genome_id = index[key][0].id
        counts[genome_id] = counts.get(genome_id, 0) + 1
    return counts


def _label(genome: Genome, anchor: Gene, *, ambiguous: bool) -> str:
    """A leaf label. Organism names are already unique; paralogs within one are not.

    Newick sanitization happens at the tree backend, not here, so the label stays
    readable in the JSON and the report.
    """
    return f"{genome.name} [{anchor.id}]" if ambiguous else genome.name


def _warn_about(
    cluster: Cluster, genome: Genome, anchor: Gene, params: RunParams, warn: WarnFn
) -> None:
    if cluster.truncated:
        message = _truncation_message(genome, anchor, len(cluster), params.radius)
        remedy = ""
        # A truncated reference cluster is worse than a truncated ordinary one: it is
        # what defines the gene families, so every other row loses columns with it, and
        # --min-shared-families is then judged against the smaller set.
        if cluster.is_reference:
            message += (
                "; it defines the gene families, so every other cluster is compared "
                "against the fewer families this window holds"
            )
            # Not "lower --radius": the genes are past the end of the contig, so no
            # window recovers them, and a smaller one would define fewer families still
            # -- worsening the very problem the message describes.
            remedy = (
                "no --radius recovers genes past a contig edge; to define more "
                "families, pick a reference whose homolog sits further from one (-s), "
                "or a more contiguous assembly of this genome"
            )
        warn(cluster.label, message, remedy)
    if cluster.anchor.family is None:
        warn(
            cluster.label,
            "the query's homolog here matches no gene of the reference cluster "
            f"at e <= {params.e_cluster:g}",
            "raise --e_cluster",
        )


def _truncation_message(genome: Genome, anchor: Gene, kept: int, radius: int) -> str:
    wanted = 2 * radius + 1
    held = len(genome.contigs[anchor.contig])
    return (
        f"neighborhood truncated: contig {anchor.contig} holds {held} CDS, "
        f"wanted {wanted}, kept {kept}"
    )
