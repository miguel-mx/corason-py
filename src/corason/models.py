"""Core genomic data model.

Coordinates are 0-based half-open ``[start, end)`` throughout, matching Biopython
and Python slicing. Conversion to the 1-based inclusive convention happens only
at the I/O boundary (GenBank, RAST) and in output rendering.

Strand is ``+1`` / ``-1``.

The central departure from the Perl: a gene's neighborhood is a *slice of the CDS
list of its contig*, not integer arithmetic on its identifier. ``Gene.index`` is
the gene's ordinal position among the CDS features of its contig, assigned after
sorting by coordinate. The original recovered this ordering by parsing the ``N``
out of ``fig|<genome>.peg.<N>``, which only works for RAST annotations.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import Iterator


@dataclass(slots=True)
class Gene:
    """A single CDS feature."""

    id: str
    """Stable identifier: locus_tag, else protein_id, else gene, else synthesized."""

    contig: str
    index: int
    """0-based ordinal among the CDS of this contig, sorted by start coordinate."""

    start: int
    end: int
    strand: int
    product: str
    translation: str

    is_compound: bool = False
    """True when the CDS has a spliced/joined location (introns, ribosomal slippage)."""

    parts: list[tuple[int, int]] = field(default_factory=list)
    """Exon extents for compound features; empty when ``is_compound`` is False."""

    @property
    def length(self) -> int:
        """Extent on the contig, in base pairs (spans introns for compound features)."""
        return self.end - self.start

    @property
    def strand_symbol(self) -> str:
        return "+" if self.strand >= 0 else "-"


@dataclass(slots=True)
class Contig:
    """One replicon or assembly contig, holding its CDS in coordinate order."""

    id: str
    genes: list[Gene] = field(default_factory=list)
    length: int | None = None

    def __len__(self) -> int:
        return len(self.genes)

    def neighborhood(self, index: int, radius: int) -> tuple[list[Gene], bool]:
        """Return the CDS within ``radius`` positions of ``index``, and whether it clamped.

        The window is symmetric and inclusive: ``2 * radius + 1`` genes when the
        contig is large enough. Near a contig edge it is silently truncated -- the
        boundary is real biology, not an error -- but the second return value flags
        it so the caller can warn.

        The Perl had two windows that disagreed by one gene. ``ContextArray`` drew
        ``[peg-r, peg+r-1]`` (``2r`` genes: r upstream, r-1 downstream, so never
        centered on the query), while ``getGenesContigReference`` assigned gene
        families over ``[peg-r, peg+r]`` (``2r+1`` genes). The reference gene at
        ``peg+r`` therefore defined a color family that was never drawn in the
        reference row -- while homologs of it in the other clusters were drawn and
        colored. One window, used by both.
        """
        lo = max(0, index - radius)
        hi = min(len(self.genes), index + radius + 1)
        truncated = (index - radius < 0) or (index + radius + 1 > len(self.genes))
        return self.genes[lo:hi], truncated


@dataclass(slots=True)
class Genome:
    """One annotated genome: its contigs, and the names it answers to."""

    id: str
    """Filename stem. Used for output paths and as the fallback display name."""

    name: str
    """Organism name, from GenBank SOURCE or the RAST ids table."""

    contigs: dict[str, Contig] = field(default_factory=dict)
    accessions: list[str] = field(default_factory=list)
    source_path: Path | None = None

    def genes(self) -> Iterator[Gene]:
        """Iterate every CDS in every contig."""
        for contig in self.contigs.values():
            yield from contig.genes

    @property
    def n_genes(self) -> int:
        return sum(len(c.genes) for c in self.contigs.values())

    def find_gene(self, gene_id: str) -> Gene | None:
        for gene in self.genes():
            if gene.id == gene_id:
                return gene
        return None

    def neighborhood_of(self, gene: Gene, radius: int) -> tuple[list[Gene], bool]:
        """CDS surrounding ``gene`` on its own contig. See :meth:`Contig.neighborhood`."""
        return self.contigs[gene.contig].neighborhood(gene.index, radius)

    def matches(self, token: str) -> bool:
        """Whether ``token`` names this genome.

        Accepts the filename stem, any accession, or the organism name --
        case-insensitively. This is what lets ``--reference`` take
        ``501926``, ``LGDR01``, or ``'Streptomyces sp. H021'`` interchangeably,
        rather than the Perl's bare RAST job id.
        """
        token = token.strip().casefold()
        if token == self.id.casefold() or token == self.name.casefold():
            return True
        return any(token == acc.casefold() for acc in self.accessions)


# ---------------------------------------------------------------------------
# Clusters: what stage 1 produces
# ---------------------------------------------------------------------------


@dataclass(frozen=True, slots=True)
class GeneFamily:
    """A group of homologous genes, defined by one gene of the reference cluster.

    The identifier is the reference gene's 1-based position along the reference
    cluster, so it is deterministic and adjacent genes receive adjacent ids. The
    Perl numbered families from ``$count=2`` while iterating ``keys %clusterGenes``
    -- a Perl hash, whose order is randomized per process. Families were therefore
    relabelled on every run, and the palette, keyed on the label, recolored with them.
    """

    id: int
    reference_gene_id: str
    product: str

    def __post_init__(self) -> None:
        if self.id < 1:
            raise ValueError(f"family ids are 1-based, got {self.id}")


@dataclass(slots=True)
class ClusterGene:
    """One gene of one cluster, with its homology to the reference cluster."""

    gene: Gene

    family: int | None = None
    """The :class:`GeneFamily` this gene belongs to, or ``None`` for no homolog.

    The Perl used ``0`` as the "no homolog" sentinel in the same integer column as
    real family ids, and then counted the sentinel as a family (see :meth:`Cluster.
    shared_families`). ``None`` cannot be counted by accident.
    """

    identity: float = 0.0
    """Percent identity to the family's reference gene. Drives arrow opacity."""

    is_anchor: bool = False
    """Whether this is the query's homolog, the gene the cluster is centered on."""


@dataclass(slots=True)
class Cluster:
    """A genomic neighborhood around one homolog of the query."""

    id: str
    """Unique across the run: ``{genome_id}__{anchor_gene_id}``."""

    label: str
    """Display and Newick-leaf name. Unique across the run; see ``context.py``."""

    genome_id: str
    organism: str
    contig: str
    genes: list[ClusterGene] = field(default_factory=list)

    anchor_id: str = ""
    query_identity: float = 0.0
    """Percent identity of the query to this cluster's anchor gene."""

    query_evalue: float = 0.0
    query_bitscore: float = 0.0

    truncated: bool = False
    """The window hit a contig edge. Common: the example genomes have 188 contigs."""

    is_reference: bool = False

    def __len__(self) -> int:
        return len(self.genes)

    @property
    def anchor(self) -> ClusterGene:
        for cg in self.genes:
            if cg.is_anchor:
                return cg
        raise ValueError(f"cluster {self.id} has no anchor gene")

    @property
    def start(self) -> int:
        return min(cg.gene.start for cg in self.genes)

    @property
    def end(self) -> int:
        return max(cg.gene.end for cg in self.genes)

    def families(self) -> set[int]:
        """Every family represented in this cluster. Genes with no homolog contribute
        nothing, because ``None`` is not a family."""
        return {cg.family for cg in self.genes if cg.family is not None}

    def shared_families(self) -> set[int]:
        """Families shared with the reference cluster, excluding the query's own.

        This is what ``ReadingInputs.pl`` meant to count. What it actually counted was
        the number of distinct values in an integer column that also held the ``0``
        no-homolog sentinel and a hardcoded ``1`` for the anchor -- so a cluster
        containing a gene with no homolog got a free point toward the threshold, and
        two clusters with identical shared content could be judged differently.
        """
        anchor_family = self.anchor.family
        return {f for f in self.families() if f != anchor_family}


# ---------------------------------------------------------------------------
# Orthogroups: what stage 3 produces
# ---------------------------------------------------------------------------


@dataclass(frozen=True, slots=True)
class OrthoMember:
    """One gene's membership in an orthogroup.

    A gene is identified by the cluster it was reached through, not by its genome. Two
    paralogous anchors in one genome yield two clusters whose neighborhoods may overlap,
    so the *same* gene can be a member of two orthogroups. The Perl had this too: it
    wrote one ``MINI/<cluster>.faa`` per cluster and tagged each header with the cluster
    id, so an overlapping gene appeared twice under different names.
    """

    cluster_id: str
    gene: Gene


@dataclass(slots=True)
class OrthoGroup:
    """A connected component of the reciprocal-best-hit graph.

    ``id`` is 1-based and assigned in a deterministic order: groups containing a gene of
    the reference cluster come first, ordered by that gene's position along the contig,
    so the core genes of the report read left to right as they sit in the genome.
    """

    id: int
    members: list[OrthoMember] = field(default_factory=list)
    """Sorted by cluster id. See :meth:`is_single_copy` before assuming one per cluster."""

    def __len__(self) -> int:
        return len(self.members)

    @property
    def clusters(self) -> set[str]:
        return {m.cluster_id for m in self.members}

    @property
    def n_clusters(self) -> int:
        return len(self.clusters)

    def is_single_copy(self) -> bool:
        """Whether no cluster contributes more than one gene.

        Reciprocal best hits connect genes in *different* clusters, but components
        chain: ``a1--b1``, ``a2--b2``, ``b2--c1``, ``c1--a1`` puts both ``a1`` and
        ``a2`` in one component. Such a group cannot become one row of a supermatrix,
        because the cluster it duplicates has two candidate sequences and no rule to
        choose between them.
        """
        return len(self.members) == self.n_clusters

    def gene_for(self, cluster_id: str) -> Gene | None:
        """This group's gene in ``cluster_id``, or ``None``. Requires single copy."""
        for member in self.members:
            if member.cluster_id == cluster_id:
                return member.gene
        return None
