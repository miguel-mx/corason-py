"""``CorasonResult`` -- the canonical result, and the one serialization point.

``report.html``, ``clusters.tsv`` and the ``gbk/`` exports are all generated *from* this
object, never from the pipeline's internals. A future FastAPI worker returns it directly,
so the web frontend and the CLI render the same structure and neither is privileged.

The Perl had no such object. Each stage communicated with the next through files in the
output directory -- ``.input``, ``PrincipalHits``, ``Core``, ``Frequency`` -- parsed with
``cut``, ``grep`` and ``split(/\\t/)``, and ``3_Draw.pl`` reconstructed the whole run by
re-reading them. Nothing could be inspected without running the pipeline to completion.

**Coordinates.** Internally CORASON-py uses 0-based half-open intervals (see
``models.py``). Everything *emitted* -- this JSON, ``clusters.tsv``, the ``gbk/`` files --
uses the 1-based inclusive convention of GenBank, because that is what a reader comparing
against NCBI expects. The conversion happens here and nowhere else.
"""

from __future__ import annotations

from typing import Mapping, Sequence as Seq

from pydantic import BaseModel, ConfigDict, Field

from .. import __version__
from ..config import RunParams
from ..console import RunWarning
from ..external import ToolInfo
from ..models import Cluster, ClusterGene
from ..steps.context import ContextResult
from ..steps.filter import FilterResult
from ..steps.orthogroups import OrthoGroupResult
from ..steps.tree_order import TreeResult
from .colors import fill_for, opacity_for, stroke_for


class _Model(BaseModel):
    model_config = ConfigDict(frozen=True, extra="forbid")


class GeneOut(_Model):
    """One gene of one cluster."""

    id: str
    product: str
    start: int
    """1-based inclusive, as in GenBank."""

    end: int
    """Inclusive."""

    strand: int
    index: int
    """0-based ordinal among the CDS of its contig."""

    family: int | None = None
    """``None`` where the gene has no homolog in the reference cluster."""

    identity: float = 0.0
    is_anchor: bool = False
    is_compound: bool = False

    parts: list[tuple[int, int]] = Field(default_factory=list)
    """Exon extents, 1-based inclusive, in transcription order. Empty unless
    ``is_compound``.

    Carried so the ``gbk/`` export can write ``join(...)`` rather than one interval
    spanning the introns -- a spliced CDS emitted as a single feature has a span that
    disagrees with its own ``/translation``, and anything that re-translates it gets
    nonsense. For a minus-strand gene the parts descend, as Biopython and GenBank
    both expect.
    """

    translation: str
    """The protein. Carried so that ``gbk/`` and any future web client are generated
    from this document alone, rather than from pipeline internals they cannot see. It
    dominates the file size: roughly 350 bytes per gene, so ~70 KB for a nine-cluster
    run at the default radius."""

    fill: str
    stroke: str
    opacity: float


class ClusterOut(_Model):
    """A genomic neighborhood, as one row of the figure."""

    id: str
    label: str
    genome_id: str
    organism: str
    contig: str
    anchor_id: str

    query_identity: float
    query_evalue: float
    query_bitscore: float

    truncated: bool
    is_reference: bool
    shared_families: int
    """Families shared with the reference cluster, excluding the query's own."""

    start: int
    end: int
    genes: list[GeneOut]


class FamilyOut(_Model):
    """A gene family, defined by one gene of the reference cluster."""

    id: int
    reference_gene_id: str
    product: str
    frequency: int
    """Surviving clusters containing this family. One vote per cluster, not per gene."""

    fill: str
    stroke: str


class OrthoGroupOut(_Model):
    id: int
    members: dict[str, str]
    """cluster id -> gene id."""


class DroppedOut(_Model):
    cluster_id: str
    """``{genome_id}__{anchor_id}``. Machine-readable; the report shows ``anchor_id``."""

    anchor_id: str
    """The query's homolog -- the gene this neighbourhood was centred on, and the only
    part of ``cluster_id`` a reader can look up in their own annotation."""

    label: str
    organism: str
    shared_families: int


class BlockOut(_Model):
    """One core orthogroup's span in the supermatrix."""

    group_id: int
    columns: int
    columns_before_trim: int
    clusters_present: int


class BackendOut(_Model):
    name: str
    version: str
    location: str


class WarningOut(_Model):
    scope: str
    message: str
    remedy: str = ""


class StatsOut(_Model):
    genomes: int
    clusters_found: int
    clusters_kept: int
    clusters_dropped: int
    genomes_kept: int
    gene_families: int
    orthogroups: int
    core_orthogroups: int
    paralogous_orthogroups: int
    singletons: int
    supermatrix_columns: int


class CorasonResult(_Model):
    """Everything a run produced. ``model_dump_json()`` *is* ``corason.json``."""

    version: str = __version__
    query_id: str
    query_length: int

    reference_cluster_id: str
    order: list[str]
    """Cluster ids, top to bottom. The row order of the figure."""

    order_method: str
    """``core``, ``anchor`` or ``bitscore``. Which rung of stage 4's ladder ran."""

    newick: str | None = None
    tip_labels: dict[str, str] = Field(default_factory=dict)
    """Newick tip token -> cluster id. Empty when no tree was inferred.

    Newick tips carry sanitized labels, so a consumer cannot align the tree to the rows
    without this. The HTML report needs it and cannot reparse Newick in the browser.
    """

    min_shared_families: int
    required_clusters: int

    clusters: list[ClusterOut]
    families: list[FamilyOut]
    core: list[OrthoGroupOut]
    dropped: list[DroppedOut]
    blocks: list[BlockOut]

    stats: StatsOut
    backends: dict[str, BackendOut]
    params: dict[str, object]
    warnings: list[WarningOut] = Field(default_factory=list)

    def cluster(self, cluster_id: str) -> ClusterOut:
        for cluster in self.clusters:
            if cluster.id == cluster_id:
                return cluster
        raise KeyError(cluster_id)

    def ordered_clusters(self) -> list[ClusterOut]:
        """The rows, top to bottom. What the report iterates."""
        by_id = {c.id: c for c in self.clusters}
        return [by_id[cluster_id] for cluster_id in self.order]


def build_result(
    *,
    params: RunParams,
    context: ContextResult,
    filtered: FilterResult,
    ortho: OrthoGroupResult,
    ordering: TreeResult,
    backends: Mapping[str, ToolInfo],
    warnings: Seq[RunWarning] = (),
    n_genomes: int,
) -> CorasonResult:
    """Assemble the result from the four stages. The only place they meet."""
    kept = filtered.kept
    return CorasonResult(
        query_id=context.query.id,
        query_length=len(context.query.seq),
        reference_cluster_id=filtered.reference_cluster.id,
        order=list(ordering.order),
        order_method=ordering.method,
        newick=ordering.newick,
        tip_labels=dict(ordering.tip_labels),
        min_shared_families=filtered.threshold,
        required_clusters=ortho.required_clusters,
        clusters=[_cluster_out(c, filtered.shared_counts[c.id]) for c in kept],
        families=[
            FamilyOut(
                id=family.id,
                reference_gene_id=family.reference_gene_id,
                product=family.product,
                frequency=filtered.frequency.get(family.id, 0),
                fill=fill_for(family.id),
                stroke=stroke_for(family.id),
            )
            for family in sorted(context.families.values(), key=lambda f: f.id)
        ],
        core=[
            OrthoGroupOut(
                id=group.id,
                members={m.cluster_id: m.gene.id for m in group.members},
            )
            for group in ortho.core
        ],
        dropped=[
            DroppedOut(
                cluster_id=c.id,
                anchor_id=c.anchor_id,
                label=c.label,
                organism=c.organism,
                shared_families=filtered.shared_counts[c.id],
            )
            for c in filtered.dropped
        ],
        blocks=[
            BlockOut(
                group_id=b.group_id,
                columns=b.columns,
                columns_before_trim=b.columns_before_trim,
                clusters_present=b.clusters_present,
            )
            for b in ordering.blocks
        ],
        stats=StatsOut(
            genomes=n_genomes,
            clusters_found=context.n_hits,
            clusters_kept=filtered.n_kept,
            clusters_dropped=filtered.n_dropped,
            genomes_kept=filtered.genomes_kept,
            gene_families=len(context.families),
            orthogroups=len(ortho.groups),
            core_orthogroups=ortho.n_core,
            paralogous_orthogroups=len(ortho.paralogous),
            singletons=ortho.singletons,
            supermatrix_columns=ordering.columns,
        ),
        backends={
            capability: BackendOut(
                name=tool.name, version=tool.version, location=tool.location
            )
            for capability, tool in backends.items()
        },
        params=_params_out(params),
        warnings=[
            WarningOut(scope=w.scope, message=w.message, remedy=w.remedy)
            for w in warnings
        ],
    )


def _cluster_out(cluster: Cluster, shared: int) -> ClusterOut:
    return ClusterOut(
        id=cluster.id,
        label=cluster.label,
        genome_id=cluster.genome_id,
        organism=cluster.organism,
        contig=cluster.contig,
        anchor_id=cluster.anchor_id,
        query_identity=cluster.query_identity,
        query_evalue=cluster.query_evalue,
        query_bitscore=cluster.query_bitscore,
        truncated=cluster.truncated,
        is_reference=cluster.is_reference,
        shared_families=shared,
        start=cluster.start + 1,
        end=cluster.end,
        genes=[_gene_out(cg) for cg in cluster.genes],
    )


def _gene_out(cluster_gene: ClusterGene) -> GeneOut:
    gene = cluster_gene.gene
    return GeneOut(
        id=gene.id,
        product=gene.product,
        start=gene.start + 1,  # 0-based half-open -> 1-based inclusive
        end=gene.end,
        strand=gene.strand,
        index=gene.index,
        family=cluster_gene.family,
        identity=cluster_gene.identity,
        is_anchor=cluster_gene.is_anchor,
        is_compound=gene.is_compound,
        parts=[(start + 1, end) for start, end in gene.parts],
        translation=gene.translation,
        fill=fill_for(cluster_gene.family),
        stroke=stroke_for(cluster_gene.family),
        # A gene with no family carries no identity to encode, and a translucent grey
        # arrow reads as "barely there" rather than "unrelated". Draw it solid.
        opacity=1.0 if cluster_gene.family is None else opacity_for(cluster_gene.identity),
    )


def _params_out(params: RunParams) -> dict[str, object]:
    """``params.json``: the exact invocation. ``mode="json"`` renders ``Path`` as ``str``."""
    return params.model_dump(mode="json")
