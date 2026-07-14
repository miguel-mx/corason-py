"""Stage 3 -- reciprocal best hits across the surviving clusters, and their core.

Re-derived from ``2_OrthoGroups.pl`` and ``allvsall.pl``, which together:

1. Concatenate the proteins of every surviving cluster into one FASTA, tagging each
   header with the cluster it came from (``header2.pl``), and BLAST it against itself
   at ``--e_core``.
2. ``bestHit()`` -- for each gene, the best hit in each *other* cluster.
3. ``ListBidirectionalBestHits()`` -- keep the pairs that choose each other.
4. ``SelecGroup()`` -- emit, per gene, the row of its partners across all clusters.
5. ``Star()`` -- ``cut | sort | uniq -c | awk '$1 > $NUM-1'``: keep the rows that
   appear in every cluster. That set is the **core**.

The core is what stage 4 aligns, trims, concatenates into a supermatrix, and turns into
the tree whose leaf order becomes the row order of the figure.

Six departures from the Perl, each recorded in docs/perl-differences.md:

**Orthogroups are connected components, not cliques.** ``Star()`` counts *identical*
ortholog rows and demands ``>= NUM`` of them. A row repeats N times only when every
member's best-bidirectional-hit table agrees with every other's -- so the Perl's "star"
is really a **clique** in the reciprocal-best-hit graph. Components are more permissive:
they admit a group where one pairwise best hit disagrees. The single-copy requirement
below is what keeps that relaxation safe.

**Best hits are ranked by bit score.** ``bestHit()`` compares ``$sp[2]``, which is
column 3 of ``outfmt 6`` -- percent identity, not the score its variable name implies.
A short, near-identical local alignment therefore outranked a full-length homolog. The
same confusion appears in ``BestHits()`` and ``specialCluster()``.

**Ties are resolved, not lost.** ``allvsall.pl:135`` reads
``if ($sp[2] > $best) {...} elsif ($sp[2] > $best) {...}``. The two conditions are
identical, so the ``elsif`` -- whose body was written to retain equal-scoring paralogs --
can never execute. Its own comment concedes the arbitrary choice. Here an exact tie
resolves to the lexicographically smaller member key, which is stable across runs.

**Presence in every cluster is a parameter.** ``awk '$1 > $NUM-1'`` hardcodes "all of
them", so a single cluster truncated at a contig edge collapses the core to nothing and
silently downgrades the run to the single-gene fallback tree. ``--core-fraction``
defaults to 1.0, reproducing that, and relaxes.

**Clusters, not organisms, are the unit.** ``bestHit()`` recovers a sequence's group
with ``m/\\|(\\d+_\\d+)$/`` against a header ending ``|<rast_job>_<peg>``. That is a
cluster id, despite the variable being named ``$org``, and it only parses for RAST. Here
membership is carried in a dict rather than reconstructed from a name.

**A gene's own cluster is skipped.** ``bestHit()`` has ``if($o1 eq $o2) { next; }``
commented out, so every gene is its own best hit in its own cluster and bidirectionally
so. Harmless, but it means the graph the Perl built contains self-loops it then ignores.
"""

from __future__ import annotations

import logging
import math
from dataclasses import dataclass
from pathlib import Path
from typing import Callable, Iterable, Mapping, Sequence as Seq

import networkx as nx

from ..backends import Hit, SearchBackend, Sequence
from ..config import RunParams
from ..models import Cluster, ClusterGene, OrthoGroup, OrthoMember

logger = logging.getLogger(__name__)

WarnFn = Callable[..., None]
"""``(scope, message, remedy="") -> None``. :meth:`corason.console.Console.warn` fits."""

MIN_CORE_CLUSTERS = 2
"""An orthogroup spanning one cluster is a gene, not a group."""

_KEY_SEP = "::"


class OrthoGroupError(RuntimeError):
    """Stage 3 cannot build a graph worth traversing."""


@dataclass(frozen=True, slots=True)
class OrthoGroupResult:
    """Everything stage 3 hands to stage 4."""

    groups: list[OrthoGroup]
    """Every component with at least two members, in deterministic id order."""

    core: list[OrthoGroup]
    """Single-copy groups spanning at least ``required_clusters``. Possibly empty."""

    paralogous: list[OrthoGroup]
    """Groups excluded from the core for holding two genes of one cluster."""

    graph: nx.Graph
    """Nodes are member keys, edges reciprocal best hits. Retained for the report."""

    required_clusters: int
    n_clusters: int

    @property
    def n_core(self) -> int:
        return len(self.core)

    @property
    def singletons(self) -> int:
        """Genes with no reciprocal best hit anywhere. Cluster-specific accessories."""
        return sum(1 for _, degree in self.graph.degree() if degree == 0)

    def has_core(self) -> bool:
        """Whether stage 4 can build a supermatrix rather than fall back.

        ``CoreCluster.pl`` tests ``if ($boolCore > 1)`` -- one core gene is not enough
        to be worth concatenating, and it drops to the single-gene tree.
        """
        return len(self.core) > 1


def build_orthogroups(
    *,
    clusters: Seq[Cluster],
    params: RunParams,
    search: SearchBackend,
    workdir: Path,
    warn: WarnFn | None = None,
) -> OrthoGroupResult:
    """Run stage 3. See the module docstring for how it differs from the Perl."""
    if len(clusters) < MIN_CORE_CLUSTERS:
        raise OrthoGroupError(
            f"stage 3 needs at least {MIN_CORE_CLUSTERS} clusters, got {len(clusters)}"
        )

    members = _member_index(clusters)
    logger.debug("all-vs-all over %d cluster genes", len(members))

    database = search.make_db(
        [Sequence(key, cg.gene.translation) for key, (_, cg) in members.items()],
        workdir / "core",
    )
    hits = search.search(
        [Sequence(key, cg.gene.translation) for key, (_, cg) in members.items()],
        database,
        evalue=params.e_core,
        threads=params.threads,
        max_targets=database.size,
    )

    best = _best_hit_per_cluster(hits, members)
    graph = _rbh_graph(best, members)

    groups = _components_to_groups(graph, members, clusters)
    required = required_clusters(len(clusters), params.core_fraction)

    core: list[OrthoGroup] = []
    paralogous: list[OrthoGroup] = []
    for group in groups:
        if group.n_clusters < required:
            continue
        if group.is_single_copy():
            core.append(group)
        else:
            paralogous.append(group)

    if warn is not None:
        _warn_about(core, paralogous, clusters, required, params, warn)

    logger.debug(
        "%d components, %d core, %d paralogous, %d singletons",
        len(groups),
        len(core),
        len(paralogous),
        sum(1 for _, d in graph.degree() if d == 0),
    )
    return OrthoGroupResult(
        groups=groups,
        core=core,
        paralogous=paralogous,
        graph=graph,
        required_clusters=required,
        n_clusters=len(clusters),
    )


def required_clusters(n_clusters: int, core_fraction: float) -> int:
    """How many clusters an orthogroup must span to count as core.

    ``core_fraction=1.0`` reproduces the Perl's ``awk '$1 > $NUM-1'``. The epsilon
    absorbs the float error in products like ``0.8 * 5``, which is ``4.000000000000001``
    and would otherwise demand a fifth cluster.
    """
    if not 0 < core_fraction <= 1:
        raise OrthoGroupError(f"core_fraction must lie in (0, 1], got {core_fraction}")
    needed = math.ceil(core_fraction * n_clusters - 1e-9)
    return max(MIN_CORE_CLUSTERS, min(needed, n_clusters))


# ---------------------------------------------------------------------------
# 1. every gene of every surviving cluster
# ---------------------------------------------------------------------------


def member_key(cluster_id: str, gene_id: str) -> str:
    """A run-unique handle for one gene *as reached through one cluster*.

    Not :func:`corason.steps.context.gene_key`: that is genome-scoped. Two paralogous
    anchors in one genome give two clusters whose windows can overlap, so a single gene
    may be a member twice, and the two memberships must not collide.
    """
    return f"{cluster_id}{_KEY_SEP}{gene_id}"


def _member_index(clusters: Iterable[Cluster]) -> dict[str, tuple[Cluster, ClusterGene]]:
    members: dict[str, tuple[Cluster, ClusterGene]] = {}
    for cluster in clusters:
        for cluster_gene in cluster.genes:
            members[member_key(cluster.id, cluster_gene.gene.id)] = (cluster, cluster_gene)
    if not members:
        raise OrthoGroupError("the surviving clusters hold no genes")
    return members


# ---------------------------------------------------------------------------
# 2. best hit per cluster, 3. reciprocity
# ---------------------------------------------------------------------------


def _best_hit_per_cluster(
    hits: Iterable[Hit], members: Mapping[str, tuple[Cluster, ClusterGene]]
) -> dict[str, dict[str, str]]:
    """``member -> other cluster -> that cluster's best-scoring member``.

    Ranked by bit score, not the percent identity ``bestHit()`` compared. An exact tie
    resolves to the smaller member key: the Perl's strict ``>`` kept whichever line
    BLAST happened to print first, and the ``elsif`` meant to keep both is unreachable.
    """
    best: dict[str, dict[str, tuple[float, str]]] = {}

    for hit in hits:
        query, subject = hit.query, hit.subject
        if query not in members or subject not in members:
            continue  # defensive: a surrogate the database has but we do not
        query_cluster = members[query][0].id
        subject_cluster = members[subject][0].id
        if query_cluster == subject_cluster:
            continue  # a gene is trivially its own best hit at home

        held = best.setdefault(query, {}).get(subject_cluster)
        if held is None:
            best[query][subject_cluster] = (hit.bitscore, subject)
            continue
        score, incumbent = held
        if hit.bitscore > score or (hit.bitscore == score and subject < incumbent):
            best[query][subject_cluster] = (hit.bitscore, subject)

    return {q: {c: s for c, (_, s) in per.items()} for q, per in best.items()}


def _rbh_graph(
    best: Mapping[str, Mapping[str, str]],
    members: Mapping[str, tuple[Cluster, ClusterGene]],
) -> nx.Graph:
    """An undirected edge wherever two genes are each other's best hit."""
    graph = nx.Graph()
    graph.add_nodes_from(members)  # singletons must survive to be counted

    for query, per_cluster in best.items():
        query_cluster = members[query][0].id
        for subject in per_cluster.values():
            partner = best.get(subject, {}).get(query_cluster)
            if partner == query:
                graph.add_edge(query, subject)
    return graph


# ---------------------------------------------------------------------------
# 4. components, deterministically ordered
# ---------------------------------------------------------------------------


def _components_to_groups(
    graph: nx.Graph,
    members: Mapping[str, tuple[Cluster, ClusterGene]],
    clusters: Seq[Cluster],
) -> list[OrthoGroup]:
    reference_id = next((c.id for c in clusters if c.is_reference), None)

    components = [c for c in nx.connected_components(graph) if len(c) >= 2]
    ordered = sorted(components, key=lambda keys: _order_key(keys, members, reference_id))

    groups: list[OrthoGroup] = []
    for group_id, keys in enumerate(ordered, start=1):
        member_list = [
            OrthoMember(cluster_id=members[key][0].id, gene=members[key][1].gene)
            for key in sorted(keys)
        ]
        member_list.sort(key=lambda m: m.cluster_id)
        groups.append(OrthoGroup(id=group_id, members=member_list))
    return groups


def _order_key(
    keys: Iterable[str],
    members: Mapping[str, tuple[Cluster, ClusterGene]],
    reference_id: str | None,
) -> tuple[int, int, str]:
    """Groups holding a reference gene first, in genomic order; then the rest, by key.

    So the core reads left to right along the reference cluster, which is the order a
    reader of the figure expects. Groups without a reference member -- possible only
    when ``--core-fraction`` is below 1 -- follow, ordered by their smallest key so the
    result never depends on set iteration order.
    """
    keys = sorted(keys)
    for key in keys:
        cluster, cluster_gene = members[key]
        if cluster.id == reference_id:
            return (0, cluster_gene.gene.index, key)
    return (1, 0, keys[0])


# ---------------------------------------------------------------------------
# telling the user what happened
# ---------------------------------------------------------------------------


def _warn_about(
    core: Seq[OrthoGroup],
    paralogous: Seq[OrthoGroup],
    clusters: Seq[Cluster],
    required: int,
    params: RunParams,
    warn: WarnFn,
) -> None:
    labels = {c.id: c.label for c in clusters}

    for group in paralogous:
        duplicated = sorted(
            {
                labels[m.cluster_id]
                for m in group.members
                if sum(1 for x in group.members if x.cluster_id == m.cluster_id) > 1
            }
        )
        warn(
            f"orthogroup {group.id}",
            f"spans {group.n_clusters} clusters but holds two genes of "
            f"{', '.join(duplicated)}; excluded from the core, because a supermatrix "
            "row admits one sequence per cluster",
            "lower --e_core so that reciprocal best hits chain less freely",
        )

    if len(core) > 1:
        return

    detail = (
        "no orthogroup is present in every cluster"
        if required == len(clusters)
        else f"no orthogroup spans the {required} clusters --core-fraction requires"
    )
    warn(
        "core",
        f"{detail} (found {len(core)}); the tree will be built from the query's "
        "homologs alone, not from a concatenated core",
        "lower --core-fraction, or raise --e_core to admit weaker reciprocal hits",
    )
