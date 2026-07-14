"""Stage 2 -- drop the clusters that share too little with the reference cluster.

Re-derived from ``ReadingInputs.pl``, which walks the ``.input`` files stage 1 wrote,
counts the distinct values in column 4 (the gene-family column), keeps a cluster when
that count reaches a threshold, and tallies a frequency table over the survivors.

A homolog of the query is not, on its own, evidence of a conserved cluster: the query's
gene family may sit in an entirely different genomic context. Requiring a second shared
family is what turns "this genome has the enzyme" into "this genome has the cluster".

Four departures from the Perl, each recorded in docs/perl-differences.md:

**The threshold counts families, not sentinels.** Column 4 held ``0`` where a gene had
no homolog in the reference cluster and a hardcoded ``1`` for the query's own hit, in
the same integer column as real family ids. ``@unique >= 3`` therefore counted both.
Since ``0`` appears only when a cluster *happens* to contain a gene with no homolog, a
cluster with one shared family plus a no-hit gene scored ``{0,1,5}`` = 3 and survived,
while the same cluster with every gene homologous scored ``{1,5}`` = 2 and was dropped
-- the better-conserved of the two being the one discarded. Here
:meth:`Cluster.shared_families` counts real families, excluding the query's own, and
the threshold is ``--min-shared-families`` (default 2, the number the Perl's comment
claimed).

**The reference cluster is never dropped.** It defines the families, so it shares all
but one with itself and passes any sane threshold -- but a reference truncated against
a short contig can fall below one, and a run whose reference row has been deleted is
incoherent. Kept unconditionally, with a warning if it would not have qualified.

**No side effects.** The Perl deleted the rejected ``.input``, ``.input2`` and
``MINI/*.faa`` files with backtick ``rm``, shelled out to ``GbkCreator.pl`` per
survivor, and returned its verdict by printing ``"$relevant\\t$list"`` to stdout for
the caller to parse. This is a pure function over the clusters in memory; writing
GenBank files is the report layer's job.

**The frequency table is returned, not written.** ``$outname/Frequency`` was never read
by any other script in the pipeline.
"""

from __future__ import annotations

import logging
from collections import Counter
from dataclasses import dataclass, replace
from typing import Callable, Mapping, Sequence

from ..models import Cluster, GeneFamily

logger = logging.getLogger(__name__)

WarnFn = Callable[..., None]
"""``(scope, message, remedy="") -> None``. :meth:`corason.console.Console.warn` fits."""

MIN_CLUSTERS_FOR_TREE = 2
"""Below this, stage 4 has no phylogeny to infer and stage 3 no orthogroups to intersect."""


class FilterError(RuntimeError):
    """Too little survived the filter for the rest of the pipeline to mean anything."""


@dataclass(frozen=True, slots=True)
class FilterResult:
    """Everything stage 2 hands to stage 3."""

    kept: list[Cluster]
    """Survivors, in the order stage 1 produced them. Always includes the reference.

    Relabelled: a genome whose paralogs were all dropped loses its ``[anchor]`` suffix,
    which now disambiguates against nothing. See :func:`_relabel`.
    """

    dropped: list[Cluster]
    """Rejected, in the same order. Retained so the report can say what was excluded
    and why, rather than leaving a genome silently absent from the figure."""

    shared_counts: dict[str, int]
    """Cluster id -> families shared with the reference. Covers dropped clusters too."""

    frequency: dict[int, int]
    """Family id -> how many *surviving* clusters contain it, ascending by id.

    One count per cluster, not per gene: a cluster holding three members of a family
    contributes 1. This is the Perl's ``%FREQ``, which tallied over ``@unique``.
    """

    threshold: int

    @property
    def n_kept(self) -> int:
        return len(self.kept)

    @property
    def n_dropped(self) -> int:
        return len(self.dropped)

    @property
    def reference_cluster(self) -> Cluster:
        for cluster in self.kept:
            if cluster.is_reference:
                return cluster
        raise ValueError("no reference cluster survived the filter")

    @property
    def genomes_kept(self) -> int:
        return len({c.genome_id for c in self.kept})

    def core_families(self) -> list[int]:
        """Families present in every surviving cluster, ascending.

        Not the orthogroup core of stage 3 -- these are families defined by the
        reference cluster, not reciprocal best hits across all of them. A useful
        summary line, and a cheap sanity check on the run.
        """
        return [f for f, n in self.frequency.items() if n == self.n_kept]


def filter_clusters(
    clusters: Sequence[Cluster],
    *,
    min_shared_families: int,
    families: Mapping[int, GeneFamily] | None = None,
    warn: WarnFn | None = None,
) -> FilterResult:
    """Keep the clusters sharing at least ``min_shared_families`` with the reference.

    ``families`` is optional and affects only the frequency table: when given, a family
    that survives in no cluster still appears, with a count of ``0``. Two identical
    genes in the reference cluster collapse onto the lower family id -- the higher one
    then has no members anywhere, and a table that omitted it would imply it was never
    defined.
    """
    if not clusters:
        raise FilterError("stage 2 received no clusters")
    if not any(c.is_reference for c in clusters):
        raise FilterError("stage 2 received no reference cluster")

    shared_counts = {c.id: len(c.shared_families()) for c in clusters}

    kept: list[Cluster] = []
    dropped: list[Cluster] = []
    for cluster in clusters:
        if cluster.is_reference or shared_counts[cluster.id] >= min_shared_families:
            kept.append(cluster)
        else:
            dropped.append(cluster)

    if warn is not None:
        # Before relabelling: the warnings name the dropped paralogs, which is exactly
        # where the anchor suffix still earns its place.
        _warn_about(kept, dropped, shared_counts, min_shared_families, warn)

    kept = _relabel(kept)

    logger.debug(
        "kept %d of %d clusters at --min-shared-families %d",
        len(kept),
        len(clusters),
        min_shared_families,
    )

    if len(kept) < MIN_CLUSTERS_FOR_TREE:
        raise FilterError(_nothing_survived(clusters, shared_counts, min_shared_families))

    return FilterResult(
        kept=kept,
        dropped=dropped,
        shared_counts=shared_counts,
        frequency=_frequency(kept, families),
        threshold=min_shared_families,
    )


def _relabel(kept: Sequence[Cluster]) -> list[Cluster]:
    """Drop the ``[anchor]`` suffix from a genome left with a single cluster.

    Stage 1 cannot know which clusters survive, so it suffixes a label as soon as its
    genome yields more than one *candidate*. When the filter then drops the paralogs,
    the survivor's suffix disambiguates it against rows that are not in the figure --
    and against nothing that is. Relabel here, where survival is known, so the tree's
    tips, the Newick file, and the figure's rows all carry the same name.

    New clusters rather than mutated ones: ``dropped`` must keep the labels its warnings
    were written with.
    """
    per_genome = Counter(c.genome_id for c in kept)
    return [
        replace(c, label=c.organism) if per_genome[c.genome_id] == 1 else c for c in kept
    ]


def _frequency(
    kept: Sequence[Cluster], families: Mapping[int, GeneFamily] | None
) -> dict[int, int]:
    counts: Counter[int] = Counter()
    for cluster in kept:
        counts.update(cluster.families())  # a set: one vote per cluster

    known = set(counts) | set(families or ())
    return {family_id: counts[family_id] for family_id in sorted(known)}


# ---------------------------------------------------------------------------
# telling the user what happened to their genomes
# ---------------------------------------------------------------------------


def _warn_about(
    kept: Sequence[Cluster],
    dropped: Sequence[Cluster],
    shared_counts: Mapping[str, int],
    threshold: int,
    warn: WarnFn,
) -> None:
    reference = next(c for c in kept if c.is_reference)
    if shared_counts[reference.id] < threshold:
        warn(
            reference.label,
            f"the reference cluster shares only {shared_counts[reference.id]} "
            f"families with itself, below --min-shared-families {threshold}; "
            "kept anyway, because it defines them",
            "its neighborhood is probably truncated against a short contig",
        )

    surviving_genomes = {c.genome_id for c in kept}
    for cluster in dropped:
        # A genome losing its last cluster disappears from the tree and the figure
        # entirely. That is the case a user comes back to ask about, so name it.
        vanished = cluster.genome_id not in surviving_genomes
        message = (
            f"dropped: shares {shared_counts[cluster.id]} gene "
            f"{_families(shared_counts[cluster.id])} with the reference cluster, "
            f"needs {threshold}"
        )
        if vanished:
            message += "; this genome now contributes nothing to the tree"
        warn(cluster.label, message, "lower --min-shared-families, or raise --e_cluster")


def _nothing_survived(
    clusters: Sequence[Cluster], shared_counts: Mapping[str, int], threshold: int
) -> str:
    """Why only the reference is left. Two very different causes, two messages."""
    others = [c for c in clusters if not c.is_reference]
    if not others:
        return (
            "the query has a homolog only in the reference genome itself, so there is "
            "nothing to compare it against. Raise --e_value to admit more distant "
            "homologs, or supply more genomes."
        )

    best = max(shared_counts[c.id] for c in others)
    return (
        f"every one of the {len(others)} clusters besides the reference was dropped: "
        f"none shares {threshold} gene {_families(threshold)} with the reference "
        f"cluster (the best manages {best}). The query's homologs sit in unrelated "
        "genomic contexts, so there is no conserved cluster to align. Lower "
        "--min-shared-families, raise --e_cluster to assign families more freely, or "
        "widen --cluster_radio."
    )


def _families(n: int) -> str:
    return "family" if n == 1 else "families"
