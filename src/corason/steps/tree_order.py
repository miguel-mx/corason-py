"""Stage 4 -- align the core, infer a tree, and read the row order of the figure.

Re-derived from ``CoreCluster.pl`` and its five helpers (``multiAlign_gb.pl``,
``ChangeName.pl``, ``EliminadorLineas.pl``, ``Concatenador.pl``,
``Rename_Ids_Star_Tree.pl``). The Perl offers three ways to order the rows, tried in
this order, and so do we:

1. **core** -- align each core orthogroup, trim it, concatenate the blocks into a
   supermatrix, infer a tree. This is the method the paper describes.
2. **anchor** -- the ``PrincipalHits`` tree: align only the query's homolog from each
   cluster. Used when the core is too small to concatenate.
3. **bitscore** -- no tree at all; order the clusters by how well the query matched.

Six departures from the Perl, each recorded in docs/perl-differences.md:

**The reference cluster is not re-derived here.** ``specialCluster()`` re-scanned the
reference genome's ``.input`` files to pick one, with ``my $score = 0`` that it tests
(``if ($score <= $sp[7])``) but never assigns -- so the test is always true and it keeps
the *last* file in ``ls`` order. Worse, ``$sp[7]`` is percent identity, not the bit score
the variable name claims. Stage 1 already chose the reference anchor by bit score;
``Cluster.is_reference`` carries it here.

**The fallback ladder is not run eagerly.** ``CoreCluster.pl:117-139`` builds the anchor
tree *unconditionally*, writing an SVG, before it even looks for a core -- then discards
it if a core exists. Here each rung is only climbed when the one above it fails.

**Gblocks' "unshaved" retry is subsumed.** Lines 131-139 rebuild the anchor tree from the
untrimmed alignment if trimming left nothing to infer from. :func:`reconcile_trim` already
returns the untrimmed alignment when a trimmer removes every column, so there is one path
rather than two.

**A missing cluster becomes gaps, not a shifted row.** ``multiAlign_gb.pl:85`` writes
``$hashFastaH{$sorted_clust[$i]}`` for each expected cluster. When a cluster is absent
from an orthogroup's alignment that interpolates the empty string, silently deleting the
row and shifting every row below it in the concatenation. Blocks are padded explicitly.

**Leaf labels are Newick-safe before the tree is built.** The Perl renamed tips *after*
inference (``Rename_Ids_Star_Tree.pl``), substituting organism names containing spaces,
dots and parentheses straight into the Newick string.

**The bit-score fallback does not shell out to grep.** ``blast_sort()`` recovers each
cluster's rank by ``grep -n -m1`` for a reconstructed ``peg.N|org`` string in the BLAST
output, taking the line number as the sort key. The bit score is already on the cluster.
"""

from __future__ import annotations

import logging
from dataclasses import dataclass, field
from typing import Callable, Literal, Sequence as Seq

from ..backends import (
    AlignBackend,
    Alignment,
    BackendError,
    Sequence,
    TreeBackend,
    TrimBackend,
    leaf_order,
    newick_safe,
)
from ..backends.base import reconcile_trim
from ..models import Cluster, OrthoGroup
from .orthogroups import OrthoGroupResult

logger = logging.getLogger(__name__)

WarnFn = Callable[..., None]
"""``(scope, message, remedy="") -> None``. :meth:`corason.console.Console.warn` fits."""

OrderMethod = Literal["core", "anchor", "bitscore"]

GAP = "-"


class TreeOrderError(RuntimeError):
    """Stage 4 cannot order the clusters at all. Only an empty run reaches this."""


@dataclass(frozen=True, slots=True)
class Block:
    """One core orthogroup's contribution to the supermatrix."""

    group_id: int
    columns: int
    """Width after trimming. The block's span in the supermatrix."""

    columns_before_trim: int
    clusters_present: int
    """Clusters contributing a real sequence. The rest are all-gap rows."""

    alignment: Alignment | None = None
    """The trimmed alignment this block was cut from. Written to ``core/``; deliberately
    absent from ``corason.json``, which is a description of the run, not its sequences."""


@dataclass(frozen=True, slots=True)
class TreeResult:
    """Everything stage 4 hands to the report layer."""

    order: list[str]
    """Cluster ids, top to bottom. The row order of the figure."""

    method: OrderMethod
    newick: str | None = None
    """``None`` only for the ``bitscore`` method, which infers no tree."""

    supermatrix: Alignment | None = None
    blocks: list[Block] = field(default_factory=list)

    tip_labels: dict[str, str] = field(default_factory=dict)
    """Newick tip token -> cluster id. Empty for the ``bitscore`` method, which has no tree.

    Tips carry sanitized tokens, not cluster ids, so nothing downstream can recover the
    mapping by inspecting the Newick alone. Zipping :attr:`order` against
    ``leaf_order(newick)`` would work most of the time and misalign every row after the
    first cluster that :func:`_order_from_newick` had to append -- exactly the case that
    already warns.
    """

    @property
    def columns(self) -> int:
        return self.supermatrix.width if self.supermatrix else 0

    @property
    def from_tree(self) -> bool:
        return self.method != "bitscore"


def order_clusters(
    *,
    clusters: Seq[Cluster],
    ortho: OrthoGroupResult,
    align: AlignBackend,
    trim: TrimBackend,
    tree: TreeBackend,
    warn: WarnFn | None = None,
) -> TreeResult:
    """Run stage 4. Falls back down the ladder in the module docstring."""
    if not clusters:
        raise TreeOrderError("stage 4 received no clusters")

    tokens = _leaf_tokens(clusters)

    if ortho.has_core():
        result = _try(
            lambda: _core_order(clusters, ortho, tokens, align, trim, tree, warn),
            scope="core tree",
            warn=warn,
        )
        if result is not None:
            return result
    elif warn is not None:
        warn(
            "core tree",
            f"the core holds {ortho.n_core} orthogroup(s), too few to concatenate; "
            "ordering rows by a tree of the query's homologs alone",
            "lower --core-fraction, or raise --e_core",
        )

    result = _try(
        lambda: _anchor_order(clusters, tokens, align, trim, tree, warn),
        scope="anchor tree",
        warn=warn,
    )
    if result is not None:
        return result

    if warn is not None:
        warn(
            "row order",
            "the query's homologs could not be aligned into a tree; ordering rows by "
            "the bit score of each cluster's hit to the query",
            "the homologs may be too divergent to align; the figure is still valid",
        )
    return _bitscore_order(clusters)


def _try(build, *, scope: str, warn: WarnFn | None) -> TreeResult | None:
    """Run one rung of the ladder. A backend failure is a fallback, not a crash."""
    try:
        return build()
    except BackendError as exc:
        logger.debug("%s failed: %s", scope, exc)
        if warn is not None:
            warn(scope, f"could not be built ({exc}); falling back", "")
        return None


# ---------------------------------------------------------------------------
# leaf labels
# ---------------------------------------------------------------------------


def _leaf_tokens(clusters: Seq[Cluster]) -> dict[str, str]:
    """``cluster id -> Newick-safe, unique tip label``.

    Cluster labels are already unique (``steps/context.py``), but sanitizing them can
    collide: ``Streptomyces sp. H021`` and ``Streptomyces sp; H021`` both become
    ``Streptomyces_sp_H021``. A collision would merge two rows of the figure, so the
    duplicate is suffixed rather than trusted.
    """
    tokens: dict[str, str] = {}
    used: set[str] = set()
    for cluster in clusters:
        base = newick_safe(cluster.label)
        token, n = base, 2
        while token in used:
            token, n = f"{base}_{n}", n + 1
        used.add(token)
        tokens[cluster.id] = token
    return tokens


def _tip_labels(tokens: dict[str, str]) -> dict[str, str]:
    """Invert :func:`_leaf_tokens`. Tokens are unique by construction, so this is safe."""
    return {token: cluster_id for cluster_id, token in tokens.items()}


def _order_from_newick(
    newick: str, tokens: dict[str, str], clusters: Seq[Cluster], warn: WarnFn | None
) -> list[str]:
    """Tip order, mapped back to cluster ids, with any absent cluster appended.

    A tip missing from the tree would silently drop a row from the figure. Biopython
    parses what the backend produced, so this is defensive rather than expected.
    """
    by_token = {token: cluster_id for cluster_id, token in tokens.items()}
    order = [by_token[tip] for tip in leaf_order(newick) if tip in by_token]

    seen = set(order)
    missing = [c.id for c in clusters if c.id not in seen]
    if missing:
        if warn is not None:
            warn(
                "row order",
                f"{len(missing)} cluster(s) absent from the inferred tree; "
                "appended in stage-1 order",
            )
        order.extend(missing)
    return order


# ---------------------------------------------------------------------------
# 1. the core supermatrix
# ---------------------------------------------------------------------------


def _core_order(
    clusters: Seq[Cluster],
    ortho: OrthoGroupResult,
    tokens: dict[str, str],
    align: AlignBackend,
    trim: TrimBackend,
    tree: TreeBackend,
    warn: WarnFn | None,
) -> TreeResult:
    rows: dict[str, list[str]] = {c.id: [] for c in clusters}
    blocks: list[Block] = []
    gapped = 0

    for group in ortho.core:
        block, trimmed, before = _align_group(group, tokens, align, trim)
        for cluster in clusters:
            sequence = block.get(cluster.id)
            if sequence is None:
                gapped += 1
                sequence = GAP * trimmed.width
            rows[cluster.id].append(sequence)
        blocks.append(
            Block(
                group_id=group.id,
                columns=trimmed.width,
                columns_before_trim=before,
                clusters_present=len(block),
                alignment=trimmed,
            )
        )

    supermatrix = Alignment(
        [Sequence(tokens[c.id], "".join(rows[c.id])) for c in clusters]
    )
    supermatrix.validate()
    if supermatrix.width == 0:
        raise BackendError("every core alignment trimmed away to zero columns")

    if gapped and warn is not None:
        warn(
            "supermatrix",
            f"{gapped} of {len(blocks) * len(clusters)} block-rows are all gaps, "
            "because --core-fraction admits orthogroups absent from some clusters",
            "raise --core-fraction to 1.0 to require every orthogroup everywhere",
        )

    newick = tree.build(supermatrix)
    return TreeResult(
        order=_order_from_newick(newick, tokens, clusters, warn),
        method="core",
        tip_labels=_tip_labels(tokens),
        newick=newick,
        supermatrix=supermatrix,
        blocks=blocks,
    )


def _align_group(
    group: OrthoGroup,
    tokens: dict[str, str],
    align: AlignBackend,
    trim: TrimBackend,
) -> tuple[dict[str, str], Alignment, int]:
    """Align and trim one orthogroup. Returns the block, the alignment, and its width
    before trimming.

    ``reconcile_trim`` guarantees the trimmed alignment holds exactly the sequences the
    untrimmed one did, in the same order -- so a block cannot lose a row and shift the
    concatenation. See ``backends/base.py``.
    """
    by_token = {tokens[m.cluster_id]: m.cluster_id for m in group.members}
    aligned = align.align(
        [Sequence(tokens[m.cluster_id], m.gene.translation) for m in group.members]
    )
    aligned.validate()

    trimmed = reconcile_trim(aligned, trim.trim(aligned), trim.name)
    trimmed.validate()

    block = {by_token[s.id]: s.seq for s in trimmed.sequences}
    return block, trimmed, aligned.width


# ---------------------------------------------------------------------------
# 2. the anchor tree ("PrincipalHits")
# ---------------------------------------------------------------------------


def _anchor_order(
    clusters: Seq[Cluster],
    tokens: dict[str, str],
    align: AlignBackend,
    trim: TrimBackend,
    tree: TreeBackend,
    warn: WarnFn | None,
) -> TreeResult:
    """A tree of the query's homologs alone -- one sequence per cluster."""
    aligned = align.align(
        [Sequence(tokens[c.id], c.anchor.gene.translation) for c in clusters]
    )
    aligned.validate()

    trimmed = reconcile_trim(aligned, trim.trim(aligned), trim.name)
    trimmed.validate()
    if trimmed.width == 0:
        raise BackendError("the anchor alignment trimmed away to zero columns")

    newick = tree.build(trimmed)
    return TreeResult(
        order=_order_from_newick(newick, tokens, clusters, warn),
        method="anchor",
        tip_labels=_tip_labels(tokens),
        newick=newick,
        supermatrix=trimmed,
        blocks=[],
    )


# ---------------------------------------------------------------------------
# 3. no tree at all
# ---------------------------------------------------------------------------


def _bitscore_order(clusters: Seq[Cluster]) -> TreeResult:
    """Best hit to the query first. ``blast_sort()`` used the BLAST line number.

    Ties break on cluster id so that two equally-scoring clusters do not swap places
    between runs -- ``blast_sort()`` inherited BLAST's own order for those.
    """
    ordered = sorted(clusters, key=lambda c: (-c.query_bitscore, c.id))
    return TreeResult(order=[c.id for c in ordered], method="bitscore")
