"""Stage 4: align the core, infer a tree, read the row order.

The three ordering methods and the ladder between them are driven with fake align/trim/
tree backends, so that a failure can be provoked exactly where the test wants one. The
tests marked ``needs_binaries`` run the real toolchain end to end.
"""

from __future__ import annotations

import shutil

import pytest

from corason.backends import Alignment, BackendError, Sequence
from corason.models import Cluster, ClusterGene, Gene, OrthoGroup, OrthoMember
from corason.steps.orthogroups import OrthoGroupResult
from corason.steps.tree_order import TreeOrderError, order_clusters

import networkx as nx

needs_binaries = pytest.mark.skipif(
    not shutil.which("FastTree"), reason="FastTree not on PATH"
)


# ---------------------------------------------------------------------------
# fake backends
# ---------------------------------------------------------------------------


class FakeAligner:
    """Pads every sequence to the longest with gaps. Deterministic, order preserving."""

    name = "fake-align"

    def __init__(self, fail: bool = False) -> None:
        self.fail = fail
        self.calls: list[list[str]] = []

    def info(self):  # pragma: no cover - never printed in these tests
        from corason.external import ToolInfo

        return ToolInfo("fake", "0", "in-process")

    def align(self, sequences):
        sequences = list(sequences)
        self.calls.append([s.id for s in sequences])
        if self.fail:
            raise BackendError("aligner refused")
        width = max((len(s.seq) for s in sequences), default=0)
        return Alignment([Sequence(s.id, s.seq.ljust(width, "-")) for s in sequences])


class FakeTrimmer:
    """Keeps the first ``keep`` columns. ``keep=None`` keeps everything."""

    name = "fake-trim"

    def __init__(self, keep: int | None = None) -> None:
        self.keep = keep

    def info(self):  # pragma: no cover
        from corason.external import ToolInfo

        return ToolInfo("fake", "0", "in-process")

    def trim(self, alignment):
        if self.keep is None:
            return alignment
        return Alignment([Sequence(s.id, s.seq[: self.keep]) for s in alignment.sequences])


class FakeTree:
    """Emits a Newick with tips in the order given by ``order_fn`` over the ids."""

    name = "fake-tree"

    def __init__(self, order_fn=None, fail: bool = False) -> None:
        self.order_fn = order_fn or (lambda ids: ids)
        self.fail = fail
        self.alignments: list[Alignment] = []

    def info(self):  # pragma: no cover
        from corason.external import ToolInfo

        return ToolInfo("fake", "0", "in-process")

    def build(self, alignment) -> str:
        self.alignments.append(alignment)
        if self.fail:
            raise BackendError("tree refused")
        tips = self.order_fn(list(alignment.ids))
        return "(" + ",".join(tips) + ");"


# ---------------------------------------------------------------------------
# builders
# ---------------------------------------------------------------------------


def make_gene(gene_id: str, index: int, translation: str) -> Gene:
    return Gene(
        id=gene_id,
        contig="c1",
        index=index,
        start=index * 100,
        end=index * 100 + 90,
        strand=1,
        product=f"product {gene_id}",
        translation=translation,
    )


def make_cluster(
    cluster_id: str,
    *,
    label: str | None = None,
    anchor_seq: str = "MKVLA",
    bitscore: float = 100.0,
    reference: bool = False,
) -> Cluster:
    anchor = make_gene(f"{cluster_id}_anchor", 0, anchor_seq)
    return Cluster(
        id=cluster_id,
        label=label or cluster_id,
        genome_id=cluster_id,
        organism=f"Organism {cluster_id}",
        contig="c1",
        genes=[ClusterGene(gene=anchor, family=1, is_anchor=True)],
        anchor_id=anchor.id,
        query_bitscore=bitscore,
        is_reference=reference,
    )


def make_group(group_id: int, members: dict[str, str]) -> OrthoGroup:
    """``members`` maps cluster id -> that cluster's protein sequence."""
    return OrthoGroup(
        id=group_id,
        members=[
            OrthoMember(cluster_id=cid, gene=make_gene(f"{cid}_g{group_id}", group_id, seq))
            for cid, seq in sorted(members.items())
        ],
    )


def make_ortho(core: list[OrthoGroup], n_clusters: int = 3) -> OrthoGroupResult:
    return OrthoGroupResult(
        groups=list(core),
        core=list(core),
        paralogous=[],
        graph=nx.Graph(),
        required_clusters=n_clusters,
        n_clusters=n_clusters,
    )


def collect_warnings():
    recorded: list[tuple[str, str, str]] = []

    def warn(scope: str, message: str, remedy: str = "") -> None:
        recorded.append((scope, message, remedy))

    return recorded, warn


def run(clusters, ortho, *, align=None, trim=None, tree=None, warn=None):
    return order_clusters(
        clusters=clusters,
        ortho=ortho,
        align=align or FakeAligner(),
        trim=trim or FakeTrimmer(),
        tree=tree or FakeTree(),
        warn=warn,
    )


THREE = ["A", "B", "C"]


def three_clusters(**kw) -> list[Cluster]:
    return [make_cluster(c, reference=(c == "A"), **kw) for c in THREE]


def two_core_groups() -> list[OrthoGroup]:
    return [
        make_group(1, {"A": "MKVLA", "B": "MKVLG", "C": "MKVLT"}),
        make_group(2, {"A": "WWYY", "B": "WWYF", "C": "WWYL"}),
    ]


# ---------------------------------------------------------------------------
# the core path
# ---------------------------------------------------------------------------


def test_a_core_of_two_groups_builds_a_supermatrix():
    clusters = three_clusters()
    result = run(clusters, make_ortho(two_core_groups()))

    assert result.method == "core"
    assert result.columns == 9  # 5 + 4
    assert len(result.supermatrix) == 3
    assert [b.group_id for b in result.blocks] == [1, 2]
    assert [b.columns for b in result.blocks] == [5, 4]


def test_blocks_concatenate_in_group_id_order():
    clusters = three_clusters()
    result = run(clusters, make_ortho(two_core_groups()))

    row = next(s.seq for s in result.supermatrix if s.id == "A")
    assert row == "MKVLA" + "WWYY"


def test_every_cluster_becomes_exactly_one_supermatrix_row():
    clusters = three_clusters()
    result = run(clusters, make_ortho(two_core_groups()))

    assert sorted(result.supermatrix.ids) == ["A", "B", "C"]
    assert len({len(s.seq) for s in result.supermatrix}) == 1


def test_a_cluster_absent_from_an_orthogroup_is_padded_with_gaps():
    """--core-fraction below 1 admits a group missing a cluster. The row must not shift."""
    clusters = three_clusters()
    partial = [
        make_group(1, {"A": "MKVLA", "B": "MKVLG", "C": "MKVLT"}),
        make_group(2, {"A": "WWYY", "B": "WWYF"}),  # C absent
    ]
    recorded, warn = collect_warnings()
    result = run(clusters, make_ortho(partial, n_clusters=2), warn=warn)

    row_c = next(s.seq for s in result.supermatrix if s.id == "C")
    assert row_c == "MKVLT" + "----"
    assert result.columns == 9
    assert result.blocks[1].clusters_present == 2
    assert any("all gaps" in message for _, message, _ in recorded)


def test_trimming_narrows_the_blocks():
    clusters = three_clusters()
    result = run(clusters, make_ortho(two_core_groups()), trim=FakeTrimmer(keep=3))

    assert [b.columns for b in result.blocks] == [3, 3]
    assert [b.columns_before_trim for b in result.blocks] == [5, 4]
    assert result.columns == 6


def test_a_trimmer_that_removes_every_column_keeps_the_alignment():
    """reconcile_trim subsumes the Perl's `unshaved` retry at CoreCluster.pl:131."""
    clusters = three_clusters()
    result = run(clusters, make_ortho(two_core_groups()), trim=FakeTrimmer(keep=0))

    assert result.method == "core"
    assert [b.columns for b in result.blocks] == [5, 4]


def test_the_tree_is_built_from_the_supermatrix():
    clusters = three_clusters()
    tree = FakeTree()
    result = run(clusters, make_ortho(two_core_groups()), tree=tree)

    assert len(tree.alignments) == 1
    assert tree.alignments[0].width == 9
    assert result.newick == "(A,B,C);"


def test_leaf_order_becomes_row_order():
    clusters = three_clusters()
    tree = FakeTree(order_fn=lambda ids: sorted(ids, reverse=True))
    result = run(clusters, make_ortho(two_core_groups()), tree=tree)

    assert result.order == ["C", "B", "A"]
    assert result.from_tree is True


def test_ragged_sequences_are_aligned_before_concatenation():
    clusters = three_clusters()
    ragged = [make_group(1, {"A": "MKVLAAA", "B": "MK", "C": "MKVL"})]
    result = run(clusters, make_ortho(ragged + [make_group(2, {c: "WW" for c in THREE})]))

    assert result.blocks[0].columns == 7
    assert next(s.seq for s in result.supermatrix if s.id == "B") == "MK-----" + "WW"


# ---------------------------------------------------------------------------
# the ladder: core -> anchor -> bitscore
# ---------------------------------------------------------------------------


def test_a_core_of_one_group_falls_back_to_the_anchor_tree():
    """CoreCluster.pl:153 tests `if ($boolCore > 1)`: one core gene is not enough."""
    clusters = three_clusters()
    single = make_ortho([make_group(1, {c: "MKVLA" for c in THREE})])

    recorded, warn = collect_warnings()
    result = run(clusters, single, warn=warn)

    assert result.method == "anchor"
    assert any("too few to concatenate" in m for _, m, _ in recorded)


def test_an_empty_core_falls_back_to_the_anchor_tree():
    clusters = three_clusters()
    result = run(clusters, make_ortho([]))
    assert result.method == "anchor"


def test_the_anchor_tree_uses_one_sequence_per_cluster():
    clusters = [
        make_cluster("A", anchor_seq="MKVLA", reference=True),
        make_cluster("B", anchor_seq="MKVLG"),
        make_cluster("C", anchor_seq="MKVLT"),
    ]
    align = FakeAligner()
    result = run(clusters, make_ortho([]), align=align)

    assert align.calls == [["A", "B", "C"]]
    assert result.method == "anchor"
    assert result.columns == 5


def test_a_failing_core_alignment_falls_back_rather_than_raising():
    """The aligner fails on the core, but the anchor path uses the same backend..."""
    clusters = three_clusters()
    recorded, warn = collect_warnings()
    result = run(clusters, make_ortho(two_core_groups()), align=FakeAligner(fail=True), warn=warn)

    # ...so it fails too, and the run lands on bit score.
    assert result.method == "bitscore"
    assert any(scope == "core tree" for scope, _, _ in recorded)
    assert any(scope == "anchor tree" for scope, _, _ in recorded)


def test_a_failing_core_tree_still_reaches_the_anchor_tree():
    """Only the supermatrix tree fails; the smaller anchor alignment succeeds."""
    clusters = three_clusters()

    class FailOnWideAlignments(FakeTree):
        def build(self, alignment):
            if alignment.width > 5:
                raise BackendError("supermatrix too gappy")
            return super().build(alignment)

    result = run(clusters, make_ortho(two_core_groups()), tree=FailOnWideAlignments())
    assert result.method == "anchor"


def test_a_failing_tree_backend_falls_all_the_way_to_bitscore():
    clusters = three_clusters()
    recorded, warn = collect_warnings()
    result = run(clusters, make_ortho(two_core_groups()), tree=FakeTree(fail=True), warn=warn)

    assert result.method == "bitscore"
    assert result.newick is None
    assert result.supermatrix is None
    assert result.from_tree is False
    assert any("bit score" in m for s, m, _ in recorded if s == "row order")


# ---------------------------------------------------------------------------
# the bit-score fallback
# ---------------------------------------------------------------------------


def test_bitscore_order_is_best_hit_first():
    clusters = [
        make_cluster("A", bitscore=100.0, reference=True),
        make_cluster("B", bitscore=300.0),
        make_cluster("C", bitscore=200.0),
    ]
    result = run(clusters, make_ortho([]), tree=FakeTree(fail=True))

    assert result.method == "bitscore"
    assert result.order == ["B", "C", "A"]


def test_bitscore_ties_break_on_cluster_id():
    """`blast_sort()` inherited BLAST's own line order for equal scores."""
    clusters = [
        make_cluster("C", bitscore=200.0, reference=True),
        make_cluster("A", bitscore=200.0),
        make_cluster("B", bitscore=200.0),
    ]
    result = run(clusters, make_ortho([]), tree=FakeTree(fail=True))
    assert result.order == ["A", "B", "C"]


def test_no_clusters_is_an_error():
    with pytest.raises(TreeOrderError, match="no clusters"):
        run([], make_ortho([]))


# ---------------------------------------------------------------------------
# leaf labels
# ---------------------------------------------------------------------------


def test_labels_are_made_newick_safe_before_inference():
    clusters = [
        make_cluster("A", label="Streptomyces sp. H021", reference=True),
        make_cluster("B", label="Streptomyces (draft)"),
        make_cluster("C", label="Amycolatopsis sp. AA4"),
    ]
    tree = FakeTree()
    result = run(clusters, make_ortho(two_core_groups()), tree=tree)

    for tip in tree.alignments[0].ids:
        assert not set(tip) & set("(),:; ")
    assert result.order == ["A", "B", "C"]  # mapped back to cluster ids


def test_labels_that_sanitize_to_the_same_token_stay_distinct():
    """`Streptomyces sp. H021` and `Streptomyces sp; H021` both collapse to one token."""
    clusters = [
        make_cluster("A", label="Streptomyces sp. H021", reference=True),
        make_cluster("B", label="Streptomyces sp; H021"),
        make_cluster("C", label="Other"),
    ]
    tree = FakeTree()
    result = run(clusters, make_ortho(two_core_groups()), tree=tree)

    tips = tree.alignments[0].ids
    assert len(set(tips)) == 3
    assert sorted(result.order) == ["A", "B", "C"]


def test_a_cluster_missing_from_the_tree_is_appended_and_reported():
    clusters = three_clusters()
    dropping = FakeTree(order_fn=lambda ids: [i for i in ids if i != "B"])

    recorded, warn = collect_warnings()
    result = run(clusters, make_ortho(two_core_groups()), tree=dropping, warn=warn)

    assert result.order == ["A", "C", "B"]
    assert any("absent from the inferred tree" in m for _, m, _ in recorded)


def test_warn_is_optional():
    assert run(three_clusters(), make_ortho([])).method == "anchor"


# ---------------------------------------------------------------------------
# against the real toolchain
# ---------------------------------------------------------------------------


@needs_binaries
def test_real_backends_produce_a_core_tree():
    from corason.backends.align import FamsaAligner
    from corason.backends.tree import FastTreeBuilder
    from corason.backends.trim import TrimalTrimmer

    clusters = [make_cluster(c, reference=(c == "A")) for c in ("A", "B", "C", "D")]
    core = [
        make_group(
            1,
            {
                "A": "MKVLAAGIVGLSTAAQLAHRGHEVTLLEARGRVGGRLHTHRFAGGDVDLGAAWIHGVGGNP",
                "B": "MKVLAAGIVGLSTAAQLAHRGHEVTLLEARGRVGGRLHTHRFAGGDVDLGAAWIHGVGGNS",
                "C": "MKVLAAGIVGLSAAAQLAHRGHEVTLLEARGRVGGRLHTHRFAGGDVDLGAAWIHGVGGNP",
                "D": "MRVLAAGIVGLSTAAQLAHRGHEVTLLEARGRVGGRLHTHRFAGGDVDLGAAWIHGVGGNP",
            },
        ),
        make_group(
            2,
            {
                "A": "MSTNPKPQRKTKRNTNRRPQDVKFPGGGQIVGGVYLLPRRGPRLGVRATRKTSERSQPRGR",
                "B": "MSTNPKPQRKTKRNTNRRPQDVKFPGGGQIVGGVYLLPRRGPRLGVRATRKTSERSQPRGH",
                "C": "MSTNPKPQRKTKRNTNRRPQDVKFPGGGQIVGGVYLLPRRGPRLGVRATRKTSERSQPRGY",
                "D": "MSTNPKPQRKTKRNTNRRPQDVKFPGGGQIVGGVYLLPRRGPRLGVRATRKTSERSQPRGW",
            },
        ),
    ]

    result = order_clusters(
        clusters=clusters,
        ortho=make_ortho(core, n_clusters=4),
        align=FamsaAligner(),
        trim=TrimalTrimmer(),
        tree=FastTreeBuilder(),
    )

    assert result.method == "core"
    assert sorted(result.order) == ["A", "B", "C", "D"]
    assert result.columns > 0
    assert result.newick and result.newick.endswith(";")


@needs_binaries
def test_real_backends_fall_back_to_the_anchor_tree_without_a_core():
    from corason.backends.align import FamsaAligner
    from corason.backends.tree import FastTreeBuilder
    from corason.backends.trim import TrimalTrimmer

    seqs = {
        "A": "MKVLAAGIVGLSTAAQLAHRGHEVTLLEARGRVGGRLHTHRFAGGDVDLGAAWIHGVGGNP",
        "B": "MKVLAAGIVGLSTAAQLAHRGHEVTLLEARGRVGGRLHTHRFAGGDVDLGAAWIHGVGGNS",
        "C": "MKVLAAGIVGLSAAAQLAHRGHEVTLLEARGRVGGRLHTHRFAGGDVDLGAAWIHGVGGNP",
    }
    clusters = [
        make_cluster(c, anchor_seq=s, reference=(c == "A")) for c, s in seqs.items()
    ]

    result = order_clusters(
        clusters=clusters,
        ortho=make_ortho([], n_clusters=3),
        align=FamsaAligner(),
        trim=TrimalTrimmer(),
        tree=FastTreeBuilder(),
    )

    assert result.method == "anchor"
    assert sorted(result.order) == ["A", "B", "C"]
