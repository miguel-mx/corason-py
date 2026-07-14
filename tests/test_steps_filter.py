"""Stage 2: dropping clusters that share too little with the reference cluster.

Stage 2 is a pure function over the clusters stage 1 built, so these tests construct
:class:`Cluster` objects directly rather than driving a search backend.
"""

from __future__ import annotations

import pytest

from corason.models import Cluster, ClusterGene, Gene, GeneFamily
from corason.steps.filter import FilterError, FilterResult, filter_clusters

# ---------------------------------------------------------------------------
# builders
# ---------------------------------------------------------------------------


def make_cluster(
    cluster_id: str,
    families: list[int | None],
    *,
    anchor: int = 0,
    reference: bool = False,
    genome_id: str | None = None,
    label: str | None = None,
) -> Cluster:
    """A cluster whose genes carry exactly ``families``; gene ``anchor`` is the hit.

    ``None`` is the no-homolog gene -- the one the Perl scored as family ``0`` and
    then counted toward its own threshold.
    """
    genes = [
        ClusterGene(
            gene=Gene(
                id=f"{cluster_id}_g{i}",
                contig="c1",
                index=i,
                start=i * 100,
                end=i * 100 + 90,
                strand=1,
                product=f"product {i}",
                translation="M" + "A" * (i + 1),
            ),
            family=family,
            identity=90.0 if family is not None else 0.0,
            is_anchor=(i == anchor),
        )
        for i, family in enumerate(families)
    ]
    return Cluster(
        id=cluster_id,
        label=cluster_id if label is None else label,
        genome_id=genome_id or cluster_id,
        organism=f"Organism {genome_id or cluster_id}",
        contig="c1",
        genes=genes,
        anchor_id=f"{cluster_id}_g{anchor}",
        is_reference=reference,
    )


def reference_cluster(families: list[int | None] | None = None, **kw) -> Cluster:
    return make_cluster("ref", families or [1, 2, 3, 4], reference=True, **kw)


def collect_warnings() -> tuple[list[tuple[str, str, str]], object]:
    recorded: list[tuple[str, str, str]] = []

    def warn(scope: str, message: str, remedy: str = "") -> None:
        recorded.append((scope, message, remedy))

    return recorded, warn


def run(clusters, *, min_shared=2, families=None, warn=None) -> FilterResult:
    return filter_clusters(
        clusters, min_shared_families=min_shared, families=families, warn=warn
    )


def label_of(result: FilterResult, cluster_id: str) -> str:
    return next(c.label for c in result.kept if c.id == cluster_id)


# ---------------------------------------------------------------------------
# the threshold
# ---------------------------------------------------------------------------


def test_cluster_meeting_the_threshold_is_kept():
    # anchor is family 1; shares families 2 and 3 -> two shared families.
    keep = make_cluster("a", [1, 2, 3], anchor=0)
    result = run([reference_cluster(), keep])

    assert [c.id for c in result.kept] == ["ref", "a"]
    assert result.dropped == []
    assert result.shared_counts["a"] == 2


def test_cluster_below_the_threshold_is_dropped():
    thin = make_cluster("a", [1, 2], anchor=0)  # shares only family 2
    other = make_cluster("b", [1, 2, 3], anchor=0)
    result = run([reference_cluster(), thin, other])

    assert [c.id for c in result.kept] == ["ref", "b"]
    assert [c.id for c in result.dropped] == ["a"]
    assert result.shared_counts["a"] == 1


def test_the_anchor_family_does_not_count_as_shared():
    """The query's own hit is not evidence that the *context* is conserved.

    Run at a threshold of 1, where counting the anchor would be the difference
    between keeping ``a`` and dropping it.
    """
    only_the_query = make_cluster("a", [7, 7, 7], anchor=0)
    survivor = make_cluster("b", [1, 2, 3], anchor=0)
    result = run([reference_cluster(), only_the_query, survivor], min_shared=1)

    assert result.shared_counts["a"] == 0
    assert [c.id for c in result.dropped] == ["a"]


def test_a_gene_with_no_homolog_contributes_nothing():
    # Genes with family None are the Perl's `0` column. Two real shared families here.
    cluster = make_cluster("a", [1, None, 2, None, 3], anchor=0)
    result = run([reference_cluster(), cluster])
    assert result.shared_counts["a"] == 2


def test_anchor_with_no_family_leaves_every_family_shared():
    """The anchor matched no reference gene, so there is no family to exclude."""
    cluster = make_cluster("a", [None, 2, 3], anchor=0)
    result = run([reference_cluster(), cluster])
    assert result.shared_counts["a"] == 2


def test_zero_threshold_keeps_everything():
    thin = make_cluster("a", [1], anchor=0)
    result = run([reference_cluster(), thin], min_shared=0)
    assert result.n_kept == 2
    assert result.dropped == []


# ---------------------------------------------------------------------------
# the bug this stage exists to fix (PLAN.md §8, ReadingInputs.pl:21,41)
# ---------------------------------------------------------------------------


def test_a_no_homolog_gene_does_not_buy_a_cluster_past_the_threshold():
    """The two clusters of PLAN.md §8: identical shared content, opposite Perl verdicts.

    ``with_gap`` holds one shared family (5) plus a gene with no homolog; the Perl saw
    distinct column-4 values ``{0, 1, 5}`` = 3 and kept it. ``without_gap`` holds the
    same one shared family with every gene homologous: ``{1, 5}`` = 2, dropped. The
    better-conserved cluster was the one discarded.

    Both must now receive the same verdict, because both share exactly one family.
    """
    with_gap = make_cluster("with_gap", [1, 5, None], anchor=0)
    without_gap = make_cluster("without_gap", [1, 5], anchor=0)
    clusters = [reference_cluster(), with_gap, without_gap]

    assert run(clusters, min_shared=1).shared_counts == {
        "ref": 3,
        "with_gap": 1,
        "without_gap": 1,
    }

    kept = run(clusters, min_shared=1).kept
    assert {c.id for c in kept} == {"ref", "with_gap", "without_gap"}

    with pytest.raises(FilterError):  # at the default, neither reaches 2
        run(clusters, min_shared=2)


def test_shared_count_ignores_the_number_of_distinct_column_values():
    """``{0, 1, 5}`` is three distinct values but one shared family."""
    cluster = make_cluster("a", [1, 5, None], anchor=0)
    result = run([reference_cluster(), cluster], min_shared=1)
    assert result.shared_counts["a"] == 1


# ---------------------------------------------------------------------------
# the reference cluster
# ---------------------------------------------------------------------------


def test_the_reference_is_kept_even_below_the_threshold():
    """A reference truncated against a short contig can share fewer than it defines."""
    thin_reference = make_cluster("ref", [1, 2], anchor=0, reference=True)
    other = make_cluster("a", [1, 2, 3], anchor=0)

    recorded, warn = collect_warnings()
    result = run([thin_reference, other], min_shared=2, warn=warn)

    assert result.reference_cluster.id == "ref"
    assert result.shared_counts["ref"] == 1  # below the threshold, kept regardless
    assert any("defines them" in message for _, message, _ in recorded)


def test_reference_above_the_threshold_warns_about_nothing():
    recorded, warn = collect_warnings()
    run([reference_cluster(), make_cluster("a", [1, 2, 3])], warn=warn)
    assert recorded == []


def test_missing_reference_is_an_error():
    with pytest.raises(FilterError, match="no reference cluster"):
        run([make_cluster("a", [1, 2, 3])])


def test_no_clusters_is_an_error():
    with pytest.raises(FilterError, match="no clusters"):
        run([])


def test_reference_cluster_property_finds_it():
    result = run([make_cluster("a", [1, 2, 3]), reference_cluster()])
    assert result.reference_cluster.is_reference


# ---------------------------------------------------------------------------
# too little survives
# ---------------------------------------------------------------------------


def test_reference_alone_names_the_real_problem():
    """One cluster in, one out: the query simply has no homolog elsewhere."""
    with pytest.raises(FilterError, match="only in the reference genome"):
        run([reference_cluster()])


def test_all_neighbors_dropped_reports_the_best_near_miss():
    thin = [make_cluster(f"c{i}", [1, 2], anchor=0) for i in range(3)]
    with pytest.raises(FilterError, match="the best manages 1"):
        run([reference_cluster(), *thin], min_shared=3)


def test_two_survivors_are_enough():
    result = run([reference_cluster(), make_cluster("a", [1, 2, 3])])
    assert result.n_kept == 2


# ---------------------------------------------------------------------------
# the frequency table
# ---------------------------------------------------------------------------


def test_frequency_counts_clusters_not_genes():
    """Three genes of family 2 in one cluster are one cluster containing family 2."""
    cluster = make_cluster("a", [1, 2, 2, 2, 3], anchor=0)
    result = run([reference_cluster([1, 2, 3]), cluster])
    assert result.frequency == {1: 2, 2: 2, 3: 2}


def test_frequency_ignores_dropped_clusters():
    kept = make_cluster("a", [1, 2, 3], anchor=0)
    dropped = make_cluster("b", [1, 4], anchor=0)  # shares only family 4
    result = run([reference_cluster([1, 2, 3]), kept, dropped])

    assert [c.id for c in result.dropped] == ["b"]
    assert 4 not in result.frequency  # family 4 lived only in the dropped cluster


def test_frequency_is_ascending_by_family_id():
    cluster = make_cluster("a", [3, 1, 2], anchor=0)
    result = run([reference_cluster([1, 2, 3]), cluster])
    assert list(result.frequency) == [1, 2, 3]


def test_frequency_reports_families_that_survive_nowhere():
    """A family whose only gene collapsed onto a lower id still exists; show it as 0."""
    families = {
        i: GeneFamily(id=i, reference_gene_id=f"g{i}", product=f"product {i}")
        for i in (1, 2, 3, 9)
    }
    result = run(
        [reference_cluster([1, 2, 3]), make_cluster("a", [1, 2, 3])], families=families
    )
    assert result.frequency == {1: 2, 2: 2, 3: 2, 9: 0}


def test_frequency_without_families_lists_only_what_was_seen():
    result = run([reference_cluster([1, 2, 3]), make_cluster("a", [1, 2, 3])])
    assert set(result.frequency) == {1, 2, 3}


def test_core_families_are_those_in_every_survivor():
    ref = reference_cluster([1, 2, 3])
    a = make_cluster("a", [1, 2, 3], anchor=0)
    b = make_cluster("b", [1, 2, 4], anchor=0)  # lacks 3, adds 4
    result = run([ref, a, b])

    assert result.frequency == {1: 3, 2: 3, 3: 2, 4: 1}
    assert result.core_families() == [1, 2]


# ---------------------------------------------------------------------------
# what the user is told
# ---------------------------------------------------------------------------


def test_a_dropped_cluster_is_reported_with_its_count():
    recorded, warn = collect_warnings()
    run([reference_cluster(), make_cluster("a", [1, 2, 3]), make_cluster("b", [1, 2])], warn=warn)

    scope, message, remedy = next(w for w in recorded if w[0] == "b")
    assert "shares 1 gene family" in message
    assert "needs 2" in message
    assert "--min-shared-families" in remedy


def test_pluralisation_of_the_shared_count():
    recorded, warn = collect_warnings()
    run(
        [reference_cluster(), make_cluster("a", [1, 2, 3, 4]), make_cluster("b", [9])],
        min_shared=3,
        warn=warn,
    )
    message = next(m for s, m, _ in recorded if s == "b")
    assert "shares 0 gene families" in message


def test_a_genome_losing_its_last_cluster_is_named():
    ref = reference_cluster()
    thin = make_cluster("a", [1, 2], anchor=0, genome_id="G1")
    other = make_cluster("b", [1, 2, 3], anchor=0, genome_id="G2")

    recorded, warn = collect_warnings()
    run([ref, thin, other], warn=warn)

    message = next(m for s, m, _ in recorded if s == "a")
    assert "contributes nothing to the tree" in message


def test_a_genome_keeping_another_cluster_is_not_named():
    """Two paralogs, one conserved: the genome still reaches the tree."""
    ref = reference_cluster()
    weak = make_cluster("a", [1, 2], anchor=0, genome_id="G1")
    strong = make_cluster("b", [1, 2, 3], anchor=0, genome_id="G1")

    recorded, warn = collect_warnings()
    run([ref, weak, strong], warn=warn)

    message = next(m for s, m, _ in recorded if s == "a")
    assert "contributes nothing" not in message


def test_warn_is_optional():
    result = run([reference_cluster(), make_cluster("a", [1, 2])], min_shared=1)
    assert result.n_kept == 2


# ---------------------------------------------------------------------------
# relabelling the survivors
# ---------------------------------------------------------------------------
#
# Stage 1 suffixes a label with its anchor as soon as a genome yields two candidates.
# Once the filter drops one, the suffix names the survivor against a row nobody can see.


def test_a_sole_survivor_loses_its_anchor_suffix():
    ref = reference_cluster()
    weak = make_cluster("a", [1], anchor=0, genome_id="G1", label="Organism G1 [a_g0]")
    strong = make_cluster("b", [1, 2, 3], anchor=0, genome_id="G1", label="Organism G1 [b_g0]")

    result = run([ref, weak, strong])

    assert [c.id for c in result.kept] == ["ref", "b"]
    assert label_of(result, "b") == "Organism G1"


def test_surviving_paralogs_keep_their_suffixes():
    """Two rows from one genome: the suffix is the only thing telling them apart."""
    ref = reference_cluster()
    one = make_cluster("a", [1, 2, 3], anchor=0, genome_id="G1", label="Organism G1 [a_g0]")
    two = make_cluster("b", [1, 2, 3], anchor=0, genome_id="G1", label="Organism G1 [b_g0]")

    result = run([ref, one, two])

    assert label_of(result, "a") == "Organism G1 [a_g0]"
    assert label_of(result, "b") == "Organism G1 [b_g0]"


def test_a_dropped_cluster_keeps_the_label_its_warning_was_written_with():
    """The warning says `Organism G1 [a_g0]`; the report's dropped table must agree."""
    ref = reference_cluster()
    weak = make_cluster("a", [1], anchor=0, genome_id="G1", label="Organism G1 [a_g0]")
    strong = make_cluster("b", [1, 2, 3], anchor=0, genome_id="G1", label="Organism G1 [b_g0]")

    recorded, warn = collect_warnings()
    result = run([ref, weak, strong], warn=warn)

    assert [scope for scope, _, _ in recorded] == ["Organism G1 [a_g0]"]
    assert result.dropped[0].label == "Organism G1 [a_g0]"


def test_relabelling_does_not_mutate_the_clusters_it_was_given():
    ref = reference_cluster()
    weak = make_cluster("a", [1], anchor=0, genome_id="G1", label="Organism G1 [a_g0]")
    strong = make_cluster("b", [1, 2, 3], anchor=0, genome_id="G1", label="Organism G1 [b_g0]")

    run([ref, weak, strong])

    assert strong.label == "Organism G1 [b_g0]"


def test_an_unsuffixed_sole_survivor_is_untouched():
    ref = reference_cluster()
    only = make_cluster("a", [1, 2, 3], genome_id="G1", label="Organism G1")

    result = run([ref, only])

    assert label_of(result, "a") == "Organism G1"


# ---------------------------------------------------------------------------
# result bookkeeping
# ---------------------------------------------------------------------------


def test_stage_1_order_is_preserved():
    clusters = [
        reference_cluster(),
        make_cluster("c", [1, 2, 3]),
        make_cluster("a", [1, 2, 3]),
        make_cluster("b", [1, 2, 3]),
    ]
    assert [c.id for c in run(clusters).kept] == ["ref", "c", "a", "b"]


def test_shared_counts_cover_dropped_clusters_too():
    result = run(
        [reference_cluster(), make_cluster("a", [1, 2, 3]), make_cluster("b", [1, 2])]
    )
    assert set(result.shared_counts) == {"ref", "a", "b"}
    assert result.shared_counts["b"] == 1


def test_counts_and_genomes():
    ref = reference_cluster(genome_id="G0")
    a = make_cluster("a", [1, 2, 3], genome_id="G1")
    b = make_cluster("b", [1, 2, 3], genome_id="G1")  # paralog, same genome
    c = make_cluster("c", [1, 2], genome_id="G2")

    result = run([ref, a, b, c])
    assert (result.n_kept, result.n_dropped) == (3, 1)
    assert result.genomes_kept == 2
    assert result.threshold == 2
