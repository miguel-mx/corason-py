"""Stage 3: reciprocal best hits, their connected components, and the core.

The graph logic is driven with a scripted :class:`FakeSearch` so that each reciprocity,
tie-break and chaining case can be stated exactly. The tests marked ``needs_blast``
check that the same code paths survive a real all-vs-all search.
"""

from __future__ import annotations

import shutil
from pathlib import Path

import pytest

from corason.backends import Database, Hit, Sequence
from corason.backends.search import BlastSearch
from corason.config import RunParams
from corason.external import ToolInfo
from corason.models import Cluster, ClusterGene, Gene
from corason.steps.orthogroups import (
    OrthoGroupError,
    build_orthogroups,
    member_key,
    required_clusters,
)

needs_blast = pytest.mark.skipif(
    not (shutil.which("blastp") and shutil.which("makeblastdb")),
    reason="BLAST+ not on PATH",
)


class FakeSearch:
    """Returns scripted hits. ``responder(queries, evalue) -> list[Hit]``."""

    name = "fake"

    def __init__(self, responder) -> None:
        self.responder = responder
        self.searches: list[tuple[list[str], float]] = []

    def info(self) -> ToolInfo:
        return ToolInfo("fake", "0", "in-process")

    def make_db(self, sequences, prefix: Path) -> Database:
        return Database(path=prefix, backend=self.name, ids={s.id: s.id for s in sequences})

    def search(self, queries, db, *, evalue, min_bitscore=0.0, threads=1, max_targets=None):
        queries = list(queries)
        self.searches.append(([q.id for q in queries], evalue))
        return [h for h in self.responder(queries, evalue) if h.bitscore >= min_bitscore]


def params_for(tmp_path: Path, query_file: Path, gbk_dir: Path, **kw) -> RunParams:
    base = {
        "query": query_file,
        "genomes": [gbk_dir],
        "reference": "ref",
        "out": tmp_path / "out",
    }
    base.update(kw)
    return RunParams(**base)


# ---------------------------------------------------------------------------
# builders
# ---------------------------------------------------------------------------


def make_cluster(cluster_id: str, gene_ids: list[str], *, reference: bool = False) -> Cluster:
    genes = [
        ClusterGene(
            gene=Gene(
                id=gene_id,
                contig="c1",
                index=i,
                start=i * 100,
                end=i * 100 + 90,
                strand=1,
                product=f"product {gene_id}",
                translation="M" + "A" * (i + 2),
            ),
            family=i + 1,
            is_anchor=(i == 0),
        )
        for i, gene_id in enumerate(gene_ids)
    ]
    return Cluster(
        id=cluster_id,
        label=cluster_id,
        genome_id=cluster_id,
        organism=f"Organism {cluster_id}",
        contig="c1",
        genes=genes,
        anchor_id=gene_ids[0],
        is_reference=reference,
    )


def key(cluster_id: str, gene_id: str) -> str:
    return member_key(cluster_id, gene_id)


def hits_from(pairs: list[tuple[str, str]], *, bitscore: float = 200.0) -> list[Hit]:
    """Symmetric hits for each pair, so every pair is reciprocal unless overridden."""
    out: list[Hit] = []
    for a, b in pairs:
        out.append(Hit(query=a, subject=b, identity=90.0, evalue=1e-40, bitscore=bitscore))
        out.append(Hit(query=b, subject=a, identity=90.0, evalue=1e-40, bitscore=bitscore))
    return out


def responder_for(hits: list[Hit]):
    return lambda queries, evalue: hits


def collect_warnings():
    recorded: list[tuple[str, str, str]] = []

    def warn(scope: str, message: str, remedy: str = "") -> None:
        recorded.append((scope, message, remedy))

    return recorded, warn


def run(clusters, hits, params, tmp_path, warn=None):
    return build_orthogroups(
        clusters=clusters,
        params=params,
        search=FakeSearch(responder_for(hits)),
        workdir=tmp_path,
        warn=warn,
    )


@pytest.fixture()
def params(tmp_path, query_file, gbk_dir) -> RunParams:
    return params_for(tmp_path, query_file, gbk_dir)


# ---------------------------------------------------------------------------
# required_clusters
# ---------------------------------------------------------------------------


def test_full_core_fraction_demands_every_cluster():
    assert required_clusters(9, 1.0) == 9


def test_core_fraction_rounds_up():
    assert required_clusters(9, 0.5) == 5


def test_core_fraction_absorbs_float_error():
    """0.8 * 5 is 4.000000000000001; demanding 5 clusters would be wrong."""
    assert required_clusters(5, 0.8) == 4


def test_core_fraction_never_falls_below_two():
    assert required_clusters(10, 0.01) == 2


def test_core_fraction_never_exceeds_the_cluster_count():
    assert required_clusters(3, 1.0) == 3


def test_invalid_core_fraction_is_rejected():
    with pytest.raises(OrthoGroupError):
        required_clusters(5, 0.0)


# ---------------------------------------------------------------------------
# reciprocity
# ---------------------------------------------------------------------------


def test_mutual_best_hits_form_an_edge(params, tmp_path):
    clusters = [make_cluster("A", ["a1"], reference=True), make_cluster("B", ["b1"])]
    result = run(clusters, hits_from([("A::a1", "B::b1")]), params, tmp_path)

    assert result.graph.has_edge("A::a1", "B::b1")
    assert result.n_core == 1
    assert result.core[0].n_clusters == 2


def test_a_one_way_best_hit_forms_no_edge(params, tmp_path):
    """a1 chooses b1, but b1 prefers b-cluster's other gene. Not reciprocal."""
    clusters = [
        make_cluster("A", ["a1", "a2"], reference=True),
        make_cluster("B", ["b1"]),
    ]
    hits = [
        Hit(query="A::a1", subject="B::b1", identity=90.0, evalue=1e-40, bitscore=200.0),
        Hit(query="B::b1", subject="A::a2", identity=90.0, evalue=1e-40, bitscore=300.0),
        Hit(query="B::b1", subject="A::a1", identity=90.0, evalue=1e-40, bitscore=100.0),
        Hit(query="A::a2", subject="B::b1", identity=90.0, evalue=1e-40, bitscore=300.0),
    ]
    result = run(clusters, hits, params, tmp_path)

    assert not result.graph.has_edge("A::a1", "B::b1")
    assert result.graph.has_edge("A::a2", "B::b1")


def test_hits_within_one_cluster_are_ignored(params, tmp_path):
    """A gene is trivially its own best hit at home; the Perl's `next` was commented out."""
    clusters = [make_cluster("A", ["a1", "a2"], reference=True), make_cluster("B", ["b1"])]
    hits = hits_from([("A::a1", "A::a1"), ("A::a1", "A::a2")]) + hits_from(
        [("A::a1", "B::b1")]
    )
    result = run(clusters, hits, params, tmp_path)

    assert not result.graph.has_edge("A::a1", "A::a2")
    assert not result.graph.has_edge("A::a1", "A::a1")
    assert result.graph.has_edge("A::a1", "B::b1")


def test_genes_with_no_reciprocal_hit_are_singletons(params, tmp_path):
    clusters = [make_cluster("A", ["a1", "a2"], reference=True), make_cluster("B", ["b1"])]
    result = run(clusters, hits_from([("A::a1", "B::b1")]), params, tmp_path)

    assert result.singletons == 1  # a2 has no partner
    assert all(len(g) >= 2 for g in result.groups)


# ---------------------------------------------------------------------------
# ranking: bit score, not percent identity (allvsall.pl bestHit)
# ---------------------------------------------------------------------------


def test_best_hit_is_chosen_by_bitscore_not_identity(params, tmp_path):
    """b1 is 99% identical over a short stretch; b2 is a full-length homolog at 40%.

    The Perl compared ``$sp[2]`` -- percent identity -- and would pick b1.
    """
    clusters = [make_cluster("A", ["a1"], reference=True), make_cluster("B", ["b1", "b2"])]
    hits = [
        Hit(query="A::a1", subject="B::b1", identity=99.0, evalue=1e-10, bitscore=50.0),
        Hit(query="A::a1", subject="B::b2", identity=40.0, evalue=1e-60, bitscore=400.0),
        Hit(query="B::b2", subject="A::a1", identity=40.0, evalue=1e-60, bitscore=400.0),
        Hit(query="B::b1", subject="A::a1", identity=99.0, evalue=1e-10, bitscore=50.0),
    ]
    result = run(clusters, hits, params, tmp_path)

    assert result.graph.has_edge("A::a1", "B::b2")
    assert not result.graph.has_edge("A::a1", "B::b1")


def test_an_exact_tie_resolves_to_the_smaller_key(params, tmp_path):
    """allvsall.pl:135's `elsif` was meant to keep both; identical conditions made it dead."""
    clusters = [make_cluster("A", ["a1"], reference=True), make_cluster("B", ["b1", "b2"])]
    tie = dict(identity=90.0, evalue=1e-40, bitscore=200.0)
    hits = [
        Hit(query="A::a1", subject="B::b2", **tie),  # printed first
        Hit(query="A::a1", subject="B::b1", **tie),
        Hit(query="B::b1", subject="A::a1", **tie),
        Hit(query="B::b2", subject="A::a1", **tie),
    ]
    result = run(clusters, hits, params, tmp_path)

    assert result.graph.has_edge("A::a1", "B::b1")  # B::b1 < B::b2
    assert not result.graph.has_edge("A::a1", "B::b2")


def test_the_tie_break_does_not_depend_on_hit_order(params, tmp_path):
    clusters = [make_cluster("A", ["a1"], reference=True), make_cluster("B", ["b1", "b2"])]
    tie = dict(identity=90.0, evalue=1e-40, bitscore=200.0)
    forward = [
        Hit(query="A::a1", subject="B::b1", **tie),
        Hit(query="A::a1", subject="B::b2", **tie),
        Hit(query="B::b1", subject="A::a1", **tie),
        Hit(query="B::b2", subject="A::a1", **tie),
    ]
    reverse = list(reversed(forward))

    edges_forward = set(map(frozenset, run(clusters, forward, params, tmp_path).graph.edges))
    edges_reverse = set(map(frozenset, run(clusters, reverse, params, tmp_path).graph.edges))
    assert edges_forward == edges_reverse


# ---------------------------------------------------------------------------
# components, single copy, and the core
# ---------------------------------------------------------------------------


def test_a_component_spanning_every_cluster_is_core(params, tmp_path):
    clusters = [
        make_cluster("A", ["a1"], reference=True),
        make_cluster("B", ["b1"]),
        make_cluster("C", ["c1"]),
    ]
    hits = hits_from([("A::a1", "B::b1"), ("B::b1", "C::c1"), ("A::a1", "C::c1")])
    result = run(clusters, hits, params, tmp_path)

    assert result.n_core == 1
    assert result.core[0].clusters == {"A", "B", "C"}
    assert result.has_core() is False  # one core gene is not enough to concatenate


def test_components_chain_where_the_perl_demanded_a_clique(params, tmp_path):
    """a1--b1--c1 with no a1--c1 edge. A clique test would reject this group."""
    clusters = [
        make_cluster("A", ["a1"], reference=True),
        make_cluster("B", ["b1"]),
        make_cluster("C", ["c1"]),
    ]
    hits = hits_from([("A::a1", "B::b1"), ("B::b1", "C::c1")])
    result = run(clusters, hits, params, tmp_path)

    assert not result.graph.has_edge("A::a1", "C::c1")
    assert result.n_core == 1
    assert result.core[0].clusters == {"A", "B", "C"}


def test_a_group_missing_a_cluster_is_not_core_at_full_fraction(params, tmp_path):
    clusters = [
        make_cluster("A", ["a1"], reference=True),
        make_cluster("B", ["b1"]),
        make_cluster("C", ["c1"]),
    ]
    result = run(clusters, hits_from([("A::a1", "B::b1")]), params, tmp_path)

    assert result.required_clusters == 3
    assert result.n_core == 0
    assert len(result.groups) == 1  # the component exists, it is just not core


def test_lowering_core_fraction_admits_it(tmp_path, query_file, gbk_dir):
    clusters = [
        make_cluster("A", ["a1"], reference=True),
        make_cluster("B", ["b1"]),
        make_cluster("C", ["c1"]),
    ]
    params = params_for(tmp_path, query_file, gbk_dir, core_fraction=0.6)
    result = run(clusters, hits_from([("A::a1", "B::b1")]), params, tmp_path)

    assert result.required_clusters == 2
    assert result.n_core == 1


def test_a_chained_component_holding_two_genes_of_one_cluster_is_excluded(params, tmp_path):
    """a1--b1, a2--b2, b2--c1, c1--a1: one component, two A genes. No supermatrix row."""
    clusters = [
        make_cluster("A", ["a1", "a2"], reference=True),
        make_cluster("B", ["b1", "b2"]),
        make_cluster("C", ["c1"]),
    ]
    hits = hits_from(
        [("A::a1", "B::b1"), ("A::a2", "B::b2"), ("B::b2", "C::c1"), ("C::c1", "A::a1")]
    )
    recorded, warn = collect_warnings()
    result = run(clusters, hits, params, tmp_path, warn=warn)

    assert len(result.groups) == 1
    group = result.groups[0]
    assert group.n_clusters == 3
    assert not group.is_single_copy()

    assert result.n_core == 0
    assert [g.id for g in result.paralogous] == [1]
    assert any("two genes of A" in message for _, message, _ in recorded)


def test_single_copy_detects_the_duplicate():
    from corason.models import OrthoGroup, OrthoMember

    gene = Gene(
        id="g", contig="c1", index=0, start=0, end=9, strand=1, product="p", translation="M"
    )
    duplicated = OrthoGroup(
        id=1,
        members=[OrthoMember("A", gene), OrthoMember("A", gene), OrthoMember("B", gene)],
    )
    assert duplicated.n_clusters == 2
    assert not duplicated.is_single_copy()


# ---------------------------------------------------------------------------
# ordering and identity of groups
# ---------------------------------------------------------------------------


def test_groups_are_ordered_by_position_along_the_reference_cluster(params, tmp_path):
    clusters = [
        make_cluster("A", ["a1", "a2", "a3"], reference=True),
        make_cluster("B", ["b1", "b2", "b3"]),
    ]
    # Pair the reference's third gene first, to prove the ordering is genomic, not
    # the order the edges were discovered in.
    hits = hits_from([("A::a3", "B::b3"), ("A::a1", "B::b1"), ("A::a2", "B::b2")])
    result = run(clusters, hits, params, tmp_path)

    reference_genes = [g.gene_for("A").id for g in result.groups]
    assert reference_genes == ["a1", "a2", "a3"]
    assert [g.id for g in result.groups] == [1, 2, 3]


def test_group_ids_are_stable_across_hit_order(params, tmp_path):
    clusters = [
        make_cluster("A", ["a1", "a2"], reference=True),
        make_cluster("B", ["b1", "b2"]),
    ]
    pairs = [("A::a1", "B::b1"), ("A::a2", "B::b2")]
    forward = run(clusters, hits_from(pairs), params, tmp_path)
    backward = run(clusters, hits_from(list(reversed(pairs))), params, tmp_path)

    def signature(result):
        return [(g.id, sorted(m.gene.id for m in g.members)) for g in result.groups]

    assert signature(forward) == signature(backward)


def test_members_are_sorted_by_cluster(params, tmp_path):
    clusters = [
        make_cluster("B", ["b1"]),
        make_cluster("A", ["a1"], reference=True),
        make_cluster("C", ["c1"]),
    ]
    hits = hits_from([("A::a1", "B::b1"), ("B::b1", "C::c1"), ("A::a1", "C::c1")])
    group = run(clusters, hits, params, tmp_path).groups[0]

    assert [m.cluster_id for m in group.members] == ["A", "B", "C"]
    assert group.gene_for("C").id == "c1"
    assert group.gene_for("Z") is None


def test_a_gene_shared_by_two_overlapping_clusters_is_two_members(params, tmp_path):
    """Paralogous anchors in one genome give overlapping windows; `shared` is in both."""
    clusters = [
        make_cluster("A", ["shared"], reference=True),
        make_cluster("B", ["shared"]),
    ]
    result = run(clusters, hits_from([("A::shared", "B::shared")]), params, tmp_path)

    assert result.graph.number_of_nodes() == 2
    assert result.n_core == 1
    assert {m.cluster_id for m in result.core[0].members} == {"A", "B"}


# ---------------------------------------------------------------------------
# what the user is told
# ---------------------------------------------------------------------------


def test_an_empty_core_warns_rather_than_raising(params, tmp_path):
    clusters = [make_cluster("A", ["a1"], reference=True), make_cluster("B", ["b1"])]
    recorded, warn = collect_warnings()
    result = run(clusters, [], params, tmp_path, warn=warn)

    assert result.n_core == 0
    assert result.has_core() is False
    scope, message, remedy = next(w for w in recorded if w[0] == "core")
    assert "present in every cluster" in message
    assert "--core-fraction" in remedy


def test_a_relaxed_fraction_is_named_in_the_warning(tmp_path, query_file, gbk_dir):
    clusters = [make_cluster(c, [f"{c}1"], reference=(c == "A")) for c in "ABCD"]
    params = params_for(tmp_path, query_file, gbk_dir, core_fraction=0.5)
    recorded, warn = collect_warnings()
    run(clusters, [], params, tmp_path, warn=warn)

    message = next(m for s, m, _ in recorded if s == "core")
    assert "the 2 clusters --core-fraction requires" in message


def test_a_healthy_core_warns_about_nothing(params, tmp_path):
    clusters = [make_cluster("A", ["a1", "a2"], reference=True), make_cluster("B", ["b1", "b2"])]
    recorded, warn = collect_warnings()
    result = run(
        clusters, hits_from([("A::a1", "B::b1"), ("A::a2", "B::b2")]), params, tmp_path, warn=warn
    )

    assert result.has_core() is True
    assert recorded == []


def test_warn_is_optional(params, tmp_path):
    clusters = [make_cluster("A", ["a1"], reference=True), make_cluster("B", ["b1"])]
    assert run(clusters, [], params, tmp_path).n_core == 0


def test_fewer_than_two_clusters_is_an_error(params, tmp_path):
    with pytest.raises(OrthoGroupError, match="at least 2 clusters"):
        run([make_cluster("A", ["a1"], reference=True)], [], params, tmp_path)


def test_clusters_without_genes_are_an_error(params, tmp_path):
    empty = [make_cluster("A", ["a1"], reference=True), make_cluster("B", ["b1"])]
    for cluster in empty:
        cluster.genes = []
    with pytest.raises(OrthoGroupError, match="no genes"):
        run(empty, [], params, tmp_path)


# ---------------------------------------------------------------------------
# the search is issued as one all-vs-all at --e_core
# ---------------------------------------------------------------------------


def test_the_search_runs_once_at_e_core(tmp_path, query_file, gbk_dir):
    clusters = [make_cluster("A", ["a1"], reference=True), make_cluster("B", ["b1"])]
    params = params_for(tmp_path, query_file, gbk_dir, e_core=1e-7)
    backend = FakeSearch(responder_for([]))

    build_orthogroups(clusters=clusters, params=params, search=backend, workdir=tmp_path)

    assert len(backend.searches) == 1
    queried, evalue = backend.searches[0]
    assert sorted(queried) == ["A::a1", "B::b1"]
    assert evalue == 1e-7


# ---------------------------------------------------------------------------
# against real BLAST
# ---------------------------------------------------------------------------


@needs_blast
def test_identical_genes_across_clusters_become_one_core_group(tmp_path, query_file, gbk_dir):
    """Three clusters, each holding the same two proteins. Both must be core."""
    proteins = {
        "p1": "MKVLAAGIVGLSTAAQLAHRGHEVTLLEARGRVGGRLHTHRFAGGDVDLGAAWIHGVGGNP",
        "p2": "MSTNPKPQRKTKRNTNRRPQDVKFPGGGQIVGGVYLLPRRGPRLGVRATRKTSERSQPRGR",
    }
    clusters = []
    for name in ("A", "B", "C"):
        cluster = make_cluster(name, ["p1", "p2"], reference=(name == "A"))
        for cluster_gene in cluster.genes:
            cluster_gene.gene.translation = proteins[cluster_gene.gene.id]
        clusters.append(cluster)

    params = params_for(tmp_path, query_file, gbk_dir)
    result = build_orthogroups(
        clusters=clusters, params=params, search=BlastSearch(), workdir=tmp_path
    )

    assert result.n_core == 2
    assert result.has_core() is True
    for group in result.core:
        assert group.clusters == {"A", "B", "C"}
        assert len({m.gene.id for m in group.members}) == 1  # p1 with p1, p2 with p2


@needs_blast
def test_unrelated_proteins_share_no_core(tmp_path, query_file, gbk_dir):
    clusters = [
        make_cluster("A", ["a1"], reference=True),
        make_cluster("B", ["b1"]),
    ]
    clusters[0].genes[0].gene.translation = (
        "MKVLAAGIVGLSTAAQLAHRGHEVTLLEARGRVGGRLHTHRFAGGDVDLGAAWIHGVGGNP"
    )
    clusters[1].genes[0].gene.translation = (
        "MSTNPKPQRKTKRNTNRRPQDVKFPGGGQIVGGVYLLPRRGPRLGVRATRKTSERSQPRGR"
    )

    params = params_for(tmp_path, query_file, gbk_dir)
    result = build_orthogroups(
        clusters=clusters, params=params, search=BlastSearch(), workdir=tmp_path
    )

    assert result.n_core == 0
    assert result.singletons == 2
