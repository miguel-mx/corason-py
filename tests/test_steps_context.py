"""Stage 1: homolog search, neighborhood extraction, gene-family assignment.

Most of this stage is bookkeeping around a similarity search, so it is driven with a
scripted :class:`FakeSearch` rather than BLAST. The handful of tests that exercise the
real backend are marked ``needs_blast`` and run against the three-genome fixture.
"""

from __future__ import annotations

import shutil
from pathlib import Path

import pytest

from corason.backends import Database, Hit, SearchBackend, Sequence
from corason.config import RunParams
from corason.external import ToolInfo
from corason.models import Contig, Gene, Genome
from corason.steps.context import ContextError, build_context, gene_key, load_query

needs_blast = pytest.mark.skipif(
    not (shutil.which("blastp") and shutil.which("makeblastdb")),
    reason="BLAST+ not on PATH",
)

QUERY = Sequence("Q", "MKVLA")


# ---------------------------------------------------------------------------
# A search backend whose answers the test writes
# ---------------------------------------------------------------------------


class FakeSearch:
    """Returns scripted hits. ``responder(queries, evalue) -> list[Hit]``."""

    name = "fake"

    def __init__(self, responder) -> None:
        self.responder = responder
        self.searches: list[tuple[list[str], float]] = []

    def info(self) -> ToolInfo:
        return ToolInfo("fake", "0", "in-process")

    def make_db(self, sequences, prefix: Path) -> Database:
        ids = {s.id: s.id for s in sequences}
        return Database(path=prefix, backend=self.name, ids=ids)

    def search(self, queries, db, *, evalue, min_bitscore=0.0, threads=1, max_targets=None):
        queries = list(queries)
        self.searches.append(([q.id for q in queries], evalue))
        hits = self.responder(queries, evalue)
        return [h for h in hits if h.bitscore >= min_bitscore]


def test_fake_search_satisfies_the_protocol():
    assert isinstance(FakeSearch(lambda q, e: []), SearchBackend)


# ---------------------------------------------------------------------------
# Synthetic genomes: one contig, n genes, all distinguishable
# ---------------------------------------------------------------------------


def make_genome(genome_id: str, n_genes: int, *, name: str | None = None, contig: str = "c1") -> Genome:
    genes = [
        Gene(
            id=f"{genome_id}_g{i}",
            contig=contig,
            index=i,
            start=i * 100,
            end=i * 100 + 90,
            strand=1,
            product=f"product {i}",
            translation="M" + "A" * (i + 1),
        )
        for i in range(n_genes)
    ]
    return Genome(
        id=genome_id,
        name=name or f"Organism {genome_id}",
        contigs={contig: Contig(id=contig, genes=genes)},
    )


def hit(query: str, subject: str, *, identity=90.0, evalue=1e-40, bitscore=200.0) -> Hit:
    return Hit(query=query, subject=subject, identity=identity, evalue=evalue, bitscore=bitscore)


def params_for(tmp_path: Path, query_file: Path, gbk_dir: Path, **kw) -> RunParams:
    base = {
        "query": query_file,
        "genomes": [gbk_dir],
        "reference": "ref",
        "out": tmp_path / "out",
    }
    base.update(kw)
    return RunParams(**base)


def run_context(genomes, reference, responder, params, tmp_path, warn=None):
    return build_context(
        query=QUERY,
        genomes=genomes,
        reference=reference,
        params=params,
        search=FakeSearch(responder),
        workdir=tmp_path,
        warn=warn,
    )


@pytest.fixture
def three_genomes():
    """`ref` and `other` have 11 genes; `small` has 3. All genes are homologous by index."""
    return [make_genome("ref", 11), make_genome("other", 11), make_genome("small", 3)]


def by_index_responder(anchor_index: int = 5, radius_genes=(0,)):
    """Answers as though gene *i* of every genome is homologous to gene *i* of `ref`."""

    def responder(queries, evalue):
        hits = []
        for q in queries:
            if q.id == "Q":
                # the query matches gene `anchor_index` of each genome
                for genome_id in ("ref", "other", "small"):
                    n = 3 if genome_id == "small" else 11
                    idx = min(anchor_index, n - 1)
                    hits.append(hit("Q", gene_key(genome_id, f"{genome_id}_g{idx}")))
            else:
                # family query `f` corresponds to ref gene index (f - 1) + window offset
                pass
        return hits

    return responder


class TestFamilyAssignment:
    def build(self, tmp_path, query_file, gbk_dir, radius=2):
        """`ref` genes 3..7 form the reference cluster (anchor at index 5, radius 2).

        Family f (1-based) is ref gene index 3 + (f-1). Every genome's gene at the same
        index is homologous to it.
        """
        genomes = [make_genome("ref", 11), make_genome("other", 11)]
        reference = genomes[0]
        ref_gene_index = {f: 3 + (f - 1) for f in range(1, 6)}

        def responder(queries, evalue):
            hits = []
            for q in queries:
                if q.id == "Q":
                    for gid in ("ref", "other"):
                        hits.append(hit("Q", gene_key(gid, f"{gid}_g5")))
                else:
                    f = int(q.id)
                    idx = ref_gene_index[f]
                    for gid in ("ref", "other"):
                        hits.append(hit(q.id, gene_key(gid, f"{gid}_g{idx}"), identity=80.0 + f))
            return hits

        params = params_for(tmp_path, query_file, gbk_dir, radius=radius)
        return run_context(genomes, reference, responder, params, tmp_path)

    def test_family_ids_are_positions_along_the_reference_cluster(self, tmp_path, query_file, gbk_dir):
        result = self.build(tmp_path, query_file, gbk_dir)
        assert sorted(result.families) == [1, 2, 3, 4, 5]
        assert result.families[1].reference_gene_id == "ref_g3"
        assert result.families[5].reference_gene_id == "ref_g7"

    def test_family_ids_are_stable_across_runs(self, tmp_path, query_file, gbk_dir):
        """The Perl numbered families by Perl hash order, reshuffling them every run."""
        first = self.build(tmp_path, query_file, gbk_dir)
        second = self.build(tmp_path, query_file, gbk_dir)
        assert {f: fam.reference_gene_id for f, fam in first.families.items()} == {
            f: fam.reference_gene_id for f, fam in second.families.items()
        }

    def test_families_carry_the_reference_gene_product(self, tmp_path, query_file, gbk_dir):
        result = self.build(tmp_path, query_file, gbk_dir)
        assert result.families[1].product == "product 3"

    def test_the_anchor_belongs_to_the_family_of_the_reference_anchor(self, tmp_path, query_file, gbk_dir):
        result = self.build(tmp_path, query_file, gbk_dir)
        # anchor is ref gene 5; the reference cluster spans 3..7, so 5 is family 3.
        for cluster in result.clusters:
            assert cluster.anchor.family == 3

    def test_reference_cluster_is_flagged_exactly_once(self, tmp_path, query_file, gbk_dir):
        result = self.build(tmp_path, query_file, gbk_dir)
        assert [c.is_reference for c in result.clusters].count(True) == 1
        assert result.reference_cluster.genome_id == "ref"

    def test_window_is_symmetric_and_centered_on_the_anchor(self, tmp_path, query_file, gbk_dir):
        """The Perl drew [peg-r, peg+r-1] but colored [peg-r, peg+r]."""
        result = self.build(tmp_path, query_file, gbk_dir, radius=2)
        cluster = result.reference_cluster
        assert len(cluster) == 5
        ids = [cg.gene.id for cg in cluster.genes]
        assert ids == ["ref_g3", "ref_g4", "ref_g5", "ref_g6", "ref_g7"]
        assert cluster.anchor.gene.id == "ref_g5"
        # every drawn gene has a family; none is colored-but-not-drawn
        assert all(cg.family is not None for cg in cluster.genes)


class TestNoHomologSentinel:
    def test_a_gene_with_no_homolog_gets_family_none_not_zero(self, tmp_path, query_file, gbk_dir):
        genomes = [make_genome("ref", 11), make_genome("other", 11)]

        def responder(queries, evalue):
            hits = []
            for q in queries:
                if q.id == "Q":
                    hits += [hit("Q", gene_key(g, f"{g}_g5")) for g in ("ref", "other")]
                elif q.id == "1":  # only family 1 finds anything
                    hits.append(hit("1", gene_key("ref", "ref_g4")))
                    hits.append(hit("1", gene_key("other", "other_g4")))
            return hits

        params = params_for(tmp_path, query_file, gbk_dir, radius=1)
        result = run_context(genomes, genomes[0], responder, params, tmp_path)

        other = next(c for c in result.clusters if c.genome_id == "other")
        families = [cg.family for cg in other.genes]
        assert families == [1, None, None]
        assert all(cg.identity == 0.0 for cg in other.genes if cg.family is None)

    def test_shared_families_ignores_none_and_the_anchor_family(self, tmp_path, query_file, gbk_dir):
        """`ReadingInputs.pl` counted the 0 sentinel and the anchor toward its threshold."""
        genomes = [make_genome("ref", 11), make_genome("other", 11)]

        def responder(queries, evalue):
            hits = []
            for q in queries:
                if q.id == "Q":
                    hits += [hit("Q", gene_key(g, f"{g}_g5")) for g in ("ref", "other")]
                else:
                    f = int(q.id)
                    idx = 4 + (f - 1)
                    hits.append(hit(q.id, gene_key("ref", f"ref_g{idx}")))
                    if f in (1, 2):  # `other` shares only families 1 and 2
                        hits.append(hit(q.id, gene_key("other", f"other_g{idx}")))
            return hits

        params = params_for(tmp_path, query_file, gbk_dir, radius=1)
        result = run_context(genomes, genomes[0], responder, params, tmp_path)

        other = next(c for c in result.clusters if c.genome_id == "other")
        assert other.anchor.family == 2  # ref gene 5 is the middle of the 4..6 window
        assert other.families() == {1, 2}
        assert other.shared_families() == {1}


class TestFamilyTies:
    def test_highest_identity_wins(self, tmp_path, query_file, gbk_dir):
        genomes = [make_genome("ref", 11), make_genome("other", 11)]

        def responder(queries, evalue):
            hits = []
            for q in queries:
                if q.id == "Q":
                    hits += [hit("Q", gene_key(g, f"{g}_g5")) for g in ("ref", "other")]
                else:
                    f = int(q.id)
                    hits.append(hit(q.id, gene_key("ref", f"ref_g{4 + f - 1}")))
                    # other_g5 is hit by every family; family 3 fits best
                    hits.append(
                        hit(q.id, gene_key("other", "other_g5"), identity=99.0 if f == 3 else 40.0)
                    )
            return hits

        params = params_for(tmp_path, query_file, gbk_dir, radius=1)
        result = run_context(genomes, genomes[0], responder, params, tmp_path)
        other = next(c for c in result.clusters if c.genome_id == "other")
        assigned = next(cg for cg in other.genes if cg.gene.id == "other_g5")
        assert assigned.family == 3
        assert assigned.identity == 99.0

    def test_equal_identity_resolves_to_the_lower_family_id(self, tmp_path, query_file, gbk_dir):
        """Otherwise the assignment would depend on the order BLAST happened to report."""
        genomes = [make_genome("ref", 11), make_genome("other", 11)]

        def responder(queries, evalue):
            hits = []
            for q in queries:
                if q.id == "Q":
                    hits += [hit("Q", gene_key(g, f"{g}_g5")) for g in ("ref", "other")]
                else:
                    f = int(q.id)
                    hits.append(hit(q.id, gene_key("ref", f"ref_g{4 + f - 1}")))
                    hits.append(hit(q.id, gene_key("other", "other_g5"), identity=70.0))
            # report families in descending order, to make order-dependence visible
            return list(reversed(hits))

        params = params_for(tmp_path, query_file, gbk_dir, radius=1)
        result = run_context(genomes, genomes[0], responder, params, tmp_path)
        other = next(c for c in result.clusters if c.genome_id == "other")
        assigned = next(cg for cg in other.genes if cg.gene.id == "other_g5")
        assert assigned.family == 1


class TestAnchorSelection:
    def test_anchors_are_ranked_by_bitscore_not_identity(self, tmp_path, query_file, gbk_dir):
        """A short 100%-identity hit must not outrank a full-length homolog at 40%."""
        genomes = [make_genome("ref", 11)]

        def responder(queries, evalue):
            if queries[0].id == "Q":
                return [
                    hit("Q", gene_key("ref", "ref_g2"), identity=100.0, bitscore=50.0),
                    hit("Q", gene_key("ref", "ref_g5"), identity=40.0, bitscore=400.0),
                ]
            return []

        params = params_for(tmp_path, query_file, gbk_dir, radius=1)
        result = run_context(genomes, genomes[0], responder, params, tmp_path)
        assert result.reference_cluster.anchor_id == "ref_g5"

    def test_every_hit_anchors_its_own_cluster(self, tmp_path, query_file, gbk_dir):
        """The Perl called ContextArray() once per hit, not once per organism."""
        genomes = [make_genome("ref", 11)]

        def responder(queries, evalue):
            if queries[0].id == "Q":
                return [
                    hit("Q", gene_key("ref", "ref_g2"), bitscore=300.0),
                    hit("Q", gene_key("ref", "ref_g8"), bitscore=400.0),
                ]
            return []

        params = params_for(tmp_path, query_file, gbk_dir, radius=1)
        result = run_context(genomes, genomes[0], responder, params, tmp_path)
        assert result.n_hits == 2
        assert result.genomes_hit == 1
        assert {c.anchor_id for c in result.clusters} == {"ref_g2", "ref_g8"}

    def test_paralogous_clusters_get_distinguishable_labels(self, tmp_path, query_file, gbk_dir):
        genomes = [make_genome("ref", 11, name="Streptomyces sp. H021")]

        def responder(queries, evalue):
            if queries[0].id == "Q":
                return [
                    hit("Q", gene_key("ref", "ref_g2"), bitscore=300.0),
                    hit("Q", gene_key("ref", "ref_g8"), bitscore=400.0),
                ]
            return []

        params = params_for(tmp_path, query_file, gbk_dir, radius=1)
        result = run_context(genomes, genomes[0], responder, params, tmp_path)
        labels = sorted(c.label for c in result.clusters)
        assert labels == ["Streptomyces sp. H021 [ref_g2]", "Streptomyces sp. H021 [ref_g8]"]
        assert len(set(labels)) == 2

    def test_a_single_cluster_per_genome_keeps_the_bare_organism_name(self, tmp_path, query_file, gbk_dir):
        genomes = [make_genome("ref", 11, name="Streptomyces sp. H021")]

        def responder(queries, evalue):
            return [hit("Q", gene_key("ref", "ref_g5"))] if queries[0].id == "Q" else []

        params = params_for(tmp_path, query_file, gbk_dir, radius=1)
        result = run_context(genomes, genomes[0], responder, params, tmp_path)
        assert result.clusters[0].label == "Streptomyces sp. H021"

    def test_multiple_hsps_on_one_subject_collapse_to_one_cluster(self, tmp_path, query_file, gbk_dir):
        """outfmt 6 reports one line per HSP; those are one homolog, not several."""
        genomes = [make_genome("ref", 11)]

        def responder(queries, evalue):
            if queries[0].id == "Q":
                return [
                    hit("Q", gene_key("ref", "ref_g5"), bitscore=120.0, identity=55.0),
                    hit("Q", gene_key("ref", "ref_g5"), bitscore=310.0, identity=88.0),
                    hit("Q", gene_key("ref", "ref_g5"), bitscore=90.0, identity=44.0),
                ]
            return []

        params = params_for(tmp_path, query_file, gbk_dir, radius=1)
        result = run_context(genomes, genomes[0], responder, params, tmp_path)
        assert result.n_hits == 1
        assert result.clusters[0].query_bitscore == 310.0
        assert result.clusters[0].query_identity == 88.0

    def test_clusters_are_ordered_deterministically(self, tmp_path, query_file, gbk_dir, three_genomes):
        params = params_for(tmp_path, query_file, gbk_dir, radius=2)
        result = run_context(
            three_genomes, three_genomes[0], by_index_responder(), params, tmp_path
        )
        assert [c.genome_id for c in result.clusters] == ["other", "ref", "small"]


class TestTruncation:
    def test_a_short_contig_clamps_and_says_so(self, tmp_path, query_file, gbk_dir, three_genomes):
        warnings = []
        params = params_for(tmp_path, query_file, gbk_dir, radius=5)
        result = run_context(
            three_genomes,
            three_genomes[0],
            by_index_responder(),
            params,
            tmp_path,
            warn=lambda s, m, r="": warnings.append((s, m, r)),
        )
        small = next(c for c in result.clusters if c.genome_id == "small")
        assert small.truncated
        assert len(small) == 3

        # One scope can raise several warnings, so collect rather than overwrite.
        messages = [m for scope, m, _ in warnings if scope == "Organism small"]
        truncation = next(m for m in messages if "truncated" in m)
        assert "holds 3 CDS" in truncation
        assert "wanted 11" in truncation

    def test_a_truncated_reference_cluster_warns_once_with_a_remedy(
        self, tmp_path, query_file, gbk_dir
    ):
        genomes = [make_genome("ref", 4)]

        def responder(queries, evalue):
            return [hit("Q", gene_key("ref", "ref_g1"))] if queries[0].id == "Q" else []

        warnings = []
        params = params_for(tmp_path, query_file, gbk_dir, radius=5)
        run_context(
            genomes,
            genomes[0],
            responder,
            params,
            tmp_path,
            warn=lambda s, m, r="": warnings.append((s, m, r)),
        )
        truncation = [w for w in warnings if "truncated" in w[1]]
        assert len(truncation) == 1
        _, message, remedy = truncation[0]

        # What happened lives in the message, what to do about it in the remedy.
        assert "defines the gene families" in message
        assert remedy

    def test_the_reference_remedy_does_not_suggest_shrinking_the_window(
        self, tmp_path, query_file, gbk_dir
    ):
        """A truncated reference defines fewer families; a smaller one defines fewer still.

        The genes are past the end of the contig, so no radius reaches them. Advising a
        lower --radius silences the warning by worsening exactly what it warns about.
        """
        genomes = [make_genome("ref", 4)]

        def responder(queries, evalue):
            return [hit("Q", gene_key("ref", "ref_g1"))] if queries[0].id == "Q" else []

        warnings = []
        params = params_for(tmp_path, query_file, gbk_dir, radius=5)
        run_context(
            genomes,
            genomes[0],
            responder,
            params,
            tmp_path,
            warn=lambda s, m, r="": warnings.append((s, m, r)),
        )
        remedy = next(w[2] for w in warnings if "truncated" in w[1])
        assert "lower --radius" not in remedy
        assert "lower --cluster_radio" not in remedy
        assert "no --radius recovers genes past a contig edge" in remedy
        assert "-s" in remedy  # the reference genome is the thing worth changing

    def test_an_untruncated_window_is_not_flagged(self, tmp_path, query_file, gbk_dir):
        genomes = [make_genome("ref", 11)]

        def responder(queries, evalue):
            return [hit("Q", gene_key("ref", "ref_g5"))] if queries[0].id == "Q" else []

        params = params_for(tmp_path, query_file, gbk_dir, radius=2)
        result = run_context(genomes, genomes[0], responder, params, tmp_path)
        assert not result.clusters[0].truncated
        assert len(result.clusters[0]) == 5


class TestWarningsAndErrors:
    def test_a_genome_with_no_hit_is_reported(self, tmp_path, query_file, gbk_dir):
        genomes = [make_genome("ref", 11), make_genome("silent", 11, name="Quiet organism")]

        def responder(queries, evalue):
            return [hit("Q", gene_key("ref", "ref_g5"))] if queries[0].id == "Q" else []

        warnings = []
        params = params_for(tmp_path, query_file, gbk_dir, radius=1)
        run_context(
            genomes,
            genomes[0],
            responder,
            params,
            tmp_path,
            warn=lambda s, m, r="": warnings.append((s, m, r)),
        )
        assert any(s == "Quiet organism" and "no homolog" in m for s, m, _ in warnings)

    def test_no_hits_anywhere_is_an_error_naming_the_threshold(self, tmp_path, query_file, gbk_dir):
        genomes = [make_genome("ref", 11)]
        params = params_for(tmp_path, query_file, gbk_dir)
        with pytest.raises(ContextError, match="no homolog at e <="):
            run_context(genomes, genomes[0], lambda q, e: [], params, tmp_path)

    def test_no_hit_in_the_reference_genome_is_an_error(self, tmp_path, query_file, gbk_dir):
        genomes = [make_genome("ref", 11), make_genome("other", 11)]

        def responder(queries, evalue):
            return [hit("Q", gene_key("other", "other_g5"))] if queries[0].id == "Q" else []

        params = params_for(tmp_path, query_file, gbk_dir)
        with pytest.raises(ContextError, match="no homolog in the reference genome"):
            run_context(genomes, genomes[0], responder, params, tmp_path)

    def test_an_anchor_matching_no_reference_family_warns(self, tmp_path, query_file, gbk_dir):
        """Possible when --e_cluster is stricter than --e_value."""
        genomes = [make_genome("ref", 11), make_genome("other", 11)]

        def responder(queries, evalue):
            if queries[0].id == "Q":
                return [hit("Q", gene_key(g, f"{g}_g5")) for g in ("ref", "other")]
            # the reference genes match only within `ref`, never in `other`
            return [hit(q.id, gene_key("ref", f"ref_g{4 + int(q.id) - 1}")) for q in queries]

        warnings = []
        params = params_for(tmp_path, query_file, gbk_dir, radius=1)
        run_context(
            genomes,
            genomes[0],
            responder,
            params,
            tmp_path,
            warn=lambda s, m, r="": warnings.append((s, m, r)),
        )
        assert any("matches no gene of the reference cluster" in m for _, m, _ in warnings)

    def test_duplicate_gene_ids_within_a_genome_are_rejected(self, tmp_path, query_file, gbk_dir):
        genome = make_genome("ref", 2)
        genome.contigs["c1"].genes[1].id = "ref_g0"
        params = params_for(tmp_path, query_file, gbk_dir)
        with pytest.raises(ContextError, match="duplicate gene identifier"):
            run_context([genome], genome, lambda q, e: [], params, tmp_path)

    def test_identical_gene_ids_in_different_genomes_are_fine(self, tmp_path, query_file, gbk_dir):
        """Two GenBank files both numbering their CDS cds_1 is normal."""
        a = make_genome("a", 3)
        b = make_genome("b", 3)
        for gene in b.contigs["c1"].genes:
            gene.id = gene.id.replace("b_", "a_")

        def responder(queries, evalue):
            return [hit("Q", gene_key("a", "a_g1"))] if queries[0].id == "Q" else []

        params = params_for(tmp_path, query_file, gbk_dir, radius=1)
        result = run_context([a, b], a, responder, params, tmp_path)
        assert result.n_hits == 1


class TestSearchThresholds:
    def test_the_query_search_uses_evalue_and_the_family_search_uses_e_cluster(
        self, tmp_path, query_file, gbk_dir
    ):
        genomes = [make_genome("ref", 11)]
        search = FakeSearch(
            lambda queries, e: [hit("Q", gene_key("ref", "ref_g5"))] if queries[0].id == "Q" else []
        )
        params = params_for(tmp_path, query_file, gbk_dir, radius=1, evalue=1e-15, e_cluster=1e-3)
        build_context(
            query=QUERY,
            genomes=genomes,
            reference=genomes[0],
            params=params,
            search=search,
            workdir=tmp_path,
        )
        (_, query_evalue), (family_ids, family_evalue) = search.searches
        assert query_evalue == 1e-15
        assert family_evalue == 1e-3
        assert family_ids == ["1", "2", "3"]

    def test_min_bitscore_filters_anchors(self, tmp_path, query_file, gbk_dir):
        genomes = [make_genome("ref", 11)]

        def responder(queries, evalue):
            if queries[0].id == "Q":
                return [
                    hit("Q", gene_key("ref", "ref_g2"), bitscore=30.0),
                    hit("Q", gene_key("ref", "ref_g5"), bitscore=400.0),
                ]
            return []

        params = params_for(tmp_path, query_file, gbk_dir, radius=1, min_bitscore=100.0)
        result = run_context(genomes, genomes[0], responder, params, tmp_path)
        assert {c.anchor_id for c in result.clusters} == {"ref_g5"}


class TestLoadQuery:
    def test_reads_the_single_record(self, query_file):
        record = load_query(query_file)
        assert record.id
        assert record.seq

    def test_empty_file_is_an_error(self, tmp_path):
        empty = tmp_path / "empty.faa"
        empty.write_text("")
        with pytest.raises(ContextError, match="no FASTA records"):
            load_query(empty)

    def test_a_header_with_no_sequence_is_an_error(self, tmp_path):
        path = tmp_path / "headerless.faa"
        path.write_text(">only_a_header\n")
        with pytest.raises(ContextError, match="has no sequence"):
            load_query(path)

    def test_extra_records_warn_and_the_first_is_used(self, tmp_path):
        path = tmp_path / "two.faa"
        path.write_text(">first\nMKV\n>second\nAAA\n")
        warnings = []
        record = load_query(path, warn=lambda s, m, r="": warnings.append((s, m, r)))
        assert record.id == "first"
        assert warnings and "2 records" in warnings[0][1]


# ---------------------------------------------------------------------------
# The real thing, on the three-genome fixture
# ---------------------------------------------------------------------------


@pytest.fixture(scope="module")
def result(tmp_path_factory):
    """Stage 1 over the three-genome fixture, with the real BLAST+ backend."""
    from corason.backends import BlastSearch
    from corason.io import load_genomes, resolve_reference

    data = Path(__file__).parent / "data"
    tmp = tmp_path_factory.mktemp("context")
    genomes = load_genomes([data / "genomes_gbk"])
    reference = resolve_reference(genomes, "501926")
    params = RunParams(
        query=data / "query.faa",
        genomes=[data / "genomes_gbk"],
        reference="501926",
        out=tmp / "out",
    )
    return build_context(
        query=load_query(data / "query.faa"),
        genomes=genomes,
        reference=reference,
        params=params,
        search=BlastSearch(),
        workdir=tmp,
    )


@needs_blast
class TestAgainstBlast:
    def test_finds_one_cluster_in_each_fixture_genome(self, result):
        assert result.n_hits == 3
        assert result.genomes_hit == 3

    def test_the_reference_anchor_is_the_known_query_gene(self, result):
        from conftest import QUERY_GENE_ID

        assert result.reference_cluster.anchor_id == QUERY_GENE_ID
        assert result.reference_cluster.query_identity == pytest.approx(100.0)

    def test_the_reference_cluster_is_left_truncated_as_the_fixture_intends(self, result):
        # 501926's homolog sits at index 5 of a 36-CDS contig; radius 10 clamps at 0.
        assert result.reference_cluster.truncated
        assert len(result.reference_cluster) == 16

    def test_every_family_id_indexes_a_reference_gene(self, result):
        assert sorted(result.families) == list(range(1, len(result.reference_cluster) + 1))
        reference_ids = [cg.gene.id for cg in result.reference_cluster.genes]
        for family_id, family in result.families.items():
            assert family.reference_gene_id == reference_ids[family_id - 1]

    def test_every_anchor_shares_the_reference_anchors_family(self, result):
        anchor_families = {c.anchor.family for c in result.clusters}
        assert anchor_families == {result.reference_cluster.anchor.family}

    def test_the_three_cds_contig_yields_a_truncated_cluster(self, result):
        small = next(c for c in result.clusters if c.genome_id == "501861")
        assert small.truncated
        assert len(small) == 3

    def test_no_gene_is_assigned_a_family_outside_the_reference_cluster(self, result):
        valid = set(result.families)
        for cluster in result.clusters:
            for cg in cluster.genes:
                assert cg.family is None or cg.family in valid
