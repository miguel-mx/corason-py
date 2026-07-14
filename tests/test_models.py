"""Neighborhood slicing — the operation the Perl expressed as peg arithmetic."""

from __future__ import annotations

import pytest

from corason.models import Contig, Gene, Genome


def make_contig(n: int, contig_id: str = "c1") -> Contig:
    genes = [
        Gene(
            id=f"g{i}",
            contig=contig_id,
            index=i,
            start=i * 100,
            end=i * 100 + 90,
            strand=1 if i % 2 == 0 else -1,
            product=f"product {i}",
            translation="M" * 20,
        )
        for i in range(n)
    ]
    return Contig(id=contig_id, genes=genes, length=n * 100)


class TestNeighborhood:
    def test_symmetric_window_has_2r_plus_1_genes(self):
        """The Perl drew 2r genes (r upstream, r-1 downstream). A window is 2r+1."""
        contig = make_contig(100)
        genes, truncated = contig.neighborhood(index=50, radius=10)

        assert len(genes) == 21
        assert not truncated
        assert [g.index for g in genes] == list(range(40, 61))

    def test_window_is_centered_on_the_gene(self):
        contig = make_contig(100)
        genes, _ = contig.neighborhood(index=50, radius=10)

        upstream = [g for g in genes if g.index < 50]
        downstream = [g for g in genes if g.index > 50]
        assert len(upstream) == len(downstream) == 10

    def test_clamps_at_contig_start(self):
        contig = make_contig(100)
        genes, truncated = contig.neighborhood(index=3, radius=10)

        assert truncated
        assert [g.index for g in genes] == list(range(0, 14))

    def test_clamps_at_contig_end(self):
        contig = make_contig(20)
        genes, truncated = contig.neighborhood(index=17, radius=10)

        assert truncated
        assert [g.index for g in genes] == list(range(7, 20))

    def test_contig_smaller_than_window_returns_everything(self):
        contig = make_contig(3)
        genes, truncated = contig.neighborhood(index=1, radius=10)

        assert truncated
        assert len(genes) == 3

    def test_radius_zero_returns_only_the_gene(self):
        contig = make_contig(10)
        genes, truncated = contig.neighborhood(index=5, radius=0)

        assert not truncated
        assert [g.index for g in genes] == [5]

    def test_exactly_fitting_window_is_not_truncated(self):
        contig = make_contig(21)
        genes, truncated = contig.neighborhood(index=10, radius=10)

        assert not truncated
        assert len(genes) == 21


class TestGene:
    def test_length_spans_the_extent(self):
        gene = Gene("g", "c", 0, 100, 250, 1, "p", "M")
        assert gene.length == 150

    def test_strand_symbol(self):
        assert Gene("g", "c", 0, 0, 9, 1, "p", "M").strand_symbol == "+"
        assert Gene("g", "c", 0, 0, 9, -1, "p", "M").strand_symbol == "-"


class TestGenomeMatching:
    @pytest.fixture
    def genome(self) -> Genome:
        return Genome(
            id="501926",
            name="Streptomyces sp. H021",
            contigs={"c1": make_contig(5, "c1")},
            accessions=["LGDR01000273.1"],
        )

    @pytest.mark.parametrize(
        "token",
        [
            "501926",                 # filename stem
            "LGDR01000273.1",         # accession
            "Streptomyces sp. H021",  # organism name
            "streptomyces sp. h021",  # case-insensitive
            "  501926  ",             # surrounding whitespace
        ],
    )
    def test_matches_any_of_its_names(self, genome, token):
        """--reference accepts a stem, accession, or organism name interchangeably."""
        assert genome.matches(token)

    @pytest.mark.parametrize("token", ["501861", "Streptomyces", "LGDR01", ""])
    def test_rejects_non_names(self, genome, token):
        assert not genome.matches(token)

    def test_neighborhood_of_dispatches_to_the_genes_own_contig(self, genome):
        gene = genome.contigs["c1"].genes[2]
        genes, truncated = genome.neighborhood_of(gene, radius=1)
        assert [g.index for g in genes] == [1, 2, 3]
        assert not truncated

    def test_n_genes_counts_across_contigs(self):
        genome = Genome(
            id="g",
            name="n",
            contigs={"c1": make_contig(4, "c1"), "c2": make_contig(6, "c2")},
        )
        assert genome.n_genes == 10
        assert len(list(genome.genes())) == 10
