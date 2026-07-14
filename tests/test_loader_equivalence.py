"""The two loaders must agree.

The fixture describes the same three genomes twice, as GenBank and as RAST tables.
Everything downstream of the loaders consumes only ``Gene`` and ``Contig``, so if
these agree, the pipeline cannot tell which format it was given -- which is the
whole basis for treating RAST as a legacy mode rather than a parallel code path.

Contig *identifiers* are exempt: GenBank names a contig by accession
(``LGDR01000273.1``) while RAST carries the original FASTA header
(``gi|925499314|gb|LGDR01000273.1|``). What must match is the *partitioning* of
genes into contigs, not the labels.
"""

from __future__ import annotations

import pytest

from conftest import FIXTURE, QUERY_GENE_ID
from corason.io import load_genbank, load_names, load_rast

GENOME_IDS = sorted(FIXTURE)


@pytest.fixture(scope="module")
def pairs(gbk_dir, rast_dir, names_file):
    """{genome_id: (genbank_genome, rast_genome)} for the whole fixture."""
    names = load_names(names_file)
    return {
        gid: (
            load_genbank(gbk_dir / f"{gid}.gbk", name=names[gid]),
            load_rast(rast_dir / f"{gid}.txt", name=names[gid]),
        )
        for gid in GENOME_IDS
    }


def gene_tuple(gene):
    """Every gene field the pipeline reads, except the contig label."""
    return (
        gene.id,
        gene.index,
        gene.start,
        gene.end,
        gene.strand,
        gene.product,
        gene.translation,
        gene.is_compound,
    )


@pytest.mark.parametrize("gid", GENOME_IDS)
class TestEquivalence:
    def test_same_gene_count(self, pairs, gid):
        gbk, rast = pairs[gid]
        assert gbk.n_genes == rast.n_genes == FIXTURE[gid]["n_cds"]

    def test_same_contig_partitioning(self, pairs, gid):
        gbk, rast = pairs[gid]
        gbk_sizes = sorted(len(c.genes) for c in gbk.contigs.values())
        rast_sizes = sorted(len(c.genes) for c in rast.contigs.values())

        assert gbk_sizes == rast_sizes

    def test_every_gene_field_matches(self, pairs, gid):
        gbk, rast = pairs[gid]
        assert [gene_tuple(g) for g in gbk.genes()] == [gene_tuple(g) for g in rast.genes()]

    def test_same_organism_name(self, pairs, gid):
        gbk, rast = pairs[gid]
        assert gbk.name == rast.name

    def test_neighborhoods_agree(self, pairs, gid):
        """The operation every downstream stage depends on."""
        gbk, rast = pairs[gid]
        index = FIXTURE[gid]["hit_index"]

        gbk_gene = list(gbk.genes())[index]
        rast_gene = list(rast.genes())[index]

        gbk_hood, gbk_trunc = gbk.neighborhood_of(gbk_gene, radius=10)
        rast_hood, rast_trunc = rast.neighborhood_of(rast_gene, radius=10)

        assert [g.id for g in gbk_hood] == [g.id for g in rast_hood]
        assert gbk_trunc == rast_trunc


class TestFixtureShape:
    """The fixture deliberately covers the three neighborhood regimes."""

    def test_full_symmetric_window(self, pairs):
        gbk, _ = pairs["501890"]
        gene = list(gbk.genes())[FIXTURE["501890"]["hit_index"]]
        hood, truncated = gbk.neighborhood_of(gene, radius=10)

        assert not truncated
        assert len(hood) == 21

    def test_truncated_at_contig_start(self, pairs):
        gbk, _ = pairs["501926"]
        gene = list(gbk.genes())[FIXTURE["501926"]["hit_index"]]
        hood, truncated = gbk.neighborhood_of(gene, radius=10)

        assert truncated
        assert len(hood) == 16  # 5 upstream + the gene + 10 downstream

    def test_contig_shorter_than_the_window(self, pairs):
        gbk, _ = pairs["501861"]
        gene = list(gbk.genes())[FIXTURE["501861"]["hit_index"]]
        hood, truncated = gbk.neighborhood_of(gene, radius=10)

        assert truncated
        assert len(hood) == 3

    def test_the_query_gene_survives_both_loaders(self, pairs):
        gbk, rast = pairs["501926"]
        query_file_seq = (
            "MSLEVRPATADLWDDVRRVLQPKKSAHTCWCMAWRLTTGDYGRMTAEERGEHLRTLTEKADPPPGVLGFLDGEVAGWCNVAPRR"
            "QLDRLTSSKTITPVDDVPVWSVTCFVVRKEFRGKGVASGLLEGAVEHARANGAPAVEGYPVDPEGGRVNPTLAYVGTMDMFERA"
            "GFRRIQRTEAKSDKRHRWIVRRDLV"
        )
        for genome in (gbk, rast):
            gene = genome.find_gene(QUERY_GENE_ID)
            assert gene is not None
            assert gene.translation == query_file_seq
