"""Legacy RAST loader."""

from __future__ import annotations

import logging

import pytest

from conftest import QUERY_GENE_ID
from corason.io import load_names, load_rast
from corason.io.rast import is_rast_genome

HEADER = (
    "contig_id\tfeature_id\ttype\tlocation\tstart\tstop\tstrand\tfunction\t"
    "aliases\tfigfam\tevidence_codes\tnucleotide_sequence\taa_sequence"
)


def row(feature_id, start, stop, strand, *, type_="peg", aa="MKGF", contig="c1", func="p"):
    return "\t".join(
        [contig, feature_id, type_, "loc", str(start), str(stop), strand, func,
         "", "", "", "atg", aa]
    )


def write_rast(tmp_path, *rows, stem="g"):
    (tmp_path / f"{stem}.faa").write_text(">x\nMKGF\n")
    path = tmp_path / f"{stem}.txt"
    path.write_text("\n".join([HEADER, *rows]) + "\n")
    return path


class TestCoordinates:
    def test_converts_1_based_inclusive_to_0_based_half_open(self, tmp_path):
        path = write_rast(tmp_path, row("fig|1.peg.1", 1464, 2123, "+"))
        gene = next(load_rast(path).genes())

        assert (gene.start, gene.end) == (1463, 2123)
        assert gene.length == 660

    def test_normalizes_reversed_coordinates_on_the_minus_strand(self, tmp_path):
        """RAST writes start > stop for minus-strand genes."""
        path = write_rast(tmp_path, row("fig|1.peg.2", 2556, 2131, "-"))
        gene = next(load_rast(path).genes())

        assert (gene.start, gene.end) == (2130, 2556)
        assert gene.strand == -1

    def test_genes_are_sorted_and_indexed_by_coordinate(self, tmp_path):
        path = write_rast(
            tmp_path,
            row("fig|1.peg.3", 3000, 3100, "+"),
            row("fig|1.peg.1", 100, 200, "+"),
            row("fig|1.peg.2", 2000, 2100, "+"),
        )
        genes = list(load_rast(path).genes())

        assert [g.id for g in genes] == ["fig|1.peg.1", "fig|1.peg.2", "fig|1.peg.3"]
        assert [g.index for g in genes] == [0, 1, 2]


class TestFiltering:
    def test_rna_features_are_excluded(self, tmp_path):
        """The Perl's grep pattern `fig|...[a-z]*.$peg` could match rna features."""
        path = write_rast(
            tmp_path,
            row("fig|1.peg.1", 100, 200, "+"),
            row("fig|1.rna.1", 300, 400, "+", type_="rna", aa=""),
        )
        assert [g.id for g in load_rast(path).genes()] == ["fig|1.peg.1"]

    def test_cds_without_a_sequence_is_skipped_and_reported(self, tmp_path, caplog):
        path = write_rast(
            tmp_path,
            row("fig|1.peg.1", 100, 200, "+"),
            row("fig|1.peg.2", 300, 400, "+", aa="   "),
        )
        with caplog.at_level(logging.WARNING):
            genome = load_rast(path)

        assert [g.id for g in genome.genes()] == ["fig|1.peg.1"]
        assert "no amino-acid sequence" in caplog.text

    def test_trailing_stop_codon_is_stripped(self, tmp_path):
        path = write_rast(tmp_path, row("fig|1.peg.1", 100, 200, "+", aa="MKGF*"))
        assert next(load_rast(path).genes()).translation == "MKGF"

    def test_genes_are_grouped_by_contig(self, tmp_path):
        path = write_rast(
            tmp_path,
            row("fig|1.peg.1", 100, 200, "+", contig="c1"),
            row("fig|1.peg.2", 100, 200, "+", contig="c2"),
        )
        genome = load_rast(path)

        assert set(genome.contigs) == {"c1", "c2"}
        assert all(len(c.genes) == 1 for c in genome.contigs.values())
        assert all(g.index == 0 for g in genome.genes())


class TestErrors:
    def test_empty_file(self, tmp_path):
        (tmp_path / "g.faa").write_text("")
        (tmp_path / "g.txt").write_text("")
        with pytest.raises(ValueError, match="empty"):
            load_rast(tmp_path / "g.txt")

    def test_wrong_column_count_is_a_clear_error(self, tmp_path):
        (tmp_path / "g.faa").write_text("")
        (tmp_path / "g.txt").write_text("a\tb\tc\n")
        with pytest.raises(ValueError, match="RAST feature table"):
            load_rast(tmp_path / "g.txt")

    def test_no_protein_coding_features(self, tmp_path):
        path = write_rast(tmp_path, row("fig|1.rna.1", 1, 100, "+", type_="rna", aa=""))
        with pytest.raises(ValueError, match="no protein-coding"):
            load_rast(path)

    def test_unparseable_coordinates_skip_the_row(self, tmp_path, caplog):
        path = write_rast(
            tmp_path,
            row("fig|1.peg.1", 100, 200, "+"),
            "\t".join(["c1", "fig|1.peg.2", "peg", "loc", "X", "Y", "+", "p", "", "", "", "atg", "MK"]),
        )
        with caplog.at_level(logging.WARNING):
            genome = load_rast(path)

        assert genome.n_genes == 1
        assert "unparseable coordinates" in caplog.text


class TestDetection:
    def test_requires_a_sibling_faa(self, tmp_path):
        (tmp_path / "g.txt").write_text(HEADER + "\n")
        assert not is_rast_genome(tmp_path / "g.txt")

        (tmp_path / "g.faa").write_text(">x\nM\n")
        assert is_rast_genome(tmp_path / "g.txt")


class TestNamesTable:
    def test_last_column_is_the_display_name(self, tmp_path):
        path = tmp_path / "ids.tsv"
        path.write_text("501926\t6666666.279397\tStreptomyces sp. H021\n")
        assert load_names(path) == {"501926": "Streptomyces sp. H021"}

    def test_two_column_form_works(self, tmp_path):
        path = tmp_path / "ids.tsv"
        path.write_text("g1\tNocardia sp.\n")
        assert load_names(path) == {"g1": "Nocardia sp."}

    def test_faa_suffix_is_stripped_from_the_key(self, tmp_path):
        path = tmp_path / "ids.tsv"
        path.write_text("501926.faa\tx\tStreptomyces sp. H021\n")
        assert "501926" in load_names(path)

    def test_empty_table_is_an_error(self, tmp_path):
        path = tmp_path / "ids.tsv"
        path.write_text("\n\n")
        with pytest.raises(ValueError, match="no usable rows"):
            load_names(path)


class TestFixture:
    def test_loads_the_real_fixture(self, rast_dir, names_file):
        names = load_names(names_file)
        genome = load_rast(rast_dir / "501926.txt", name=names["501926"])

        assert genome.id == "501926"
        assert genome.name == "Streptomyces sp. H021 LGDR01"
        assert genome.n_genes == 36

    def test_the_query_gene_is_present_and_positioned(self, rast_dir):
        genome = load_rast(rast_dir / "501926.txt")
        gene = genome.find_gene(QUERY_GENE_ID)

        assert gene is not None
        assert gene.index == 5
        assert gene.product == "GCN5-related N-acetyltransferase"
        assert len(gene.translation) == 193
