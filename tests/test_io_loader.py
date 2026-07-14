"""Format autodetection, genome-set loading, and --reference resolution."""

from __future__ import annotations

import logging

import pytest
from Bio.SeqFeature import SeqFeature, SimpleLocation

from conftest import write_genbank
from corason.io import ReferenceNotFound, discover, load_genomes, resolve_reference


def cds(locus_tag: str) -> SeqFeature:
    return SeqFeature(
        SimpleLocation(0, 30, strand=1),
        type="CDS",
        qualifiers={"locus_tag": [locus_tag], "translation": ["MKGF"]},
    )


class TestDiscover:
    def test_finds_genbank_files_in_a_directory(self, gbk_dir):
        found = discover([gbk_dir])
        assert [p.stem for p in found] == ["501861", "501890", "501926"]

    def test_finds_rast_tables_in_a_directory(self, rast_dir):
        found = discover([rast_dir])
        assert [p.stem for p in found] == ["501861", "501890", "501926"]
        assert all(p.suffix == ".txt" for p in found)

    def test_genbank_wins_when_a_directory_holds_both(self, tmp_path):
        """The RAST .txt is a lossy projection of the same data; loading both double-counts."""
        write_genbank(tmp_path / "g.gbk", [cds("A")])
        (tmp_path / "g.faa").write_text(">x\nM\n")
        (tmp_path / "g.txt").write_text("h\n")

        assert [p.suffix for p in discover([tmp_path])] == [".gbk"]

    def test_accepts_explicit_file_paths(self, gbk_dir):
        path = gbk_dir / "501926.gbk"
        assert discover([path]) == [path]

    def test_directory_without_genomes_names_what_it_expected(self, tmp_path):
        (tmp_path / "readme.md").write_text("nothing here")
        with pytest.raises(FileNotFoundError, match="GenBank"):
            discover([tmp_path])

    def test_missing_path(self, tmp_path):
        with pytest.raises(FileNotFoundError, match="no such file"):
            discover([tmp_path / "absent"])


class TestLoadGenomes:
    def test_loads_a_genbank_directory(self, gbk_dir):
        genomes = load_genomes([gbk_dir])

        assert len(genomes) == 3
        assert {g.id for g in genomes} == {"501861", "501890", "501926"}
        assert all(g.n_genes > 0 for g in genomes)

    def test_loads_a_rast_directory_with_names(self, rast_dir, names_file):
        genomes = load_genomes([rast_dir], names_file=names_file)
        by_id = {g.id: g for g in genomes}

        assert by_id["501926"].name == "Streptomyces sp. H021 LGDR01"
        assert by_id["501861"].name == "Streptomyces flavotricini JNXV01"

    def test_rast_without_names_falls_back_to_the_stem(self, rast_dir):
        genomes = {g.id: g for g in load_genomes([rast_dir])}
        assert genomes["501926"].name == "501926"

    def test_names_file_overrides_the_genbank_record(self, gbk_dir, names_file):
        genomes = {g.id: g for g in load_genomes([gbk_dir], names_file=names_file)}
        assert genomes["501861"].name == "Streptomyces flavotricini JNXV01"

    def test_unrecognized_format_is_a_clear_error(self, tmp_path):
        path = tmp_path / "genome.fasta"
        path.write_text(">x\nM\n")
        with pytest.raises(ValueError, match="unrecognized genome format"):
            load_genomes([path])


class TestDisambiguation:
    """Names become Newick leaf labels. Uniqueness is the invariant, not the suffix."""

    def test_shared_name_and_shared_accession_falls_back_to_the_filename(self, tmp_path, caplog):
        """write_genbank stamps the same accession on both, so the accession cannot separate them."""
        write_genbank(tmp_path / "a.gbk", [cds("A")], organism="Streptomyces sp.")
        write_genbank(tmp_path / "b.gbk", [cds("B")], organism="Streptomyces sp.")

        with caplog.at_level(logging.WARNING):
            genomes = load_genomes([tmp_path])

        assert {g.name for g in genomes} == {"Streptomyces sp. a", "Streptomyces sp. b"}
        assert "disambiguating with filename" in caplog.text

    def test_shared_name_with_distinct_accessions_uses_the_accession(self, tmp_path, caplog):
        write_genbank(tmp_path / "a.gbk", [cds("A")], organism="Streptomyces sp.")
        write_genbank(tmp_path / "b.gbk", [cds("B")], organism="Streptomyces sp.")
        # Rewrite b's accession so the two records differ.
        text = (tmp_path / "b.gbk").read_text().replace("TEST0001", "TEST0002")
        (tmp_path / "b.gbk").write_text(text)

        with caplog.at_level(logging.WARNING):
            genomes = load_genomes([tmp_path])

        assert {g.name for g in genomes} == {
            "Streptomyces sp. TEST0001.1",
            "Streptomyces sp. TEST0002.1",
        }
        assert "disambiguating with accession" in caplog.text

    def test_names_are_unique_even_when_the_suffix_also_collides(self, tmp_path, caplog):
        """Same organism, same accession, same stem — two directories, one filename."""
        for sub in ("one", "two"):
            (tmp_path / sub).mkdir()
            write_genbank(tmp_path / sub / "g.gbk", [cds("A")], organism="Streptomyces sp.")

        with caplog.at_level(logging.WARNING):
            genomes = load_genomes([tmp_path / "one" / "g.gbk", tmp_path / "two" / "g.gbk"])

        names = [g.name for g in genomes]
        assert len(set(names)) == 2, f"leaf labels must be unique, got {names}"
        assert "still duplicated" in caplog.text

    def test_unique_names_are_left_alone(self, tmp_path):
        write_genbank(tmp_path / "a.gbk", [cds("A")], organism="Streptomyces sp.")
        write_genbank(tmp_path / "b.gbk", [cds("B")], organism="Nocardia sp.")

        names = {g.name for g in load_genomes([tmp_path])}
        assert names == {"Streptomyces sp.", "Nocardia sp."}


class TestResolveReference:
    """--reference took only a bare RAST job id in the Perl."""

    def test_by_filename_stem(self, gbk_dir):
        genomes = load_genomes([gbk_dir])
        assert resolve_reference(genomes, "501926").id == "501926"

    def test_by_organism_name(self, gbk_dir):
        genomes = load_genomes([gbk_dir])
        assert resolve_reference(genomes, "Streptomyces sp. H021 LGDR01").id == "501926"

    def test_by_accession(self, gbk_dir):
        genomes = load_genomes([gbk_dir])
        accession = next(g for g in genomes if g.id == "501926").accessions[0]
        assert resolve_reference(genomes, accession).id == "501926"

    def test_case_insensitive(self, gbk_dir):
        genomes = load_genomes([gbk_dir])
        assert resolve_reference(genomes, "streptomyces sp. h021 lgdr01").id == "501926"

    def test_unknown_reference_lists_what_was_loaded(self, gbk_dir):
        genomes = load_genomes([gbk_dir])
        with pytest.raises(ReferenceNotFound, match="matched no genome"):
            resolve_reference(genomes, "Escherichia coli")

    def test_ambiguous_reference_names_the_candidates(self, tmp_path):
        write_genbank(tmp_path / "a.gbk", [cds("A")], organism="Shared")
        write_genbank(tmp_path / "b.gbk", [cds("B")], organism="Shared")
        genomes = load_genomes([tmp_path])
        # Disambiguation rewrote the names, but both still answer to accession TEST0001.1.
        with pytest.raises(ReferenceNotFound, match="ambiguous"):
            resolve_reference(genomes, "TEST0001.1")
