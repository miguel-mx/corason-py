"""GenBank loader: the annotation variation the Perl could not represent."""

from __future__ import annotations

import logging

import pytest
from Bio.Seq import Seq
from Bio.SeqFeature import CompoundLocation, SeqFeature, SimpleLocation

from conftest import write_genbank
from corason.io import load_genbank

# ATG AAA GGG TTT TAA  ->  M K G F *
CODING = "ATGAAAGGGTTTTAA"


def cds(start, end, strand=1, **qualifiers) -> SeqFeature:
    return SeqFeature(
        SimpleLocation(start, end, strand=strand), type="CDS", qualifiers=qualifiers
    )


class TestGeneIdentity:
    """locus_tag -> protein_id -> gene -> synthesized. Never parse an int out of an id."""

    def test_prefers_locus_tag(self, tmp_path):
        path = write_genbank(
            tmp_path / "g.gbk",
            [cds(0, 30, locus_tag=["LT_01"], protein_id=["PID_01"], gene=["abcA"],
                 translation=["MKGF"])],
        )
        assert next(load_genbank(path).genes()).id == "LT_01"

    def test_falls_back_to_protein_id(self, tmp_path):
        path = write_genbank(
            tmp_path / "g.gbk",
            [cds(0, 30, protein_id=["PID_01"], gene=["abcA"], translation=["MKGF"])],
        )
        assert next(load_genbank(path).genes()).id == "PID_01"

    def test_falls_back_to_gene(self, tmp_path):
        path = write_genbank(tmp_path / "g.gbk", [cds(0, 30, gene=["abcA"], translation=["MKGF"])])
        assert next(load_genbank(path).genes()).id == "abcA"

    def test_synthesizes_an_id_when_unnamed(self, tmp_path):
        path = write_genbank(tmp_path / "g.gbk", [cds(0, 30, translation=["MKGF"])])
        assert next(load_genbank(path).genes()).id == "TEST0001.1_cds_1"


class TestCompoundLocations:
    """Spliced eukaryotic CDS. The Perl read two integer columns and lost the introns."""

    def test_retains_exon_parts_and_spans_the_extent(self, tmp_path):
        feature = SeqFeature(
            CompoundLocation(
                [SimpleLocation(0, 30, strand=1), SimpleLocation(60, 90, strand=1)]
            ),
            type="CDS",
            qualifiers={"locus_tag": ["SPLICED"], "translation": ["MKGFMKGF"]},
        )
        gene = next(load_genbank(write_genbank(tmp_path / "g.gbk", [feature])).genes())

        assert gene.is_compound
        assert gene.parts == [(0, 30), (60, 90)]
        assert (gene.start, gene.end) == (0, 90)
        assert gene.length == 90  # extent, spanning the intron

    def test_simple_location_has_no_parts(self, tmp_path):
        path = write_genbank(tmp_path / "g.gbk", [cds(0, 30, locus_tag=["S"], translation=["MKGF"])])
        gene = next(load_genbank(path).genes())

        assert not gene.is_compound
        assert gene.parts == []

    def test_mixed_strand_compound_assumes_forward_and_warns(self, tmp_path, caplog):
        feature = SeqFeature(
            CompoundLocation(
                [SimpleLocation(0, 30, strand=1), SimpleLocation(60, 90, strand=-1)]
            ),
            type="CDS",
            qualifiers={"locus_tag": ["MIXED"], "translation": ["MKGF"]},
        )
        path = write_genbank(tmp_path / "g.gbk", [feature])

        with caplog.at_level(logging.WARNING):
            gene = next(load_genbank(path).genes())

        assert gene.strand == 1
        assert "no strand" in caplog.text


class TestTranslation:
    def test_uses_the_stated_translation(self, tmp_path):
        path = write_genbank(
            tmp_path / "g.gbk",
            [cds(0, 15, locus_tag=["A"], translation=["MKGF"])],
            sequence=Seq(CODING + "N" * 285),
        )
        assert next(load_genbank(path).genes()).translation == "MKGF"

    def test_derives_translation_when_absent(self, tmp_path):
        path = write_genbank(
            tmp_path / "g.gbk",
            [cds(0, 15, locus_tag=["A"], transl_table=["11"])],
            sequence=Seq(CODING + "N" * 285),
        )
        assert next(load_genbank(path).genes()).translation == "MKGF"

    def test_honors_transl_table(self, tmp_path):
        """TGA is a stop in table 11 but tryptophan in table 4 (Mycoplasma)."""
        seq = Seq("ATGTGAAAA" + "N" * 291)  # ATG TGA AAA

        table11 = write_genbank(
            tmp_path / "t11.gbk", [cds(0, 9, locus_tag=["A"], transl_table=["11"])], sequence=seq
        )
        table4 = write_genbank(
            tmp_path / "t4.gbk", [cds(0, 9, locus_tag=["A"], transl_table=["4"])], sequence=seq
        )

        assert next(load_genbank(table11).genes()).translation == "M"
        assert next(load_genbank(table4).genes()).translation == "MWK"

    def test_skips_cds_lying_in_an_assembly_gap(self, tmp_path, caplog):
        """An all-N CDS translates to XXXX. Admitting it would poison the BLAST db."""
        path = write_genbank(
            tmp_path / "g.gbk",
            [
                cds(0, 15, locus_tag=["REAL"], translation=["MKGF"]),
                cds(30, 60, locus_tag=["IN_GAP"], transl_table=["11"]),
            ],
            sequence=Seq(CODING + "N" * 285),
        )
        with caplog.at_level(logging.WARNING):
            genome = load_genbank(path)

        assert [g.id for g in genome.genes()] == ["REAL"]
        assert "assembly gap" in caplog.text

    def test_skips_cds_when_the_record_has_no_sequence(self, tmp_path, caplog):
        """GenBank files with only a CONTIG line cannot yield a derived translation."""
        path = write_genbank(
            tmp_path / "g.gbk",
            [
                cds(0, 15, locus_tag=["STATED"], translation=["MKGF"]),
                cds(30, 60, locus_tag=["NO_SEQ"]),
            ],
            sequence=None,
        )
        with caplog.at_level(logging.WARNING):
            genome = load_genbank(path)

        assert [g.id for g in genome.genes()] == ["STATED"]
        assert "no derivable sequence" in caplog.text

    def test_strips_trailing_stop_codon(self, tmp_path):
        path = write_genbank(tmp_path / "g.gbk", [cds(0, 30, locus_tag=["A"], translation=["MKGF*"])])
        assert next(load_genbank(path).genes()).translation == "MKGF"


class TestPseudogenes:
    @pytest.mark.parametrize("qualifier", ["pseudo", "pseudogene"])
    def test_skipped_and_reported(self, tmp_path, caplog, qualifier):
        path = write_genbank(
            tmp_path / "g.gbk",
            [
                cds(0, 30, locus_tag=["REAL"], translation=["MKGF"]),
                cds(60, 90, locus_tag=["FAKE"], translation=["MKGF"], **{qualifier: [""]}),
            ],
        )
        with caplog.at_level(logging.WARNING):
            genome = load_genbank(path)

        assert [g.id for g in genome.genes()] == ["REAL"]
        assert "pseudogene" in caplog.text


class TestRecordStructure:
    def test_genes_are_sorted_and_indexed_by_coordinate(self, tmp_path):
        path = write_genbank(
            tmp_path / "g.gbk",
            [
                cds(200, 230, locus_tag=["third"], translation=["MKGF"]),
                cds(0, 30, locus_tag=["first"], translation=["MKGF"]),
                cds(100, 130, locus_tag=["second"], translation=["MKGF"]),
            ],
        )
        genes = list(load_genbank(path).genes())

        assert [g.id for g in genes] == ["first", "second", "third"]
        assert [g.index for g in genes] == [0, 1, 2]

    def test_organism_name_and_accession_are_captured(self, tmp_path):
        path = write_genbank(
            tmp_path / "g.gbk",
            [cds(0, 30, locus_tag=["A"], translation=["MKGF"])],
            organism="Nocardia sp. NRRL S-836",
        )
        genome = load_genbank(path)

        assert genome.name == "Nocardia sp. NRRL S-836"
        assert genome.accessions == ["TEST0001.1"]
        assert genome.matches("Nocardia sp. NRRL S-836")

    def test_explicit_name_overrides_the_record(self, tmp_path):
        path = write_genbank(tmp_path / "g.gbk", [cds(0, 30, locus_tag=["A"], translation=["MKGF"])])
        assert load_genbank(path, name="Override").name == "Override"

    def test_non_cds_features_are_ignored(self, tmp_path):
        trna = SeqFeature(SimpleLocation(60, 90, strand=1), type="tRNA",
                          qualifiers={"locus_tag": ["T1"]})
        path = write_genbank(
            tmp_path / "g.gbk", [cds(0, 30, locus_tag=["A"], translation=["MKGF"]), trna]
        )
        assert [g.id for g in load_genbank(path).genes()] == ["A"]

    def test_file_with_no_usable_cds_is_an_error(self, tmp_path):
        path = write_genbank(tmp_path / "g.gbk", [cds(0, 30, locus_tag=["P"], pseudo=[""])])
        with pytest.raises(ValueError, match="no usable CDS"):
            load_genbank(path)


class TestFixture:
    def test_loads_the_real_fixture(self, gbk_dir):
        genome = load_genbank(gbk_dir / "501926.gbk")

        assert genome.id == "501926"
        assert genome.name == "Streptomyces sp. H021 LGDR01"
        assert genome.n_genes == 36
        assert len(genome.contigs) == 1

    def test_contig_length_comes_from_the_record_not_the_last_gene(self, gbk_dir):
        genome = load_genbank(gbk_dir / "501926.gbk")
        contig = next(iter(genome.contigs.values()))

        assert contig.length >= max(g.end for g in contig.genes)


class TestIsoforms:
    """Several CDS may share one locus_tag. Found on real NCBI records, not invented.

    *E. coli* K-12 (NC_000913.3) annotates nine such loci: alternative start codons
    (``mrcB``/PBP-1Bgamma, ``clpB``/ClpB80, ``cobB``/CobB-S, ``infB`` with three) and
    programmed ribosomal frameshifts (``dnaX`` tau/gamma, ``copA``). *S. paradoxus* has
    four. Before the fix, stage 1 aborted with "duplicate gene identifier".
    """

    def test_isoforms_of_one_locus_collapse_to_one_gene(self, tmp_path):
        path = write_genbank(
            tmp_path / "g.gbk",
            [
                cds(0, 300, locus_tag=["b0149"], product=["MrcB"], translation=["M" * 90]),
                cds(60, 300, locus_tag=["b0149"], product=["PBP-1Bgamma"],
                    translation=["M" * 70]),
            ],
        )
        genes = list(load_genbank(path).genes())
        assert len(genes) == 1
        assert genes[0].id == "b0149"

    def test_the_longest_product_wins(self, tmp_path):
        path = write_genbank(
            tmp_path / "g.gbk",
            [
                cds(60, 300, locus_tag=["dnaX"], product=["gamma"], translation=["M" * 40]),
                cds(0, 300, locus_tag=["dnaX"], product=["tau"], translation=["M" * 90]),
            ],
        )
        gene = next(load_genbank(path).genes())
        assert gene.product == "tau"
        assert len(gene.translation) == 90

    def test_the_choice_does_not_depend_on_feature_order(self, tmp_path):
        long_cds = cds(0, 300, locus_tag=["x"], product=["long"], translation=["M" * 90])
        short_cds = cds(60, 300, locus_tag=["x"], product=["short"], translation=["M" * 40])

        a = write_genbank(tmp_path / "a.gbk", [long_cds, short_cds])
        b = write_genbank(tmp_path / "b.gbk", [short_cds, long_cds])
        assert next(load_genbank(a).genes()).product == "long"
        assert next(load_genbank(b).genes()).product == "long"

    def test_collapsing_keeps_the_positional_index_a_gene_ordinal(self, tmp_path):
        """`Gene.index` is the ordinal along the contig. A duplicated locus must not
        push every later gene along, or a --radius window spans fewer real genes."""
        path = write_genbank(
            tmp_path / "g.gbk",
            [
                cds(0, 300, locus_tag=["a"], translation=["M" * 90]),
                cds(60, 300, locus_tag=["a"], translation=["M" * 40]),  # isoform
                cds(400, 700, locus_tag=["b"], translation=["M" * 90]),
                cds(800, 1100, locus_tag=["c"], translation=["M" * 90]),
            ],
            length=1200,
        )
        genes = list(load_genbank(path).genes())
        assert [g.id for g in genes] == ["a", "b", "c"]
        assert [g.index for g in genes] == [0, 1, 2]

    def test_distinct_loci_are_never_merged(self, tmp_path):
        path = write_genbank(
            tmp_path / "g.gbk",
            [
                cds(0, 300, locus_tag=["a"], translation=["M" * 90]),
                cds(400, 700, locus_tag=["b"], translation=["M" * 90]),
            ],
            length=800,
        )
        assert len(list(load_genbank(path).genes())) == 2

    def test_the_collapse_is_reported(self, tmp_path, caplog):
        path = write_genbank(
            tmp_path / "g.gbk",
            [
                cds(0, 300, locus_tag=["x"], translation=["M" * 90]),
                cds(60, 300, locus_tag=["x"], translation=["M" * 40]),
            ],
        )
        with caplog.at_level(logging.WARNING):
            load_genbank(path)
        assert "collapsed 1 CDS sharing a locus_tag" in caplog.text


class TestDerivedTranslation:
    """When /translation is absent, the protein must still be right.

    This is the funannotate / bare-Prokka case. Verified against *Mycoplasmoides
    genitalium* G37 (NC_000908.2) with its 504 ``/translation`` qualifiers stripped:
    all 504 derived proteins now match the originals exactly.
    """

    # TTG AAA TGA GGG TAA -> initiator M, then K, then W under table 4 (TGA = Trp)
    ALT_START_TGA = "TTGAAATGAGGGTAA"

    def test_transl_table_4_reads_tga_as_tryptophan(self, tmp_path):
        path = write_genbank(
            tmp_path / "g.gbk",
            [cds(0, 15, transl_table=["4"])],
            sequence=Seq(self.ALT_START_TGA),
        )
        assert next(load_genbank(path).genes()).translation == "MKWG"

    def test_the_bacterial_default_would_stop_at_that_tga(self, tmp_path):
        """Table 11 truncates 142 of M. genitalium's first 200 proteins.

        Two residues instead of four. The initiator ``M`` is lost as well: with an
        internal stop the feature is not a valid CDS, so ``cds=True`` refuses it and the
        fallback translates ``TTG`` as the leucine it encodes anywhere but position one.
        Both symptoms have the same cause -- the wrong genetic code.
        """
        path = write_genbank(
            tmp_path / "g.gbk",
            [cds(0, 15)],  # no /transl_table -> default 11
            sequence=Seq(self.ALT_START_TGA),
        )
        assert next(load_genbank(path).genes()).translation == "LK"

    def test_an_alternative_start_codon_becomes_methionine(self, tmp_path):
        """GTG/TTG/ATT/CTG encode M as initiators, V/L/I/L elsewhere. GenBank writes M."""
        path = write_genbank(
            tmp_path / "g.gbk",
            [cds(0, 15, transl_table=["11"])],
            sequence=Seq("GTGAAAGGGTTTTAA"),  # GTG start
        )
        assert next(load_genbank(path).genes()).translation == "MKGF"

    def test_a_standard_start_is_unaffected(self, tmp_path):
        path = write_genbank(tmp_path / "g.gbk", [cds(0, 15)], sequence=Seq(CODING))
        assert next(load_genbank(path).genes()).translation == "MKGF"

    def test_codon_start_two_shifts_the_reading_frame(self, tmp_path):
        """A CDS truncated by a contig edge opens mid-codon."""
        path = write_genbank(
            tmp_path / "g.gbk",
            [cds(0, 16, codon_start=["2"])],
            sequence=Seq("G" + CODING),  # skip the leading G, then ATG AAA GGG TTT TAA
        )
        assert next(load_genbank(path).genes()).translation == "MKGF"

    def test_a_cds_with_no_terminal_stop_still_translates(self, tmp_path):
        """cds=True rejects it; the fallback must translate rather than drop the gene."""
        path = write_genbank(
            tmp_path / "g.gbk", [cds(0, 12)], sequence=Seq("ATGAAAGGGTTT")
        )
        assert next(load_genbank(path).genes()).translation == "MKGF"

    def test_a_length_not_divisible_by_three_does_not_warn_or_crash(self, tmp_path):
        path = write_genbank(
            tmp_path / "g.gbk", [cds(0, 14)], sequence=Seq("ATGAAAGGGTTTTA")
        )
        assert next(load_genbank(path).genes()).translation == "MKGF"

    def test_an_explicit_translation_is_never_recomputed(self, tmp_path):
        path = write_genbank(
            tmp_path / "g.gbk",
            [cds(0, 15, translation=["QQQQ"])],
            sequence=Seq(CODING),
        )
        assert next(load_genbank(path).genes()).translation == "QQQQ"
