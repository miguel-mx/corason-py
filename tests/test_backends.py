"""Backend layer: the four Protocols and their interchangeable implementations."""

from __future__ import annotations

import logging
import shutil
import time

import pytest

from corason.backends import (
    Alignment,
    Sequence,
    build_backends,
    from_fasta,
    leaf_order,
    newick_safe,
    to_fasta,
)
from corason.backends.align import FamsaAligner, MuscleAligner
from corason.backends.base import BackendError, reconcile_trim, restore, surrogate
from corason.backends.search import BlastSearch, DiamondSearch
from corason.backends.tree import FastTreeBuilder, NeighborJoiningBuilder
from corason.backends.trim import GblocksTrimmer, NoTrim, TrimalTrimmer
from corason.external import ToolError, ToolNotFound, ToolTimeout, find_tool, probe_version, run

have_blast = shutil.which("blastp") and shutil.which("makeblastdb")
have_muscle = shutil.which("muscle")
have_gblocks = shutil.which("Gblocks")
have_fasttree = any(shutil.which(n) for n in ("FastTree", "fasttree", "FastTreeMP"))
have_diamond = shutil.which("diamond")

needs_blast = pytest.mark.skipif(not have_blast, reason="BLAST+ not on PATH")
needs_muscle = pytest.mark.skipif(not have_muscle, reason="MUSCLE not on PATH")
needs_gblocks = pytest.mark.skipif(not have_gblocks, reason="Gblocks not on PATH")
needs_fasttree = pytest.mark.skipif(not have_fasttree, reason="FastTree not on PATH")
needs_diamond = pytest.mark.skipif(not have_diamond, reason="DIAMOND not on PATH")


# A conserved core with divergent flanks, so trimming has something to remove.
CORE = "MKAILVVLLYTFATANADTLLILGDSLSAGYRMSASAAWPALLNDKWQSKTSVVNASISGDTSQQGLARLPALLKQHQPRWVLVELGGNDGLRGFQPQQTEQTLRQIIQDVKAANAEPLLMQIRLPANYGRRYNEAFSAIYPKLAKEFDVPLLPFFMEEVYLKPQWMQDDGIHPNRDAQPFIADWMAKQLQPLVNHDS"


def proteins(n: int = 4) -> list[Sequence]:
    """n related sequences: identical core, divergent tails."""
    tails = ["WWWWWWWWWW", "YYYYYYYYYY", "PPPPPPPPPP", "CCCCCCCCCC", "GGGGGGGGGG"]
    return [Sequence(f"seq{i}", CORE + tails[i % len(tails)]) for i in range(n)]


class TestRunner:
    def test_find_tool_returns_an_absolute_path(self):
        assert find_tool("sh").is_absolute()

    def test_missing_tool_carries_the_hint(self):
        with pytest.raises(ToolNotFound, match="conda install"):
            find_tool("definitely-not-a-tool-xyz", hint="Install it with `conda install`.")

    def test_failure_preserves_stderr_and_exit_status(self):
        """The Perl's system() discarded both."""
        with pytest.raises(ToolError) as excinfo:
            run(["sh", "-c", "echo boom >&2; exit 3"])

        assert excinfo.value.returncode == 3
        assert "boom" in excinfo.value.stderr
        assert "exited 3" in str(excinfo.value)

    def test_check_false_returns_the_failed_process(self):
        """Gblocks signals success with a non-zero status."""
        proc = run(["sh", "-c", "echo out; exit 1"], check=False)
        assert proc.returncode == 1
        assert proc.stdout.strip() == "out"

    def test_stdin_is_never_inherited(self):
        """A tool that reads stdin must see EOF, not the terminal."""
        proc = run(["sh", "-c", "cat"], check=False)
        assert proc.stdout == ""

    def test_probe_version_tries_each_argument_set(self):
        version = probe_version(find_tool("sh"), ["--nope"], ["-c", "echo v9.9.9"])
        assert version == "9.9.9"

    def test_probe_version_gives_up_gracefully(self):
        assert probe_version(find_tool("sh"), ["-c", "echo no digits here"]) == "unknown"

    def test_timeout_kills_the_child_and_raises(self):
        """Closing stdin is not enough: Gblocks re-prompts on EOF rather than exiting."""
        with pytest.raises(ToolTimeout, match="did not finish within"):
            run(["sh", "-c", "sleep 30"], timeout=0.3)

    def test_timeout_is_bounded_in_wall_clock(self):
        started = time.monotonic()
        with pytest.raises(ToolTimeout):
            run(["sh", "-c", "sleep 30"], timeout=0.3)
        assert time.monotonic() - started < 5

    def test_probe_version_survives_a_tool_that_never_answers(self):
        """A hanging --version query must degrade to 'unknown', not wedge startup."""
        version = probe_version(
            find_tool("sh"), ["-c", "sleep 30"], ["-c", "echo v2.2.0"], timeout=0.3
        )
        assert version == "2.2.0"

    @pytest.mark.parametrize(
        "banner,expected",
        [
            # A \b-anchored pattern starts after the "v" and yields "8.1551",
            # which parses to major version 8 and selects the wrong MUSCLE interface.
            ("MUSCLE v3.8.1551 by Robert C. Edgar", "3.8.1551"),
            ("muscle 5.1.linux64 [12Jun2022]", "5.1.linux64"),
            ("blastp: 2.17.0+", "2.17.0+"),
            ("FastTree Version 2.2.0 Double precision", "2.2.0"),
            ("diamond version 2.2.3", "2.2.3"),
            ("Gblocks 0.91b", "0.91b"),
        ],
    )
    def test_probe_version_parses_real_tool_banners(self, banner, expected):
        assert probe_version(find_tool("sh"), ["-c", f"echo '{banner}'"]) == expected


class TestFasta:
    def test_round_trip(self):
        records = proteins(3)
        assert from_fasta(to_fasta(records)) == records

    def test_strips_interleaved_whitespace(self):
        """Gblocks pads its output with spaces every ten residues."""
        text = ">a\nMKAI LVVL LLYT\nFATA\n>b\nMKAI LVVL LLYT\nFATA\n"
        records = from_fasta(text)
        assert [r.seq for r in records] == ["MKAILVVLLLYTFATA"] * 2

    def test_empty_input(self):
        assert from_fasta("") == []


class TestSurrogate:
    def test_round_trip_restores_identifiers(self):
        records = [Sequence("fig|6666666.279397.peg.231|501926", "MK")]
        renamed, mapping = surrogate(records)

        assert renamed[0].id == "s0"
        assert restore(renamed, mapping) == records

    def test_surrogates_are_positional_and_stable(self):
        renamed, _ = surrogate(proteins(3))
        assert [r.id for r in renamed] == ["s0", "s1", "s2"]


class TestReconcileTrim:
    """Trimming may remove columns. It may not change which sequences exist."""

    def test_zero_width_falls_back_to_the_original(self, caplog):
        original = Alignment(proteins(3))
        with caplog.at_level(logging.WARNING):
            result = reconcile_trim(original, Alignment([]), "trimAl")

        assert result is original
        assert "keeping it untrimmed" in caplog.text

    def test_dropped_sequences_are_reinstated_as_gaps(self, caplog):
        """trimAl removes rows that are all-gap in the retained columns."""
        original = Alignment([Sequence("a", "MK--"), Sequence("b", "MK--"), Sequence("c", "--LV")])
        trimmed = Alignment([Sequence("a", "MK"), Sequence("b", "MK")])

        with caplog.at_level(logging.WARNING):
            result = reconcile_trim(original, trimmed, "trimAl")

        assert result.ids == ["a", "b", "c"]
        assert result.sequences[2].seq == "--"
        assert result.width == 2
        assert "reinstating them as gaps" in caplog.text

    def test_input_order_is_restored(self):
        original = Alignment([Sequence("a", "MK"), Sequence("b", "MK"), Sequence("c", "MK")])
        shuffled = Alignment([Sequence("c", "M"), Sequence("a", "M"), Sequence("b", "M")])

        assert reconcile_trim(original, shuffled, "x").ids == ["a", "b", "c"]


class TestAlignment:
    def test_width_and_ids(self):
        aln = Alignment([Sequence("a", "MK-"), Sequence("b", "M-K")])
        assert aln.width == 3
        assert aln.ids == ["a", "b"]

    def test_empty_alignment_has_zero_width(self):
        assert Alignment([]).width == 0

    def test_ragged_alignment_is_rejected(self):
        with pytest.raises(BackendError, match="ragged"):
            Alignment([Sequence("a", "MK"), Sequence("b", "MKG")]).validate()


class TestAligners:
    def test_famsa_aligns_in_process(self):
        result = FamsaAligner().align(proteins(4))

        assert len(result) == 4
        assert result.ids == ["seq0", "seq1", "seq2", "seq3"]
        assert len({len(s.seq) for s in result}) == 1
        result.validate()

    def test_famsa_preserves_duplicate_sequences(self):
        """Identical proteins across clusters are ordinary; a collapsed row loses a genome."""
        records = [Sequence("a", CORE), Sequence("b", CORE), Sequence("c", CORE + "WWW")]
        result = FamsaAligner().align(records)

        assert result.ids == ["a", "b", "c"]

    @pytest.mark.parametrize("n", [0, 1])
    def test_fewer_than_two_sequences_pass_through(self, n):
        result = FamsaAligner().align(proteins(n))
        assert len(result) == n

    def test_famsa_reports_itself_as_in_process(self):
        info = FamsaAligner().info()
        assert info.in_process
        assert info.name == "pyfamsa"

    @needs_muscle
    def test_muscle_detects_its_interface_version(self):
        aligner = MuscleAligner()
        assert aligner.major in (3, 5)
        assert f"v{aligner.major}" in aligner.info().name

    @needs_muscle
    def test_muscle_agrees_with_famsa_on_sequence_set_and_order(self):
        """MUSCLE reorders its output; concatenation depends on input order."""
        records = proteins(4)
        muscle = MuscleAligner().align(records)
        famsa = FamsaAligner().align(records)

        assert muscle.ids == famsa.ids == [r.id for r in records]
        muscle.validate()


class TestTrimmers:
    def test_no_trim_is_the_identity(self):
        aln = FamsaAligner().align(proteins(4))
        assert NoTrim().trim(aln) is aln

    def test_trimal_removes_columns_but_keeps_every_sequence(self):
        aln = FamsaAligner().align(proteins(4))
        trimmed = TrimalTrimmer(method="automated1").trim(aln)

        assert trimmed.ids == aln.ids
        assert 0 < trimmed.width <= aln.width
        trimmed.validate()

    def test_trimal_never_returns_a_zero_width_alignment(self, caplog):
        """`strict` empties an alignment with no conserved columns."""
        noise = Alignment(
            [Sequence("a", "A-C-D-E-F-"), Sequence("b", "-W-Y-P-Q-N"), Sequence("c", "K-M-L-I-V-")]
        )
        with caplog.at_level(logging.WARNING):
            trimmed = TrimalTrimmer(method="strict").trim(noise)

        assert trimmed.width > 0
        assert trimmed.ids == noise.ids

    def test_unknown_method_is_rejected_at_construction(self):
        with pytest.raises(BackendError, match="unknown trimAl method"):
            TrimalTrimmer(method="aggressive")

    def test_single_sequence_survives(self):
        aln = Alignment([Sequence("a", CORE)])
        assert TrimalTrimmer().trim(aln).ids == ["a"]

    @needs_gblocks
    def test_gblocks_removes_columns_but_keeps_every_sequence(self):
        aln = FamsaAligner().align(proteins(4))
        trimmed = GblocksTrimmer().trim(aln)

        assert trimmed.ids == aln.ids
        assert 0 < trimmed.width <= aln.width
        trimmed.validate()

    @needs_gblocks
    def test_gblocks_leaves_no_htm_report_behind(self, tmp_path):
        """Gblocks writes an unrequested .htm next to its output."""
        aln = FamsaAligner().align(proteins(4))
        GblocksTrimmer().trim(aln)

        assert not list(tmp_path.glob("*.htm"))


class TestNewick:
    @pytest.mark.parametrize(
        "label,expected",
        [
            ("Streptomyces sp. H021", "Streptomyces_sp._H021"),
            ("Salinispora pacifica (CNT003)", "Salinispora_pacifica_CNT003"),
            ("a:b;c,d", "a_b_c_d"),
            ("  ", "unnamed"),
        ],
    )
    def test_newick_safe_neutralizes_structural_characters(self, label, expected):
        assert newick_safe(label) == expected

    def test_newick_safe_preserves_dots_and_hyphens(self):
        """The Perl's regex destroyed both, while leaving colons and semicolons."""
        assert newick_safe("NRRL-S-836.1") == "NRRL-S-836.1"

    def test_leaf_order_reads_tips_left_to_right(self):
        assert leaf_order("((a,b),c);") == ["a", "b", "c"]


class TestTreeBuilders:
    def _builders(self):
        builders = [NeighborJoiningBuilder()]
        if have_fasttree:
            builders.append(FastTreeBuilder())
        return builders

    def test_nj_builds_a_tree_in_process(self):
        aln = FamsaAligner().align(proteins(4))
        newick = NeighborJoiningBuilder().build(aln)

        assert newick.endswith(";")
        assert sorted(leaf_order(newick)) == ["seq0", "seq1", "seq2", "seq3"]

    @needs_fasttree
    def test_fasttree_builds_a_tree(self):
        aln = FamsaAligner().align(proteins(4))
        newick = FastTreeBuilder().build(aln)

        assert sorted(leaf_order(newick)) == ["seq0", "seq1", "seq2", "seq3"]

    def test_every_builder_round_trips_identifiers_that_blast_would_mangle(self):
        records = [
            Sequence("fig|6666666.279397.peg.231|501926", CORE + "WWW"),
            Sequence("fig|6666666.279361.peg.57|501890", CORE + "YYY"),
            Sequence("fig|6666666.279332.peg.5412|501861", CORE + "PPP"),
            Sequence("fig|6666666.279404.peg.1|501933", CORE + "CCC"),
        ]
        aln = FamsaAligner().align(records)
        for builder in self._builders():
            newick = builder.build(aln)
            assert sorted(leaf_order(newick)) == sorted(r.id for r in records), builder.name

    def test_inner_node_labels_are_not_emitted(self):
        """Biopython names inner clades Inner1, Inner2, ... which pollute the Newick."""
        aln = FamsaAligner().align(proteins(4))
        assert "Inner" not in NeighborJoiningBuilder().build(aln)

    @pytest.mark.parametrize("n", [1, 2])
    def test_fewer_than_three_taxa_yield_a_star_topology(self, n):
        aln = FamsaAligner().align(proteins(n))
        for builder in self._builders():
            newick = builder.build(aln)
            assert sorted(leaf_order(newick)) == [f"seq{i}" for i in range(n)], builder.name

    def test_empty_alignment_is_an_error(self):
        for builder in self._builders():
            with pytest.raises(BackendError, match="empty alignment"):
                builder.build(Alignment([]))

    def test_zero_width_alignment_is_an_error(self):
        aln = Alignment([Sequence("a", ""), Sequence("b", ""), Sequence("c", "")])
        for builder in self._builders():
            with pytest.raises(BackendError, match="zero-width"):
                builder.build(aln)


@needs_blast
class TestBlastSearch:
    def test_builds_a_database_and_finds_the_self_hit(self, tmp_path):
        backend = BlastSearch()
        subjects = proteins(4)
        db = backend.make_db(subjects, tmp_path / "db")

        hits = backend.search([subjects[0]], db, evalue=1e-5)

        assert db.size == 4
        best = max(hits, key=lambda h: h.bitscore)
        assert best.query == "seq0"
        assert best.subject == "seq0"
        assert best.identity == pytest.approx(100.0)

    def test_identifiers_containing_pipes_round_trip(self, tmp_path):
        """BLAST parses `|` as a seqid separator. The Perl built ids around it."""
        backend = BlastSearch()
        mangled = "fig|6666666.279397.peg.231|501926"
        subjects = [Sequence(mangled, CORE), Sequence("other", CORE + "WWWW")]

        db = backend.make_db(subjects, tmp_path / "db")
        hits = backend.search([Sequence(mangled, CORE)], db, evalue=1e-5)

        assert {h.subject for h in hits} <= {mangled, "other"}
        assert any(h.subject == mangled and h.query == mangled for h in hits)

    def test_min_bitscore_filters_hits(self, tmp_path):
        backend = BlastSearch()
        subjects = proteins(4)
        db = backend.make_db(subjects, tmp_path / "db")

        unfiltered = backend.search([subjects[0]], db, evalue=10)
        filtered = backend.search([subjects[0]], db, evalue=10, min_bitscore=1e6)

        assert unfiltered and not filtered

    def test_evalue_cutoff_is_honored(self, tmp_path):
        backend = BlastSearch()
        db = backend.make_db(proteins(4), tmp_path / "db")
        unrelated = Sequence("q", "WWWWWWWWWWWWWWWWWWWWWWWWWWWWWW")

        assert backend.search([unrelated], db, evalue=1e-50) == []

    def test_no_queries_returns_no_hits(self, tmp_path):
        backend = BlastSearch()
        db = backend.make_db(proteins(2), tmp_path / "db")
        assert backend.search([], db, evalue=1e-5) == []

    def test_empty_database_is_rejected(self, tmp_path):
        with pytest.raises(ValueError, match="zero sequences"):
            BlastSearch().make_db([], tmp_path / "db")

    def test_reports_its_version(self):
        info = BlastSearch().info()
        assert info.name == "BLAST+"
        assert not info.in_process


@needs_diamond
class TestDiamondSearch:
    def test_agrees_with_blast_on_the_best_hit(self, tmp_path):
        subjects = proteins(4)
        blast_db = BlastSearch().make_db(subjects, tmp_path / "bdb")
        diamond_db = DiamondSearch().make_db(subjects, tmp_path / "ddb")

        blast_best = max(BlastSearch().search([subjects[0]], blast_db, evalue=1e-5),
                         key=lambda h: h.bitscore)
        diamond_best = max(DiamondSearch().search([subjects[0]], diamond_db, evalue=1e-5),
                           key=lambda h: h.bitscore)

        assert blast_best.subject == diamond_best.subject == "seq0"


class TestBuildBackends:
    def test_rejects_an_unknown_choice_before_probing_anything(self):
        with pytest.raises(BackendError, match="unknown --trim"):
            build_backends(trim="aggressive")

    def test_rejects_an_unknown_aligner(self):
        with pytest.raises(BackendError, match="unknown --aligner"):
            build_backends(aligner="clustal")

    @needs_blast
    def test_pure_python_preset_needs_only_blast(self):
        backends = build_backends(search="blast", aligner="pyfamsa", trim="trimal", tree="nj")
        report = dict(backends.report())

        assert report["aligner"].in_process
        assert report["trimmer"].in_process
        assert report["tree"].in_process
        assert not report["search"].in_process

    @needs_blast
    def test_report_covers_all_four_capabilities(self):
        backends = build_backends(tree="nj")
        assert [name for name, _ in backends.report()] == [
            "search", "aligner", "trimmer", "tree",
        ]
