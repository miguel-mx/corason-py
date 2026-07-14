"""Writing the output directory: corason.json, clusters.tsv, tree.newick, core/, gbk/."""

from __future__ import annotations

import csv
import json

import pytest
from Bio import SeqIO

from corason.backends import Alignment, Sequence
from corason.report.genbank import UNKNOWN_BASES_NOTE, cluster_record
from corason.report.result import CorasonResult
from corason.report.writer import TSV_COLUMNS, write_outputs
from corason.steps.tree_order import Block, TreeResult

@pytest.fixture()
def ordering_with_alignments() -> TreeResult:
    block = Alignment([Sequence("Organism_A", "MKVLA"), Sequence("Organism_B", "MKVL-")])
    return TreeResult(
        order=["B", "A"],
        method="core",
        newick="(Organism_B,Organism_A);",
        supermatrix=block,
        blocks=[
            Block(
                group_id=1,
                columns=5,
                columns_before_trim=7,
                clusters_present=2,
                alignment=block,
            )
        ],
    )


# ---------------------------------------------------------------------------
# what gets written
# ---------------------------------------------------------------------------


def test_the_core_files_are_written(result, tmp_path):
    write_outputs(result, tmp_path)

    assert (tmp_path / "corason.json").is_file()
    assert (tmp_path / "params.json").is_file()
    assert (tmp_path / "clusters.tsv").is_file()
    assert (tmp_path / "tree.newick").is_file()
    assert (tmp_path / "report.html").is_file()
    assert (tmp_path / "figure.svg").is_file()
    assert (tmp_path / "gbk").is_dir()


def test_the_output_directory_is_created(result, tmp_path):
    target = tmp_path / "deep" / "nested"
    write_outputs(result, target)
    assert (target / "corason.json").is_file()


def test_written_paths_are_reported_for_the_summary(result, tmp_path):
    written = write_outputs(result, tmp_path)
    paths = [path for path, _ in written]

    assert any(path.endswith("corason.json") for path in paths)
    assert all(note for _, note in written)  # every row explains itself


def test_no_tree_means_no_newick_file(result, tmp_path):
    treeless = result.model_copy(update={"newick": None})
    write_outputs(treeless, tmp_path)
    assert not (tmp_path / "tree.newick").exists()


# ---------------------------------------------------------------------------
# corason.json
# ---------------------------------------------------------------------------


def test_corason_json_round_trips_from_disk(result, tmp_path):
    write_outputs(result, tmp_path)
    restored = CorasonResult.model_validate_json(
        (tmp_path / "corason.json").read_text(encoding="utf-8")
    )
    assert restored == result


def test_params_json_records_the_backends(result, tmp_path):
    write_outputs(result, tmp_path)
    payload = json.loads((tmp_path / "params.json").read_text())

    assert payload["backends"]["search"]["version"] == "2.16.0"
    assert payload["params"]["radius"] == 10
    assert payload["version"]


# ---------------------------------------------------------------------------
# clusters.tsv
# ---------------------------------------------------------------------------


def read_tsv(path):
    with path.open(encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def test_the_tsv_has_one_row_per_gene(result, tmp_path):
    write_outputs(result, tmp_path)
    rows = read_tsv(tmp_path / "clusters.tsv")

    expected = sum(len(c.genes) for c in result.clusters)
    assert len(rows) == expected
    assert list(rows[0]) == list(TSV_COLUMNS)


def test_the_tsv_is_in_figure_order(result, tmp_path):
    """Row 1 is the top of the figure, which here is cluster B, not the reference."""
    write_outputs(result, tmp_path)
    rows = read_tsv(tmp_path / "clusters.tsv")

    assert rows[0]["cluster_id"] == "B"
    assert rows[0]["row"] == "1"
    assert {r["row"] for r in rows if r["cluster_id"] == "A"} == {"2"}


def test_the_tsv_omits_the_family_of_an_unassigned_gene(result, tmp_path):
    write_outputs(result, tmp_path)
    rows = read_tsv(tmp_path / "clusters.tsv")

    unassigned = [r for r in rows if r["family"] == ""]
    assert unassigned
    assert all(r["identity"] == "0.0" for r in unassigned)


def test_the_tsv_marks_the_anchor(result, tmp_path):
    write_outputs(result, tmp_path)
    rows = read_tsv(tmp_path / "clusters.tsv")
    assert sum(1 for r in rows if r["is_anchor"] == "yes") == len(result.clusters)


def test_the_tsv_coordinates_are_one_based(result, tmp_path):
    write_outputs(result, tmp_path)
    rows = read_tsv(tmp_path / "clusters.tsv")
    assert rows[0]["start"] == "1"
    assert rows[0]["strand"] == "+"


def test_a_product_containing_a_tab_would_not_corrupt_the_tsv(result, tmp_path):
    """csv.writer quotes; a naive `join("\\t")` would shift every later column."""
    nasty = result.model_copy(deep=True)
    object.__setattr__(nasty.clusters[0].genes[0], "product", "acyl\tcarrier")

    write_outputs(nasty, tmp_path)
    rows = read_tsv(tmp_path / "clusters.tsv")
    assert all(len(row) == len(TSV_COLUMNS) for row in rows)


# ---------------------------------------------------------------------------
# tree.newick and core/
# ---------------------------------------------------------------------------


def test_the_newick_is_written_with_a_trailing_newline(result, tmp_path):
    write_outputs(result, tmp_path)
    text = (tmp_path / "tree.newick").read_text()
    assert text == result.newick + "\n"
    assert text.endswith(";\n")


def test_core_alignments_are_written(result, tmp_path, ordering_with_alignments):
    write_outputs(result, tmp_path, ordering=ordering_with_alignments)

    assert (tmp_path / "core" / "orthogroup_001.faa").is_file()
    supermatrix = (tmp_path / "core" / "supermatrix.faa").read_text()
    assert supermatrix.startswith(">Organism_A")


def test_the_anchor_path_names_its_alignment_honestly(result, tmp_path):
    anchors = TreeResult(
        order=["B", "A"],
        method="anchor",
        newick="(Organism_B,Organism_A);",
        supermatrix=Alignment([Sequence("Organism_A", "MKVLA")]),
        blocks=[],
    )
    write_outputs(result, tmp_path, ordering=anchors)

    assert (tmp_path / "core" / "anchors.faa").is_file()
    assert not (tmp_path / "core" / "supermatrix.faa").exists()


def test_without_an_ordering_no_core_directory_is_written(result, tmp_path):
    write_outputs(result, tmp_path)
    assert not (tmp_path / "core").exists()


# ---------------------------------------------------------------------------
# gbk/
# ---------------------------------------------------------------------------


def test_one_genbank_record_per_cluster(result, tmp_path):
    write_outputs(result, tmp_path)
    files = sorted((tmp_path / "gbk").glob("*.gbk"))
    assert len(files) == len(result.clusters)


def test_the_genbank_record_parses(result, tmp_path):
    """GbkCreator.pl wrote a 7-base sequence with features at genomic coordinates."""
    write_outputs(result, tmp_path)
    record = SeqIO.read(tmp_path / "gbk" / "A.gbk", "genbank")

    assert len(record.seq) == 2900  # the cluster's span, not 7
    assert record.annotations["organism"] == "Organism A"


def test_every_feature_lies_inside_the_sequence(result, tmp_path):
    write_outputs(result, tmp_path)
    record = SeqIO.read(tmp_path / "gbk" / "A.gbk", "genbank")

    for feature in record.features:
        assert 0 <= int(feature.location.start) <= len(record.seq)
        assert 0 <= int(feature.location.end) <= len(record.seq)


def test_coordinates_are_local_to_the_cluster(result, tmp_path):
    write_outputs(result, tmp_path)
    record = SeqIO.read(tmp_path / "gbk" / "A.gbk", "genbank")
    cds = [f for f in record.features if f.type == "CDS"]

    assert int(cds[0].location.start) == 0
    assert int(cds[0].location.end) == 900


def test_each_cds_keeps_its_translation_and_family(result, tmp_path):
    write_outputs(result, tmp_path)
    record = SeqIO.read(tmp_path / "gbk" / "A.gbk", "genbank")
    cds = [f for f in record.features if f.type == "CDS"]

    assert cds[0].qualifiers["translation"] == ["MKVLA"]
    assert any("gene family 1" in note for note in cds[0].qualifiers["note"])
    assert any("query homolog" in note for note in cds[0].qualifiers["note"])


def test_a_gene_without_a_family_says_so(result, tmp_path):
    write_outputs(result, tmp_path)
    record = SeqIO.read(tmp_path / "gbk" / "A.gbk", "genbank")
    cds = [f for f in record.features if f.type == "CDS"]

    assert any("no homolog" in note for note in cds[1].qualifiers["note"])


def test_the_placeholder_bases_are_declared(result, tmp_path):
    write_outputs(result, tmp_path)
    record = SeqIO.read(tmp_path / "gbk" / "A.gbk", "genbank")

    assert set(str(record.seq)) == {"N"}
    source = next(f for f in record.features if f.type == "source")
    assert any(UNKNOWN_BASES_NOTE in note for note in source.qualifiers["note"])
    assert any("contig_1 1..2900" in note for note in source.qualifiers["note"])


def test_strand_survives_the_round_trip(result, tmp_path):
    reversed_gene = result.model_copy(deep=True)
    object.__setattr__(reversed_gene.clusters[0].genes[0], "strand", -1)

    write_outputs(reversed_gene, tmp_path)
    record = SeqIO.read(tmp_path / "gbk" / "A.gbk", "genbank")
    cds = [f for f in record.features if f.type == "CDS"]
    assert cds[0].location.strand == -1


def test_a_cluster_id_with_awkward_characters_becomes_a_safe_filename():
    from corason.report.result import ClusterOut, GeneOut

    gene = GeneOut(
        id="fig|666.peg.1",
        product="p",
        start=1,
        end=90,
        strand=1,
        index=0,
        translation="MK",
        fill="#000000",
        stroke="#000000",
        opacity=1.0,
    )
    cluster = ClusterOut(
        id="501926__fig|666.peg.231",
        label="Streptomyces sp. H021",
        genome_id="501926",
        organism="Streptomyces sp. H021",
        contig="c1",
        anchor_id="fig|666.peg.1",
        query_identity=90.0,
        query_evalue=1e-9,
        query_bitscore=100.0,
        truncated=False,
        is_reference=True,
        shared_families=2,
        start=1,
        end=90,
        genes=[gene],
    )
    record = cluster_record(cluster)
    assert "|" not in record.id
    assert len(record.id) <= 20


# ---------------------------------------------------------------------------
# spliced genes in the GenBank export
# ---------------------------------------------------------------------------


def spliced(result, cluster_id="A", gene_index=0, parts=((1, 300), (401, 901))):
    """Turn one gene of `result` into a two-exon CDS whose protein matches its exons.

    Exon lengths must sum to a whole number of codons, or no translation could match
    and the test would be asserting against an impossibility rather than a bug.
    """
    copy = result.model_copy(deep=True)
    gene = next(c for c in copy.clusters if c.id == cluster_id).genes[gene_index]
    coding = sum(end - start + 1 for start, end in parts)
    assert coding % 3 == 0, f"exons span {coding} bp, not a whole number of codons"
    object.__setattr__(gene, "parts", [tuple(p) for p in parts])
    object.__setattr__(gene, "is_compound", True)
    object.__setattr__(gene, "start", min(p[0] for p in parts))
    object.__setattr__(gene, "end", max(p[1] for p in parts))
    object.__setattr__(gene, "translation", "M" * (coding // 3 - 1))
    return copy


def test_a_spliced_cds_is_exported_as_a_join(result, tmp_path):
    """One interval spanning the introns disagrees with its own /translation.

    Yeast RPS17A: 809 bp of feature for a 136 aa protein that needs 411.
    """
    write_outputs(spliced(result), tmp_path)
    record = SeqIO.read(tmp_path / "gbk" / "A.gbk", "genbank")
    cds = [f for f in record.features if f.type == "CDS"][0]

    assert len(cds.location.parts) == 2
    coding = sum(int(p.end) - int(p.start) for p in cds.location.parts)
    assert coding == 3 * (len(cds.qualifiers["translation"][0]) + 1)


def test_the_exons_are_local_to_the_cluster(result, tmp_path):
    write_outputs(spliced(result), tmp_path)
    record = SeqIO.read(tmp_path / "gbk" / "A.gbk", "genbank")
    cds = [f for f in record.features if f.type == "CDS"][0]

    assert [(int(p.start), int(p.end)) for p in cds.location.parts] == [(0, 300), (400, 901)]
    assert int(cds.location.end) <= len(record.seq)


def test_a_minus_strand_spliced_cds_keeps_transcription_order(result, tmp_path):
    """Parts descend on the minus strand; GenBank writes complement(join(...))."""
    copy = spliced(result, parts=((401, 901), (1, 300)))
    gene = next(c for c in copy.clusters if c.id == "A").genes[0]
    object.__setattr__(gene, "strand", -1)

    write_outputs(copy, tmp_path)
    record = SeqIO.read(tmp_path / "gbk" / "A.gbk", "genbank")
    cds = [f for f in record.features if f.type == "CDS"][0]

    assert cds.location.strand == -1
    assert len(cds.location.parts) == 2
    coding = sum(int(p.end) - int(p.start) for p in cds.location.parts)
    assert coding == 3 * (len(cds.qualifiers["translation"][0]) + 1)


def test_an_unspliced_cds_stays_a_single_interval(result, tmp_path):
    write_outputs(result, tmp_path)
    record = SeqIO.read(tmp_path / "gbk" / "A.gbk", "genbank")

    for cds in (f for f in record.features if f.type == "CDS"):
        assert len(cds.location.parts) == 1


def test_exons_survive_the_json_round_trip(result, tmp_path):
    copy = spliced(result)
    write_outputs(copy, tmp_path)

    restored = CorasonResult.model_validate_json(
        (tmp_path / "corason.json").read_text(encoding="utf-8")
    )
    gene = next(c for c in restored.clusters if c.id == "A").genes[0]
    assert gene.is_compound
    assert gene.parts == [(1, 300), (401, 901)]
