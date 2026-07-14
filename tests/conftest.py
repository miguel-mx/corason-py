from __future__ import annotations

from pathlib import Path

import networkx as nx
import pytest
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import SeqFeature
from Bio.SeqRecord import SeqRecord

from corason.backends import Alignment, Database, Sequence
from corason.config import RunParams
from corason.console import RunWarning
from corason.external import ToolInfo
from corason.models import Cluster, ClusterGene, Gene, GeneFamily, OrthoGroup, OrthoMember
from corason.report.result import build_result
from corason.steps.context import ContextResult
from corason.steps.filter import FilterResult
from corason.steps.orthogroups import OrthoGroupResult
from corason.steps.tree_order import Block, TreeResult

DATA = Path(__file__).parent / "data"

# The genome the query protein was drawn from, and the locus_tag of the query gene
# itself (a GCN5-related N-acetyltransferase). Established by BLAST in
# tools/make_fixture.py -- note it is peg.231, not the peg.515 that the query
# filename ctg2_515 might suggest.
REFERENCE_ID = "501926"
QUERY_GENE_ID = "fig|6666666.279397.peg.231"

# CDS counts per fixture genome, and the index of the query homolog within its contig.
FIXTURE = {
    "501926": {"n_cds": 36, "hit_index": 5},   # left-truncated: hit near contig start
    "501890": {"n_cds": 61, "hit_index": 30},  # full symmetric window
    "501861": {"n_cds": 3, "hit_index": 1},    # heavily truncated: 3-CDS contig
}


@pytest.fixture(scope="session")
def data_dir() -> Path:
    return DATA


@pytest.fixture(scope="session")
def rast_dir() -> Path:
    return DATA / "genomes_rast"


@pytest.fixture(scope="session")
def gbk_dir() -> Path:
    return DATA / "genomes_gbk"


@pytest.fixture(scope="session")
def names_file() -> Path:
    return DATA / "names.tsv"


@pytest.fixture(scope="session")
def query_file() -> Path:
    return DATA / "query.faa"


# ---------------------------------------------------------------------------
# A complete, minimal run through all four stages, for the report-layer tests.
# ---------------------------------------------------------------------------


def report_gene(gene_id: str, index: int) -> Gene:
    return Gene(
        id=gene_id,
        contig="contig_1",
        index=index,
        start=index * 1000,
        end=index * 1000 + 900,
        strand=1,
        product=f"product of {gene_id}",
        translation="MKVLA",
    )


def report_cluster(
    cluster_id: str, *, reference: bool = False, families=(1, None, 2)
) -> Cluster:
    genes = [
        ClusterGene(
            gene=report_gene(f"{cluster_id}_g{i}", i),
            family=family,
            identity=80.0 if family else 0.0,
            is_anchor=(i == 0),
        )
        for i, family in enumerate(families)
    ]
    return Cluster(
        id=cluster_id,
        label=f"Organism {cluster_id}",
        genome_id=cluster_id,
        organism=f"Organism {cluster_id}",
        contig="contig_1",
        genes=genes,
        anchor_id=f"{cluster_id}_g0",
        query_identity=91.5,
        query_evalue=1e-40,
        query_bitscore=300.0,
        is_reference=reference,
    )


@pytest.fixture()
def result(tmp_path, query_file, gbk_dir):
    """A `CorasonResult` for a two-cluster run whose row order is B before A."""
    params = RunParams(
        query=query_file, genomes=[gbk_dir], reference="A", out=tmp_path / "out"
    )
    ref = report_cluster("A", reference=True)
    other = report_cluster("B")
    dropped = report_cluster("C", families=(1,))

    context = ContextResult(
        query=Sequence("ctg2_515", "MKVLAWWYY"),
        clusters=[ref, other, dropped],
        reference_cluster=ref,
        families={
            1: GeneFamily(id=1, reference_gene_id="A_g0", product="acetyltransferase"),
            2: GeneFamily(id=2, reference_gene_id="A_g2", product="CoA ligase"),
        },
        database=Database(path=tmp_path / "db", backend="fake", ids={}),
    )
    filtered = FilterResult(
        kept=[ref, other],
        dropped=[dropped],
        shared_counts={"A": 1, "B": 1, "C": 0},
        frequency={1: 2, 2: 2},
        threshold=1,
    )
    group = OrthoGroup(
        id=1,
        members=[
            OrthoMember("A", ref.genes[0].gene),
            OrthoMember("B", other.genes[0].gene),
        ],
    )
    ortho = OrthoGroupResult(
        groups=[group],
        core=[group],
        paralogous=[],
        graph=nx.Graph([("A::A_g0", "B::B_g0")]),
        required_clusters=2,
        n_clusters=2,
    )
    ordering = TreeResult(
        order=["B", "A"],
        method="core",
        newick="(Organism_B:0.1,Organism_A:0.2);",
        tip_labels={"Organism_B": "B", "Organism_A": "A"},
        supermatrix=Alignment(
            [Sequence("Organism_A", "MKVLA"), Sequence("Organism_B", "MKVLA")]
        ),
        blocks=[Block(group_id=1, columns=5, columns_before_trim=7, clusters_present=2)],
    )
    return build_result(
        params=params,
        context=context,
        filtered=filtered,
        ortho=ortho,
        ordering=ordering,
        backends={"search": ToolInfo("BLAST+", "2.16.0", "/usr/bin/blastp")},
        warnings=[RunWarning("Organism C", "dropped", "lower --min-shared-families")],
        n_genomes=3,
    )


def write_genbank(
    path: Path,
    features: list[SeqFeature],
    sequence: Seq | None = None,
    length: int = 300,
    organism: str = "Testus organism",
) -> Path:
    """Write a single-record GenBank file for a targeted parser test.

    ``sequence=None`` produces a record with an *undefined* sequence, as GenBank
    files that carry only a CONTIG line do.
    """
    seq = sequence if sequence is not None else Seq(None, length=length)
    record = SeqRecord(
        seq,
        id="TEST0001.1",
        name="TEST0001",
        description=f"{organism} test contig",
        annotations={
            "molecule_type": "DNA",
            "organism": organism,
            "topology": "linear",
            "data_file_division": "BCT",
        },
    )
    record.features.extend(features)
    SeqIO.write(record, path, "genbank")
    return path
