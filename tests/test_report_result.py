"""``CorasonResult``: the canonical result, and the one place coordinates are converted."""

from __future__ import annotations

import json

import pytest

from corason.report.colors import NO_FAMILY_FILL, fill_for
from corason.report.result import CorasonResult


# ---------------------------------------------------------------------------
# shape
# ---------------------------------------------------------------------------


def test_only_surviving_clusters_are_reported(result):
    assert [c.id for c in result.clusters] == ["A", "B"]
    assert [d.cluster_id for d in result.dropped] == ["C"]


def test_the_dropped_cluster_keeps_its_shared_count(result):
    assert result.dropped[0].shared_families == 0
    assert result.dropped[0].organism == "Organism C"


def test_order_is_carried_and_resolvable(result):
    assert result.order == ["B", "A"]
    assert [c.id for c in result.ordered_clusters()] == ["B", "A"]
    assert result.cluster("A").is_reference


def test_an_unknown_cluster_id_raises(result):
    with pytest.raises(KeyError):
        result.cluster("nope")


def test_stats_summarise_the_run(result):
    assert result.stats.genomes == 3
    assert result.stats.clusters_found == 3
    assert result.stats.clusters_kept == 2
    assert result.stats.clusters_dropped == 1
    assert result.stats.core_orthogroups == 1
    assert result.stats.gene_families == 2
    assert result.stats.supermatrix_columns == 5


def test_families_carry_their_frequency_and_colour(result):
    by_id = {f.id: f for f in result.families}
    assert by_id[1].frequency == 2
    assert by_id[1].product == "acetyltransferase"
    assert by_id[1].fill == fill_for(1)
    assert by_id[1].fill != by_id[2].fill


def test_core_groups_map_cluster_to_gene(result):
    assert result.core[0].members == {"A": "A_g0", "B": "B_g0"}


def test_blocks_are_reported(result):
    assert result.blocks[0].columns == 5
    assert result.blocks[0].columns_before_trim == 7


def test_backends_and_warnings_are_recorded(result):
    assert result.backends["search"].name == "BLAST+"
    assert result.backends["search"].version == "2.16.0"
    assert result.warnings[0].scope == "Organism C"
    assert result.warnings[0].remedy == "lower --min-shared-families"


def test_params_are_json_ready(result):
    assert isinstance(result.params["query"], str)
    assert result.params["radius"] == 10


# ---------------------------------------------------------------------------
# coordinates: the one conversion point
# ---------------------------------------------------------------------------


def test_gene_coordinates_become_one_based_inclusive(result):
    """Internally [start, end); emitted as GenBank's 1-based inclusive."""
    gene = result.cluster("A").genes[0]
    assert (gene.start, gene.end) == (1, 900)  # from Gene(start=0, end=900)


def test_the_second_gene_converts_too(result):
    gene = result.cluster("A").genes[1]
    assert (gene.start, gene.end) == (1001, 1900)


def test_cluster_extent_is_one_based_inclusive(result):
    cluster = result.cluster("A")
    assert (cluster.start, cluster.end) == (1, 2900)


def test_the_emitted_length_matches_the_internal_length(result):
    gene = result.cluster("A").genes[0]
    assert gene.end - gene.start + 1 == 900  # Gene.length


# ---------------------------------------------------------------------------
# colours
# ---------------------------------------------------------------------------


def test_a_gene_without_a_family_is_grey_and_solid(result):
    gene = result.cluster("A").genes[1]
    assert gene.family is None
    assert gene.fill == NO_FAMILY_FILL
    assert gene.opacity == 1.0  # not a ghost


def test_a_gene_with_a_family_is_coloured_by_it(result):
    gene = result.cluster("A").genes[0]
    assert gene.fill == fill_for(1)
    assert 0.0 < gene.opacity <= 1.0


def test_the_anchor_is_flagged(result):
    assert result.cluster("A").genes[0].is_anchor
    assert not result.cluster("A").genes[1].is_anchor


def test_genes_carry_their_protein(result):
    assert result.cluster("A").genes[0].translation == "MKVLA"


# ---------------------------------------------------------------------------
# serialization
# ---------------------------------------------------------------------------


def test_model_dump_json_round_trips(result):
    payload = result.model_dump_json()
    restored = CorasonResult.model_validate_json(payload)
    assert restored == result


def test_the_json_is_a_plain_document(result):
    document = json.loads(result.model_dump_json())
    assert document["order"] == ["B", "A"]
    assert document["clusters"][0]["genes"][0]["fill"].startswith("#")
    assert document["order_method"] == "core"


def test_the_result_is_frozen(result):
    with pytest.raises(Exception):
        result.order_method = "anchor"
