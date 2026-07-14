"""RunParams: defaults, validation, and preset resolution."""

from __future__ import annotations

from pathlib import Path

import pytest
from pydantic import ValidationError

from corason.backends import (
    ALIGN_CHOICES,
    PRESETS,
    SEARCH_CHOICES,
    TREE_CHOICES,
    TRIM_CHOICES,
    BackendError,
)
from corason.config import (
    DEFAULT_CORE_FRACTION,
    DEFAULT_E_CLUSTER,
    DEFAULT_E_CORE,
    DEFAULT_EVALUE,
    DEFAULT_MIN_SHARED_FAMILIES,
    DEFAULT_RADIUS,
    AlignChoice,
    RunParams,
    SearchChoice,
    TreeChoice,
    TrimChoice,
)


@pytest.fixture
def base(query_file: Path, gbk_dir: Path, tmp_path: Path) -> dict:
    return {
        "query": query_file,
        "genomes": [gbk_dir],
        "reference": "501926",
        "out": tmp_path / "results",
    }


def literal_values(annotation) -> set[str]:
    return set(annotation.__args__)


class TestDefaults:
    def test_perl_defaults_are_preserved(self, base):
        params = RunParams(**base)
        assert params.evalue == DEFAULT_EVALUE == 1e-15
        assert params.e_cluster == DEFAULT_E_CLUSTER == 1e-3
        assert params.e_core == DEFAULT_E_CORE == 1e-3
        assert params.radius == DEFAULT_RADIUS == 10
        assert params.min_bitscore == 0.0

    def test_core_fraction_defaults_to_the_perls_all_clusters_rule(self, base):
        assert RunParams(**base).core_fraction == DEFAULT_CORE_FRACTION == 1.0

    def test_min_shared_families_is_the_threshold_the_perl_comment_claimed(self, base):
        """The Perl asked for >= 3 distinct column-4 values, counting 0 and 1."""
        assert RunParams(**base).min_shared_families == DEFAULT_MIN_SHARED_FAMILIES == 2

    def test_params_are_frozen(self, base):
        params = RunParams(**base)
        with pytest.raises(ValidationError):
            params.radius = 5

    def test_unknown_fields_are_rejected(self, base):
        # `rescale` was a real Perl flag; a typo'd or dropped option must not be ignored.
        with pytest.raises(ValidationError):
            RunParams(**base, rescale=85000)


class TestValidation:
    @pytest.mark.parametrize("field", ["evalue", "e_cluster", "e_core"])
    def test_evalues_must_be_positive(self, base, field):
        # The Perl tested `if ($e_value < 0)`, admitting 0 -- which BLAST later rejects.
        with pytest.raises(ValidationError, match="greater than 0"):
            RunParams(**base, **{field: 0.0})

    def test_radius_must_be_at_least_one(self, base):
        with pytest.raises(ValidationError, match="at least 1"):
            RunParams(**base, radius=0)

    def test_bitscore_may_be_zero_but_not_negative(self, base):
        assert RunParams(**base, min_bitscore=0.0).min_bitscore == 0.0
        with pytest.raises(ValidationError, match="cannot be negative"):
            RunParams(**base, min_bitscore=-1.0)

    @pytest.mark.parametrize("value", [0.0, 1.5, -0.2])
    def test_core_fraction_must_lie_in_the_unit_interval(self, base, value):
        with pytest.raises(ValidationError, match=r"\(0, 1\]"):
            RunParams(**base, core_fraction=value)

    def test_core_fraction_of_one_is_allowed(self, base):
        assert RunParams(**base, core_fraction=1.0).core_fraction == 1.0

    def test_min_shared_families_may_be_zero(self, base):
        """Zero disables the filter; negative is meaningless."""
        assert RunParams(**base, min_shared_families=0).min_shared_families == 0
        with pytest.raises(ValidationError, match="cannot be negative"):
            RunParams(**base, min_shared_families=-1)

    def test_threads_must_be_positive(self, base):
        with pytest.raises(ValidationError, match="at least 1"):
            RunParams(**base, threads=0)

    def test_unknown_trim_method_is_rejected(self, base):
        with pytest.raises(ValidationError, match="unknown trimAl method"):
            RunParams(**base, trim_method="aggressive")

    def test_genomes_may_not_be_empty(self, base):
        base["genomes"] = []
        with pytest.raises(ValidationError):
            RunParams(**base)


class TestInputExistence:
    def test_missing_query_is_caught_before_any_backend_is_probed(self, base):
        base["query"] = Path("/nonexistent/q.faa")
        with pytest.raises(ValidationError, match="no such file"):
            RunParams(**base)

    def test_missing_genome_path_is_caught(self, base):
        base["genomes"] = [Path("/nonexistent/genomes")]
        with pytest.raises(ValidationError, match="no such file or directory"):
            RunParams(**base)

    def test_missing_names_file_is_caught(self, base):
        with pytest.raises(ValidationError, match="no such file"):
            RunParams(**base, names=Path("/nonexistent/names.tsv"))

    def test_names_file_is_optional(self, base):
        assert RunParams(**base).names is None

    def test_out_directory_need_not_exist(self, base):
        params = RunParams(**base)
        assert not params.out.exists()


class TestPresets:
    def test_build_defaults_to_the_default_preset(self, base):
        params = RunParams.build(**base)
        assert (params.search, params.aligner, params.trim, params.tree) == (
            "blast",
            "pyfamsa",
            "trimal",
            "fasttree",
        )

    def test_legacy_preset_selects_the_2019_toolchain(self, base):
        params = RunParams.build(preset="legacy", **base)
        assert (params.aligner, params.trim, params.tree) == ("muscle", "gblocks", "fasttree")

    def test_pure_python_preset_needs_no_binary_but_blast(self, base):
        params = RunParams.build(preset="pure-python", **base)
        assert (params.aligner, params.trim, params.tree) == ("pyfamsa", "trimal", "nj")

    def test_explicit_flag_overrides_the_preset(self, base):
        """`--preset legacy --tree nj` must be distinguishable from `--preset legacy`."""
        params = RunParams.build(preset="legacy", tree="nj", **base)
        assert params.tree == "nj"
        assert params.aligner == "muscle"  # the rest of the preset survives

    def test_none_means_not_given_on_the_command_line(self, base):
        params = RunParams.build(preset="legacy", tree=None, **base)
        assert params.tree == "fasttree"

    def test_unknown_preset_is_rejected_with_the_valid_names(self, base):
        with pytest.raises(BackendError, match="unknown preset 'turbo'.*default"):
            RunParams.build(preset="turbo", **base)

    def test_preset_equivalent_names_a_matching_selection(self, base):
        assert RunParams.build(**base).preset_equivalent == "default"
        assert RunParams.build(preset="legacy", **base).preset_equivalent == "legacy"

    def test_preset_equivalent_is_none_for_a_custom_mix(self, base):
        params = RunParams.build(preset="legacy", tree="nj", **base)
        assert params.preset_equivalent is None


class TestChoicesStayInSyncWithBackends:
    """config declares Literals for typer; backends declares tuples. They must agree."""

    def test_search_choices_agree(self):
        assert literal_values(SearchChoice) == set(SEARCH_CHOICES)

    def test_align_choices_agree(self):
        assert literal_values(AlignChoice) == set(ALIGN_CHOICES)

    def test_trim_choices_agree(self):
        assert literal_values(TrimChoice) == set(TRIM_CHOICES)

    def test_tree_choices_agree(self):
        assert literal_values(TreeChoice) == set(TREE_CHOICES)

    def test_every_preset_names_valid_backends(self):
        for name, preset in PRESETS.items():
            assert preset["search"] in SEARCH_CHOICES, name
            assert preset["aligner"] in ALIGN_CHOICES, name
            assert preset["trim"] in TRIM_CHOICES, name
            assert preset["tree"] in TREE_CHOICES, name
