"""The command line: argument parsing, legacy aliases, exit codes, stdout discipline.

The pipeline itself is replaced by a stub in most of these, so what is under test is the
translation of arguments into :class:`RunParams` -- and nothing here needs a binary.
"""

from __future__ import annotations

import json
from pathlib import Path

import pytest
from typer.testing import CliRunner

from corason import __version__
from corason.backends import BackendError
from corason.cli import app
from corason.config import DEFAULT_EVALUE, DEFAULT_RADIUS, RunParams
from corason.run import RunOutcome
from corason.steps.context import ContextError
from corason.steps.tree_order import TreeResult

runner = CliRunner()


@pytest.fixture()
def captured(monkeypatch, result):
    """Replace the pipeline with a stub recording the params and console it was handed.

    The banner and the stage lines are printed *inside* ``run()``, so with the pipeline
    stubbed the only thing the CLI itself puts on stdout is the ``--emit-json`` payload.
    What the CLI is responsible for is building the right ``RunParams`` and configuring
    the ``Console`` -- so those are what this captures.
    """
    seen: dict[str, object] = {}

    def stub(params: RunParams, console=None) -> RunOutcome:
        seen["params"] = params
        seen["console"] = console
        # Print something recognisable, so where feedback lands can be observed rather
        # than inferred from which file object the Console happens to hold.
        console.banner("0.0.0", [("Query", params.query.name)])
        return RunOutcome(
            result=result,
            ordering=TreeResult(order=list(result.order), method="core"),
            outputs=[],
        )

    monkeypatch.setattr("corason.cli.run_pipeline", stub)
    return seen


def invoke(*args: str):
    return runner.invoke(app, list(args))


def base(tmp_path: Path, data_dir: Path) -> list[str]:
    return [
        "run",
        "--query", str(data_dir / "query.faa"),
        "--genomes", str(data_dir / "genomes_gbk"),
        "--reference", "501926",
        "--out", str(tmp_path / "out"),
    ]


# ---------------------------------------------------------------------------
# the basics
# ---------------------------------------------------------------------------


def test_version():
    result = invoke("--version")
    assert result.exit_code == 0
    assert __version__ in result.stdout


def test_bare_invocation_shows_help():
    """`no_args_is_help` prints usage; click exits 2, treating "no command" as misuse."""
    result = invoke()
    assert "Usage:" in result.output
    assert result.exit_code == 2


def test_run_help_lists_the_contract_flags():
    out = invoke("run", "--help").stdout
    for flag in ("--query", "--genomes", "--reference", "--out", "--core-fraction"):
        assert flag in out


def test_missing_required_arguments_is_a_usage_error():
    assert invoke("run").exit_code == 2


# ---------------------------------------------------------------------------
# arguments become RunParams
# ---------------------------------------------------------------------------


def test_a_plain_run_reaches_the_pipeline(captured, tmp_path, data_dir):
    result = invoke(*base(tmp_path, data_dir))
    assert result.exit_code == 0, result.output

    params = captured["params"]
    assert params.reference == "501926"
    assert params.query.name == "query.faa"
    assert params.out == tmp_path / "out"


def test_defaults_come_from_the_config_module(captured, tmp_path, data_dir):
    invoke(*base(tmp_path, data_dir))
    params = captured["params"]

    assert params.evalue == DEFAULT_EVALUE
    assert params.radius == DEFAULT_RADIUS
    assert params.threads == 1


def test_thresholds_are_passed_through(captured, tmp_path, data_dir):
    invoke(
        *base(tmp_path, data_dir),
        "--core-fraction", "0.8",
        "--min-shared-families", "3",
        "--e-cluster", "1e-5",
        "--threads", "4",
    )
    params = captured["params"]

    assert params.core_fraction == 0.8
    assert params.min_shared_families == 3
    assert params.e_cluster == 1e-5
    assert params.threads == 4


def test_genomes_can_be_repeated(captured, tmp_path, data_dir):
    invoke(
        "run",
        "-q", str(data_dir / "query.faa"),
        "-g", str(data_dir / "genomes_gbk" / "501926.gbk"),
        "-g", str(data_dir / "genomes_gbk" / "501890.gbk"),
        "-s", "501926",
        "-o", str(tmp_path / "out"),
    )
    assert len(captured["params"].genomes) == 2


# ---------------------------------------------------------------------------
# the published tutorial keeps working
# ---------------------------------------------------------------------------


def test_the_legacy_spellings_are_accepted(captured, tmp_path, data_dir):
    """`corason.pl -q ctg2_515.query -rast_ids Example.Ids -s 501926`"""
    result = invoke(
        "run",
        "-q", str(data_dir / "query.faa"),
        "-g", str(data_dir / "genomes_rast"),
        "--rast_ids", str(data_dir / "names.tsv"),
        "-s", "501926",
        "--e_value", "1e-10",
        "--cluster_radio", "6",
        "--e_cluster", "1e-4",
        "--e_core", "1e-4",
        "-o", str(tmp_path / "out"),
    )
    assert result.exit_code == 0, result.output

    params = captured["params"]
    assert params.names is not None and params.names.name == "names.tsv"
    assert params.evalue == 1e-10
    assert params.radius == 6  # --cluster_radio
    assert params.e_cluster == 1e-4
    assert params.e_core == 1e-4


def test_special_org_is_an_alias_for_reference(captured, tmp_path, data_dir):
    invoke(
        "run",
        "-q", str(data_dir / "query.faa"),
        "-g", str(data_dir / "genomes_gbk"),
        "--special_org", "501926",
        "-o", str(tmp_path / "out"),
    )
    assert captured["params"].reference == "501926"


def test_the_removed_list_flag_is_rejected(tmp_path, data_dir):
    """`--list 1,2,4:6` never worked: makeDB() opened GENOMES/4.faa."""
    result = invoke(*base(tmp_path, data_dir), "--list", "1,2")
    assert result.exit_code == 2


# ---------------------------------------------------------------------------
# backend selection
# ---------------------------------------------------------------------------


def test_a_preset_selects_all_four_backends(captured, tmp_path, data_dir):
    invoke(*base(tmp_path, data_dir), "--preset", "legacy")
    params = captured["params"]

    assert (params.aligner, params.trim, params.tree) == ("muscle", "gblocks", "fasttree")


def test_an_explicit_backend_overrides_the_preset(captured, tmp_path, data_dir):
    invoke(*base(tmp_path, data_dir), "--preset", "legacy", "--tree", "nj")
    params = captured["params"]

    assert params.aligner == "muscle"  # from the preset
    assert params.tree == "nj"  # from the flag


def test_an_unknown_preset_is_an_argument_error(tmp_path, data_dir):
    result = invoke(*base(tmp_path, data_dir), "--preset", "bogus")
    assert result.exit_code == 2
    assert "unknown preset" in result.output


def test_an_unknown_backend_is_an_argument_error(tmp_path, data_dir):
    result = invoke(*base(tmp_path, data_dir), "--tree", "bogus")
    assert result.exit_code == 2


# ---------------------------------------------------------------------------
# failure
# ---------------------------------------------------------------------------


def test_a_missing_query_file_is_reported_before_anything_runs(tmp_path, data_dir):
    result = invoke(
        "run",
        "-q", str(tmp_path / "absent.faa"),
        "-g", str(data_dir / "genomes_gbk"),
        "-s", "501926",
        "-o", str(tmp_path / "out"),
    )
    assert result.exit_code == 2
    assert "no such file" in result.output


def test_an_invalid_threshold_names_the_field(tmp_path, data_dir):
    result = invoke(*base(tmp_path, data_dir), "--e-value", "0")
    assert result.exit_code == 2
    assert "evalue" in result.output
    assert "greater than 0" in result.output


def test_a_pipeline_error_exits_one_with_its_remedy(monkeypatch, tmp_path, data_dir):
    def boom(params, console=None):
        raise ContextError("the query has no homolog; raise --e_value")

    monkeypatch.setattr("corason.cli.run_pipeline", boom)
    result = invoke(*base(tmp_path, data_dir))

    assert result.exit_code == 1
    assert "raise --e_value" in result.output


def test_a_missing_binary_is_an_error_not_a_traceback(monkeypatch, tmp_path, data_dir):
    """ToolNotFound is a bare RuntimeError, not a BackendError. It must still be caught."""
    from corason.external import ToolNotFound

    def boom(params, console=None):
        raise ToolNotFound("'makeblastdb' not found on PATH. Install it with conda.")

    monkeypatch.setattr("corason.cli.run_pipeline", boom)
    result = invoke(*base(tmp_path, data_dir))

    assert result.exit_code == 1
    assert "not found on PATH" in result.output
    assert "Traceback" not in result.output


def test_a_programming_error_is_not_swallowed(monkeypatch, tmp_path, data_dir):
    def boom(params, console=None):
        raise KeyError("this is a bug")

    monkeypatch.setattr("corason.cli.run_pipeline", boom)
    result = invoke(*base(tmp_path, data_dir))

    assert result.exit_code != 0
    assert isinstance(result.exception, KeyError)


def test_a_backend_error_during_the_run_exits_one(monkeypatch, tmp_path, data_dir):
    def boom(params, console=None):
        raise BackendError("FastTree produced no tree")

    monkeypatch.setattr("corason.cli.run_pipeline", boom)
    assert invoke(*base(tmp_path, data_dir)).exit_code == 1


# ---------------------------------------------------------------------------
# stdout discipline
# ---------------------------------------------------------------------------


def test_emit_json_puts_the_result_on_stdout(captured, tmp_path, data_dir, result):
    completed = invoke(*base(tmp_path, data_dir), "--emit-json", "--quiet")
    assert completed.exit_code == 0

    document = json.loads(completed.stdout)
    assert document["order"] == result.order
    assert document["order_method"] == result.order_method


def test_progress_goes_to_stdout_by_default(captured, tmp_path, data_dir):
    completed = invoke(*base(tmp_path, data_dir))
    assert "CORASON" in completed.stdout


def test_emit_json_moves_progress_off_stdout(captured, tmp_path, data_dir):
    """`corason run ... --emit-json | jq` must see only the document."""
    completed = invoke(*base(tmp_path, data_dir), "--emit-json")

    assert "CORASON" not in completed.stdout  # the banner went to stderr
    json.loads(completed.stdout)  # and what is left parses whole


def test_quiet_and_verbose_reach_the_console(captured, tmp_path, data_dir):
    invoke(*base(tmp_path, data_dir), "--quiet")
    assert captured["console"].quiet is True

    invoke(*base(tmp_path, data_dir), "--verbose")
    assert captured["console"].verbose is True


def test_quiet_suppresses_the_banner(captured, tmp_path, data_dir):
    loud = invoke(*base(tmp_path, data_dir))
    hushed = invoke(*base(tmp_path, data_dir), "--quiet")

    assert "CORASON" in loud.stdout
    assert "CORASON" not in hushed.stdout


def test_log_format_reaches_the_console(captured, tmp_path, data_dir):
    invoke(*base(tmp_path, data_dir), "--log-format", "json")
    assert captured["console"].log_format == "json"
