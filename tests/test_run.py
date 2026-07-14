"""`run(params)` -- the whole pipeline as one library call.

The end-to-end tests need BLAST+; they use ``--tree nj`` so FastTree is not also required.
"""

from __future__ import annotations

import io
import re
import shutil
from pathlib import Path

import pytest

from corason.config import RunParams
from corason.console import Console
from corason.run import PIPELINE_ERRORS, _workdir, run
from corason.steps.filter import FilterError

needs_blast = pytest.mark.skipif(
    not (shutil.which("blastp") and shutil.which("makeblastdb")),
    reason="BLAST+ not on PATH",
)


def params_for(tmp_path: Path, data_dir: Path, **kw) -> RunParams:
    base = {
        "query": data_dir / "query.faa",
        "genomes": [data_dir / "genomes_gbk"],
        "reference": "501926",
        "out": tmp_path / "results",
        "min_shared_families": 1,
        "tree": "nj",
    }
    base.update(kw)
    return RunParams.build(**base)


def quiet_console() -> tuple[Console, io.StringIO]:
    stream = io.StringIO()
    return Console(stream=stream, force_terminal=False), stream


# ---------------------------------------------------------------------------
# scaffolding
# ---------------------------------------------------------------------------


def test_the_scratch_directory_is_removed(tmp_path, data_dir):
    params = params_for(tmp_path, data_dir)
    with _workdir(params) as work:
        assert work.is_dir()
        (work / "blast.db").write_text("x")
        remembered = work
    assert not remembered.exists()


def test_keep_work_puts_the_scratch_inside_the_output(tmp_path, data_dir):
    params = params_for(tmp_path, data_dir, keep_work=True)
    with _workdir(params) as work:
        (work / "blast.db").write_text("x")
    assert work == params.out / "work"
    assert (work / "blast.db").is_file()


def test_tool_errors_are_treated_as_user_errors():
    """A missing binary must reach the CLI's handler, not the traceback printer."""
    from corason.external import ToolError, ToolNotFound, ToolTimeout

    for error in (ToolNotFound, ToolError, ToolTimeout):
        assert issubclass(error, PIPELINE_ERRORS)


def test_every_pipeline_error_is_an_exception_class():
    assert all(issubclass(e, Exception) for e in PIPELINE_ERRORS)


# ---------------------------------------------------------------------------
# a whole run
# ---------------------------------------------------------------------------


@needs_blast
def test_a_complete_run_writes_every_artifact(tmp_path, data_dir):
    params = params_for(tmp_path, data_dir)
    console, _ = quiet_console()

    outcome = run(params, console)
    out = params.out

    for name in ("report.html", "corason.json", "params.json", "clusters.tsv", "tree.newick"):
        assert (out / name).is_file(), name
    assert (out / "gbk").is_dir()
    assert (out / "core" / "supermatrix.faa").is_file()
    assert not (out / "work").exists()  # scratch removed

    paths = [Path(p).name for p, _ in outcome.outputs]
    assert "report.html" in paths


@needs_blast
def test_the_result_describes_the_fixture(tmp_path, data_dir):
    outcome = run(params_for(tmp_path, data_dir), quiet_console()[0])
    result = outcome.result

    assert result.stats.genomes == 3
    assert result.stats.clusters_kept == 3
    assert result.stats.clusters_found == 3
    assert result.reference_cluster_id.startswith("501926__")
    assert len(result.order) == 3
    assert set(result.order) == {c.id for c in result.clusters}


@needs_blast
def test_the_core_path_is_taken_and_a_tree_is_built(tmp_path, data_dir):
    outcome = run(params_for(tmp_path, data_dir), quiet_console()[0])

    assert outcome.result.order_method == "core"
    assert outcome.result.newick
    assert outcome.result.tip_labels
    assert outcome.ordering.columns > 0


@needs_blast
def test_the_tips_of_the_tree_map_back_to_the_clusters(tmp_path, data_dir):
    outcome = run(params_for(tmp_path, data_dir), quiet_console()[0])
    result = outcome.result

    assert set(result.tip_labels.values()) == set(result.order)


@needs_blast
def test_five_stages_are_reported(tmp_path, data_dir):
    console, stream = quiet_console()
    run(params_for(tmp_path, data_dir), console)

    stages = re.findall(r"\[(\d)/5\]", stream.getvalue())
    assert stages == ["1", "2", "3", "4", "5"]


@needs_blast
def test_the_summary_lists_the_written_files(tmp_path, data_dir):
    console, stream = quiet_console()
    run(params_for(tmp_path, data_dir), console)
    text = stream.getvalue()

    assert "Summary" in text
    assert "report.html" in text
    assert "Completed in" in text


@needs_blast
def test_warnings_are_collected_and_replayed(tmp_path, data_dir):
    """Two of the three fixture genomes are truncated against short contigs."""
    console, stream = quiet_console()
    run(params_for(tmp_path, data_dir), console)

    assert console.warnings
    assert "Warnings" in stream.getvalue()
    assert any("truncated" in w.message for w in console.warnings)


@needs_blast
def test_the_warnings_reach_the_result(tmp_path, data_dir):
    outcome = run(params_for(tmp_path, data_dir), quiet_console()[0])
    assert outcome.result.warnings
    assert any("truncated" in w.message for w in outcome.result.warnings)


@needs_blast
def test_keep_work_leaves_the_blast_database(tmp_path, data_dir):
    params = params_for(tmp_path, data_dir, keep_work=True)
    run(params, quiet_console()[0])

    work = params.out / "work"
    assert work.is_dir()
    assert any(work.iterdir())


@needs_blast
def test_run_is_reproducible(tmp_path, data_dir):
    """Same input, same figure: no unseeded rand(), no Perl hash iteration order."""
    first = run(params_for(tmp_path / "a", data_dir), quiet_console()[0]).result
    second = run(params_for(tmp_path / "b", data_dir), quiet_console()[0]).result

    assert first.order == second.order
    assert first.newick == second.newick
    assert [(f.id, f.fill) for f in first.families] == [
        (f.id, f.fill) for f in second.families
    ]


@needs_blast
def test_an_impossible_threshold_raises_a_pipeline_error(tmp_path, data_dir):
    params = params_for(tmp_path, data_dir, min_shared_families=99)
    with pytest.raises(FilterError, match="--min-shared-families"):
        run(params, quiet_console()[0])


@needs_blast
def test_a_failing_stage_is_named_before_it_raises(tmp_path, data_dir):
    console, stream = quiet_console()
    with pytest.raises(FilterError):
        run(params_for(tmp_path, data_dir, min_shared_families=99), console)

    assert "[3/5]" in stream.getvalue()
    assert "failed" in stream.getvalue()


@needs_blast
def test_the_rast_loader_produces_the_same_clusters(tmp_path, data_dir):
    """GenBank and RAST are two spellings of the same genomes."""
    gbk = run(params_for(tmp_path / "gbk", data_dir), quiet_console()[0]).result
    rast = run(
        params_for(
            tmp_path / "rast",
            data_dir,
            genomes=[data_dir / "genomes_rast"],
            names=data_dir / "names.tsv",
        ),
        quiet_console()[0],
    ).result

    assert gbk.stats.clusters_kept == rast.stats.clusters_kept
    assert {c.organism for c in gbk.clusters} == {c.organism for c in rast.clusters}
