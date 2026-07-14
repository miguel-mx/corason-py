"""Console behaviour: what gets printed, where, and in what order."""

from __future__ import annotations

import io
import json

import pytest

from corason.console import Console, RunWarning
from corason.external import ToolInfo


def render(**kwargs) -> tuple[Console, io.StringIO]:
    buf = io.StringIO()
    kwargs.setdefault("force_terminal", False)
    return Console(stream=buf, **kwargs), buf


def lines(buf: io.StringIO) -> list[str]:
    return [line for line in buf.getvalue().splitlines() if line.strip()]


def events(buf: io.StringIO) -> list[dict]:
    return [json.loads(line) for line in buf.getvalue().splitlines() if line.strip()]


class TestStages:
    def test_stage_line_carries_detail_set_during_the_stage(self):
        console, buf = render()
        with console.stage("Finding query homologs") as stage:
            stage.detail("10 genomes", "12 hits")
        assert "[1/5]" in buf.getvalue()
        assert "Finding query homologs" in buf.getvalue()
        assert "10 genomes  ·  12 hits" in buf.getvalue()

    def test_stages_number_themselves(self):
        console, buf = render()
        for title in ("one", "two", "three"):
            with console.stage(title):
                pass
        text = buf.getvalue()
        assert "[1/5]" in text and "[2/5]" in text and "[3/5]" in text

    def test_empty_detail_parts_are_dropped(self):
        console, buf = render()
        with console.stage("work") as stage:
            stage.detail("kept", "", "also kept")
        assert "kept  ·  also kept" in buf.getvalue()

    def test_verbose_appends_timing(self):
        console, buf = render(verbose=True)
        with console.stage("work") as stage:
            stage.detail("done")
        assert "s)" in buf.getvalue()

    def test_timing_is_omitted_without_verbose(self):
        console, buf = render()
        with console.stage("work") as stage:
            stage.detail("done")
        assert "s)" not in buf.getvalue()

    def test_a_failing_stage_is_named_then_reraises(self):
        console, buf = render()
        with pytest.raises(ValueError, match="boom"):
            with console.stage("Detecting core"):
                raise ValueError("boom")
        assert "Detecting core" in buf.getvalue()
        assert "failed" in buf.getvalue()

    def test_a_failing_stage_reports_even_when_quiet(self):
        console, buf = render(quiet=True)
        with pytest.raises(ValueError):
            with console.stage("Detecting core"):
                raise ValueError("boom")
        assert "failed" in buf.getvalue()


class TestWarnings:
    def test_warnings_are_collected_not_printed_immediately(self):
        console, buf = render()
        console.warn("Salinispora", "truncated")
        assert buf.getvalue() == ""
        assert console.warnings == [RunWarning("Salinispora", "truncated", "")]

    def test_warnings_are_replayed_at_the_end(self):
        console, buf = render()
        console.warn("Salinispora", "truncated")
        console.finish(1.0)
        text = buf.getvalue()
        assert "Warnings (1)" in text
        assert "Salinispora" in text and "truncated" in text

    def test_remedy_is_shown_when_present(self):
        console, buf = render()
        console.warn("Nocardia", "no core ortholog", "retry with --core-fraction 0.8")
        console.finish(1.0)
        assert "(retry with --core-fraction 0.8)" in buf.getvalue()

    def test_warnings_precede_the_summary(self):
        """A summary reads differently once you know a cluster was truncated."""
        console, buf = render()
        console.warn("Salinispora", "truncated")
        console.summary([("Clusters", "9 of 12")])
        console.finish(1.0)
        text = buf.getvalue()
        assert text.index("Warnings (1)") < text.index("Summary")

    def test_warnings_are_replayed_exactly_once(self):
        console, buf = render()
        console.warn("Salinispora", "truncated")
        console.summary([("Clusters", "9 of 12")])
        console.finish(1.0)
        assert buf.getvalue().count("Warnings (1)") == 1

    def test_warnings_survive_a_run_that_never_reaches_the_summary(self):
        console, buf = render()
        console.warn("Salinispora", "truncated")
        console.finish(1.0)
        assert "Warnings (1)" in buf.getvalue()

    def test_quiet_suppresses_progress_but_never_warnings(self):
        console, buf = render(quiet=True)
        console.banner("0.1.0", [("Query", "q.faa")])
        with console.stage("work") as stage:
            stage.detail("detail")
        console.warn("Salinispora", "truncated")
        console.summary([("Clusters", "9 of 12")])
        console.finish(1.0)

        text = buf.getvalue()
        assert "Salinispora" in text
        assert "CORASON" not in text
        assert "[1/5]" not in text
        assert "Summary" not in text
        assert "Completed" not in text

    def test_no_warnings_section_when_there_are_none(self):
        console, buf = render()
        console.finish(1.0)
        assert "Warnings" not in buf.getvalue()

    def test_errors_print_immediately_even_when_quiet(self):
        console, buf = render(quiet=True)
        console.error("no reference genome", "check --reference")
        text = buf.getvalue()
        assert "Error: no reference genome" in text
        assert "check --reference" in text


class TestModes:
    def test_non_tty_output_is_timestamped_and_uncolored(self):
        console, buf = render()
        console.banner("0.1.0", [("Query", "q.faa")])
        text = buf.getvalue()
        assert "\x1b[" not in text
        # ISO-8601 UTC prefix, e.g. 2026-07-09T18:34:15.981+00:00
        assert text.splitlines()[0].startswith("20")
        assert "+00:00" in text.splitlines()[0]

    def test_tty_output_is_colored_and_not_timestamped(self):
        console, buf = render(force_terminal=True)
        console.banner("0.1.0", [("Query", "q.faa")])
        text = buf.getvalue()
        assert "\x1b[" in text
        assert "+00:00" not in text

    def test_non_tty_omits_blank_layout_lines(self):
        console, buf = render()
        console.banner("0.1.0", [("Query", "q.faa")])
        assert "" not in buf.getvalue().split("\n")[:-1]

    def test_json_mode_emits_one_object_per_line(self):
        console, buf = render(log_format="json")
        console.banner("0.1.0", [("Query", "q.faa")])
        with console.stage("Finding query homologs") as stage:
            stage.detail("10 genomes", "12 hits")
        console.finish(2.5)

        parsed = events(buf)
        kinds = [e["event"] for e in parsed]
        assert kinds == ["start", "param", "stage", "done"]
        assert all("ts" in e for e in parsed)

    def test_json_stage_event_carries_structured_detail(self):
        console, buf = render(log_format="json")
        with console.stage("Finding query homologs") as stage:
            stage.detail("10 genomes", "12 hits")

        (event,) = events(buf)
        assert event["stage"] == 1
        assert event["title"] == "Finding query homologs"
        assert event["detail"] == ["10 genomes", "12 hits"]
        assert isinstance(event["seconds"], float)

    def test_json_warnings_are_events_not_a_replayed_section(self):
        console, buf = render(log_format="json")
        console.warn("Nocardia", "no core ortholog", "retry with --core-fraction 0.8")
        console.finish(1.0)

        kinds = [e["event"] for e in events(buf)]
        assert kinds == ["warning", "done"]
        warning = events(buf)[0]
        assert warning["scope"] == "Nocardia"
        assert warning["remedy"] == "retry with --core-fraction 0.8"

    def test_json_section_events_are_named(self):
        console, buf = render(log_format="json")
        console.summary([("Clusters", "9 of 12")])
        named = [e for e in events(buf) if e["event"] == "section"]
        assert named and named[0]["name"] == "Summary"

    def test_json_output_is_never_wrapped(self):
        """rich must not fold a long event across lines; jq reads one object per line."""
        console, buf = render(log_format="json")
        console.warn("x" * 400, "y" * 400)
        assert len(buf.getvalue().strip().splitlines()) == 1

    def test_unknown_log_format_is_rejected(self):
        with pytest.raises(ValueError, match="unknown log format"):
            Console(stream=io.StringIO(), log_format="yaml")


class TestBanner:
    def test_backends_table_shows_version_and_location(self):
        console, buf = render()
        console.backends(
            [
                ("search", ToolInfo("BLAST+", "2.17.0+", "/opt/conda/bin/blastp")),
                ("aligner", ToolInfo("pyfamsa", "0.7.0", "in-process")),
            ]
        )
        text = buf.getvalue()
        assert "BLAST+ 2.17.0+" in text
        assert "/opt/conda/bin/blastp" in text
        assert "in-process" in text

    def test_summary_outputs_are_aligned_to_the_longest_path(self):
        console, buf = render()
        console.summary(
            [("Core genes", "3")],
            [("results/report.html", "open in a browser"), ("results/x.json", "machine")],
        )
        printed = [line for line in lines(buf) if "results/" in line]
        notes = [line.index("open in a browser") for line in printed if "open" in line]
        machines = [line.index("machine") for line in printed if "machine" in line]
        assert notes and machines and notes[0] == machines[0]
