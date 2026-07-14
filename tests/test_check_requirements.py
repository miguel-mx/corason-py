"""tools/check_requirements.py: the preflight check.

The script is deliberately not part of the ``corason`` package -- it must be able to
report that ``corason`` is not installed -- so it is loaded here by path rather than
imported. Everything below runs without a single external binary present.
"""

from __future__ import annotations

import ast
import importlib.util
import json
import sys
import time
from pathlib import Path

import pytest

from corason.backends import (
    ALIGN_CHOICES,
    PRESETS,
    SEARCH_CHOICES,
    TREE_CHOICES,
    TRIM_CHOICES,
)

ROOT = Path(__file__).resolve().parent.parent
SCRIPT = ROOT / "tools" / "check_requirements.py"


def load_script():
    spec = importlib.util.spec_from_file_location("_check_requirements", SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


check = load_script()


# Which external binaries each backend needs. The empty lists are the point: pyfamsa,
# trimal and nj are wheels, so a preset built only from them needs nothing but BLAST+.
# This is the one hand-maintained table left, and the coverage test below fails the
# moment a new backend is added without being classified here.
BINARIES = {
    "search": {"blast": ["makeblastdb", "blastp"], "diamond": ["diamond"]},
    "aligner": {"pyfamsa": [], "muscle": ["muscle"]},
    "trim": {"trimal": [], "gblocks": ["Gblocks"], "none": []},
    "tree": {"fasttree": ["FastTree"], "nj": []},
}


def binaries_for(preset: dict[str, str]) -> set[str]:
    return {name for slot, choice in preset.items() for name in BINARIES[slot][choice]}


def tool_names() -> list[str]:
    return [name for name, _, _, _ in check.TOOLS]


def imported_roots() -> set[str]:
    """Top-level package of every import in the script, including nested ones."""
    roots = set()
    for node in ast.walk(ast.parse(SCRIPT.read_text())):
        if isinstance(node, ast.Import):
            roots.update(alias.name.split(".")[0] for alias in node.names)
        elif isinstance(node, ast.ImportFrom) and node.level == 0 and node.module:
            roots.add(node.module.split(".")[0])
    return roots


def make_check(name: str, status: str) -> object:
    return check.Check(name, status)


# ---------------------------------------------------------------------------
# the two contracts the module docstring promises
# ---------------------------------------------------------------------------


class TestStandardLibraryOnly:
    """A preflight check that imports pydantic dies on the machine it exists to diagnose."""

    def test_the_script_imports_nothing_outside_the_standard_library(self):
        assert imported_roots(), "no imports found -- did the parse silently fail?"
        assert imported_roots() <= set(sys.stdlib_module_names)

    def test_it_never_imports_corason(self):
        # It reports on corason by reading distribution metadata, never by importing it.
        # Implied by the test above, but this is the import that would actually be tempting.
        assert "corason" not in imported_roots()


class TestGblocksIsNeverExecuted:
    """Gblocks has no version flag and drops into an interactive menu that re-prompts on EOF."""

    def test_gblocks_has_no_probe_arguments(self):
        argument_sets = {name: args for name, args, _, _ in check.TOOLS}
        assert argument_sets["Gblocks"] == []

    def test_a_present_gblocks_is_reported_ok_without_being_run(self, monkeypatch):
        def explode(*args, **kwargs):
            raise AssertionError("Gblocks must never be executed")

        monkeypatch.setattr(check, "probe", explode)
        monkeypatch.setattr(check, "TOOLS", [("Gblocks", [], False, "legacy trimming")])
        monkeypatch.setattr(check.shutil, "which", lambda name: "/opt/bin/Gblocks")

        (result,) = check.check_tools()
        assert result.status == check.OK
        assert "not probed" in result.detail
        assert result.path == "/opt/bin/Gblocks"


# ---------------------------------------------------------------------------
# version handling
# ---------------------------------------------------------------------------


class TestVersionParsing:
    def test_a_letter_prefixed_version_is_read_whole(self):
        """`\\b` does not match between "v" and "3", so a \\b-anchored pattern would
        start at the second number and call MUSCLE major version 8."""
        assert check.first_version("MUSCLE v3.8.1551 by Robert C. Edgar") == "3.8.1551"

    @pytest.mark.parametrize(
        "text, expected",
        [
            ("makeblastdb: 2.17.0+", "2.17.0+"),
            ("FastTree Version 2.2.0 Double precision", "2.2.0"),
            ("diamond version 2.1.9", "2.1.9"),
            ("", ""),
            ("no version here", ""),
            ("a single 7 is not a version", ""),
        ],
    )
    def test_first_version(self, text, expected):
        assert check.first_version(text) == expected

    def test_first_version_tolerates_none(self):
        assert check.first_version(None) == ""


class TestParseVersion:
    @pytest.mark.parametrize(
        "text, expected",
        [
            ("2.17.0+", (2, 17, 0)),  # BLAST's trailing "+" is not a component
            ("1.83", (1, 83)),
            ("3.8.1551", (3, 8, 1551)),
            ("1.2.3.4.5", (1, 2, 3, 4)),  # truncated to four
            ("", ()),
            (None, ()),
        ],
    )
    def test_parse_version(self, text, expected):
        assert check.parse_version(text) == expected


class TestAtLeast:
    @pytest.mark.parametrize(
        "found, wanted, expected",
        [
            ("1.87", "1.83", True),
            ("1.8", "1.83", False),  # 8 < 83: not a decimal comparison
            ("2.17.0+", "2.16", True),
            ("2.0", "2.0.0", True),  # shorter side is zero-padded, not treated as less
            ("3", "2.9", True),
            ("0.7.0", "0.7", True),
            ("0.6.9", "0.7", False),
            ("", "1.0", False),  # an unparseable version is never good enough
        ],
    )
    def test_at_least(self, found, wanted, expected):
        assert check.at_least(found, wanted) is expected


# ---------------------------------------------------------------------------
# requirements.txt
# ---------------------------------------------------------------------------


class TestReadRequirements:
    def test_comments_blank_lines_and_flags_are_skipped(self, tmp_path):
        path = tmp_path / "requirements.txt"
        path.write_text(
            "# a header comment\n"
            "\n"
            "-r other.txt\n"
            "biopython>=1.83     # inline comment\n"
            "networkx>=3.0\n"
            "rich\n"
        )
        assert check.read_requirements(path) == [
            ("biopython", "1.83"),
            ("networkx", "3.0"),
            ("rich", None),  # unpinned: "any version"
        ]

    def test_a_missing_file_returns_none_rather_than_raising(self, tmp_path):
        assert check.read_requirements(tmp_path / "nope.txt") is None

    def test_the_real_requirements_file_parses(self):
        specs = check.read_requirements(ROOT / "requirements.txt")
        assert specs, "requirements.txt parsed to nothing"
        assert dict(specs)["biopython"] is not None


class TestRequirementsMatchPyproject:
    """Two files declare the same dependencies. They must not drift apart."""

    def test_same_distributions_and_same_minimums(self):
        tomllib = pytest.importorskip("tomllib")
        pyproject = tomllib.loads((ROOT / "pyproject.toml").read_text())

        declared = {}
        for spec in pyproject["project"]["dependencies"]:
            name, _, minimum = spec.partition(">=")
            declared[name.strip()] = minimum.strip() or None

        assert dict(check.read_requirements(ROOT / "requirements.txt")) == declared


# ---------------------------------------------------------------------------
# package checks
# ---------------------------------------------------------------------------


class TestCheckPackages:
    def test_an_installed_package_is_ok(self):
        (result,) = check.check_packages([("pytest", None)])
        assert result.status == check.OK
        assert result.failed is False

    def test_biopython_is_found_despite_importing_as_Bio(self):
        # The distribution is "biopython"; the module is "Bio". Metadata lookup wins,
        # but IMPORT_NAMES is the fallback that keeps this honest.
        assert check.IMPORT_NAMES["biopython"] == "Bio"
        (result,) = check.check_packages([("biopython", "1.83")])
        assert result.status == check.OK

    def test_a_missing_package_is_a_failure_with_a_pip_command(self):
        (result,) = check.check_packages([("no-such-distribution-xyz", "1.0")])
        assert result.status == check.MISSING
        assert result.failed is True
        assert result.remedy == "pip install 'no-such-distribution-xyz>=1.0'"

    def test_an_outdated_package_names_the_version_it_wants(self, monkeypatch):
        monkeypatch.setattr(check, "installed_version", lambda dist: "1.0")
        (result,) = check.check_packages([("networkx", "3.0")])
        assert result.status == check.OUTDATED
        assert result.failed is True
        assert "need >= 3.0" in result.detail
        assert result.remedy == "pip install -U 'networkx>=3.0'"

    def test_installed_version_of_an_absent_distribution_is_none(self):
        assert check.installed_version("no-such-distribution-xyz") is None


# ---------------------------------------------------------------------------
# probing binaries
# ---------------------------------------------------------------------------


class TestProbe:
    def test_a_real_binary_answers(self):
        # sys.executable is the one binary guaranteed to exist wherever this runs.
        assert check.first_version(check.probe(sys.executable, [["--version"]]))

    def test_a_nonexistent_binary_yields_no_version_rather_than_raising(self):
        assert check.probe("/nonexistent/binary", [["--version"]]) == ""

    def test_argument_sets_are_tried_in_order_until_one_answers(self):
        # muscle 3 wants -version and muscle 5 wants --version; the first must fall through.
        silent = ["-c", "raise SystemExit(1)"]
        assert check.probe(sys.executable, [silent, ["--version"]])

    def test_a_hanging_binary_is_killed_at_the_deadline(self, monkeypatch):
        """A version probe that hangs is worse than one that fails: it hangs the thing
        meant to tell you what is wrong."""
        monkeypatch.setattr(check, "PROBE_TIMEOUT", 0.3)
        started = time.monotonic()
        assert check.probe(sys.executable, [["-c", "import time; time.sleep(30)"]]) == ""
        assert time.monotonic() - started < 10.0

    def test_stdin_is_closed_so_an_interactive_tool_cannot_block(self):
        # Reading stdin must hit EOF immediately, not wait for a terminal.
        assert check.probe(sys.executable, [["-c", "import sys; sys.stdin.read()"]]) == ""


class TestWhichAny:
    def test_the_first_spelling_on_path_wins(self, monkeypatch):
        monkeypatch.setattr(check.shutil, "which", lambda n: "/bin/x" if n == "FastTree" else None)
        assert check.which_any(["FastTree", "fasttree", "FastTreeMP"]) == ("FastTree", "/bin/x")

    def test_a_later_alias_is_found_when_the_canonical_name_is_absent(self, monkeypatch):
        # Debian ships it lowercase; conda ships it capitalised.
        monkeypatch.setattr(check.shutil, "which", lambda n: "/bin/ft" if n == "fasttree" else None)
        assert check.which_any(["FastTree", "fasttree", "FastTreeMP"]) == ("fasttree", "/bin/ft")

    def test_nothing_found(self, monkeypatch):
        monkeypatch.setattr(check.shutil, "which", lambda n: None)
        assert check.which_any(["FastTree"]) == (None, None)


class TestCheckTools:
    def test_a_missing_required_tool_fails_the_run(self, monkeypatch):
        monkeypatch.setattr(check.shutil, "which", lambda n: None)
        monkeypatch.setattr(check, "TOOLS", [("blastp", [["-version"]], True, "the search")])
        (result,) = check.check_tools()
        assert result.status == check.MISSING
        assert result.failed is True

    def test_a_missing_optional_tool_is_absent_not_failed(self, monkeypatch):
        monkeypatch.setattr(check.shutil, "which", lambda n: None)
        monkeypatch.setattr(check, "TOOLS", [("diamond", [["--version"]], False, "optional")])
        (result,) = check.check_tools()
        assert result.status == "absent"
        assert result.failed is False

    def test_a_tool_that_will_not_report_a_version_is_unknown_not_missing(self, monkeypatch):
        monkeypatch.setattr(check.shutil, "which", lambda n: "/bin/blastp")
        monkeypatch.setattr(check, "probe", lambda path, args: "")
        monkeypatch.setattr(check, "TOOLS", [("blastp", [["-version"]], True, "the search")])
        (result,) = check.check_tools()
        assert result.status == check.UNKNOWN
        assert "version unknown" in result.detail

    def test_an_aliased_spelling_is_recorded_in_the_detail(self, monkeypatch):
        monkeypatch.setattr(check.shutil, "which", lambda n: "/bin/ft" if n == "fasttree" else None)
        monkeypatch.setattr(check, "probe", lambda path, args: "2.2.0")
        monkeypatch.setattr(check, "TOOLS", [("FastTree", [[]], False, "trees")])
        (result,) = check.check_tools()
        assert result.status == check.OK
        assert "found as 'fasttree'" in result.detail


# ---------------------------------------------------------------------------
# the preset table, which is a copy of the one in corason.backends
# ---------------------------------------------------------------------------


class TestPresetsStayInSyncWithBackends:
    def test_the_scripts_preset_names_are_the_real_ones(self):
        assert set(check.PRESETS) == set(PRESETS)

    @pytest.mark.parametrize("name", sorted(PRESETS))
    def test_each_preset_lists_exactly_the_binaries_its_backends_need(self, name):
        assert set(check.PRESETS[name]) == binaries_for(PRESETS[name])

    def test_every_backend_choice_is_classified_as_binary_or_not(self):
        """Add a backend, and this fails until BINARIES above says what it needs."""
        assert set(BINARIES["search"]) == set(SEARCH_CHOICES)
        assert set(BINARIES["aligner"]) == set(ALIGN_CHOICES)
        assert set(BINARIES["trim"]) == set(TRIM_CHOICES)
        assert set(BINARIES["tree"]) == set(TREE_CHOICES)

    def test_every_binary_a_preset_needs_is_a_tool_the_script_probes(self):
        needed = set().union(*(binaries_for(preset) for preset in PRESETS.values()))
        assert needed <= set(tool_names())

    def test_every_tool_has_an_install_hint(self):
        assert set(tool_names()) == set(check.INSTALL_HINTS)

    def test_only_blast_is_required(self):
        required = {name for name, _, req, _ in check.TOOLS if req}
        assert required == {"makeblastdb", "blastp"}

    def test_pure_python_needs_nothing_beyond_the_required_tools(self):
        """The preset's promise: no external binaries at all except BLAST+."""
        required = {name for name, _, req, _ in check.TOOLS if req}
        assert set(check.PRESETS["pure-python"]) == required


class TestUsablePresets:
    def test_every_preset_is_reported_on(self):
        reported = [name for name, _, _ in check.usable_presets([])]
        assert set(reported) == set(check.PRESETS)

    def test_blast_alone_enables_only_pure_python(self):
        tools = [make_check(n, check.OK) for n in ("makeblastdb", "blastp")]
        usable = {name: ok for name, ok, _ in check.usable_presets(tools)}
        assert usable == {"default": False, "pure-python": True, "legacy": False}

    def test_the_missing_list_names_what_to_install(self):
        tools = [make_check(n, check.OK) for n in ("makeblastdb", "blastp")]
        missing = {name: miss for name, _, miss in check.usable_presets(tools)}
        assert missing["default"] == ["FastTree"]
        assert missing["pure-python"] == []

    def test_a_tool_present_with_an_unknown_version_does_not_count(self):
        """Conservative: `usable_presets` trusts only tools that answered a probe."""
        tools = [make_check("makeblastdb", check.OK), make_check("blastp", check.UNKNOWN)]
        usable = {name: ok for name, ok, _ in check.usable_presets(tools)}
        assert usable["pure-python"] is False

    def test_a_full_toolchain_enables_everything(self):
        tools = [make_check(n, check.OK) for n in tool_names()]
        assert all(ok for _, ok, _ in check.usable_presets(tools))


# ---------------------------------------------------------------------------
# reporting
# ---------------------------------------------------------------------------


class TestCheckFailed:
    @pytest.mark.parametrize(
        "status, required, expected",
        [
            (check.OK, True, False),
            (check.OK, False, False),
            (check.MISSING, True, True),
            (check.MISSING, False, False),  # an optional tool never blocks a run
            (check.OUTDATED, True, True),
            (check.UNKNOWN, True, True),
            (check.UNKNOWN, False, False),
        ],
    )
    def test_only_a_required_non_ok_check_fails(self, status, required, expected):
        assert check.Check("x", status, required=required).failed is expected


class TestColor:
    def test_a_pipe_gets_no_escape_codes(self):
        assert check.paint("ok", check.OK, tty=False) == "ok"

    def test_no_color_is_honoured_even_on_a_tty(self, monkeypatch):
        monkeypatch.setenv("NO_COLOR", "1")
        assert check.paint("ok", check.OK, tty=True) == "ok"

    def test_a_tty_gets_color(self, monkeypatch):
        monkeypatch.delenv("NO_COLOR", raising=False)
        assert check.paint("ok", check.OK, tty=True) == "\033[32mok\033[0m"


# ---------------------------------------------------------------------------
# end to end, with the tool table emptied so the result does not depend on the machine
# ---------------------------------------------------------------------------


@pytest.fixture
def no_tools(monkeypatch):
    """Drop the binary probes; keep the preset names so the report still renders."""
    monkeypatch.setattr(check, "TOOLS", [])
    monkeypatch.setattr(check, "PRESETS", {name: [] for name in check.PRESETS})


class TestMain:
    def test_json_says_ready_when_nothing_required_is_missing(self, tmp_path, capsys, no_tools):
        req = tmp_path / "requirements.txt"
        req.write_text("pytest>=1.0\n")

        code = check.main(["--json", "--requirements", str(req)])
        payload = json.loads(capsys.readouterr().out)

        assert code == 0
        assert payload["ready"] is True
        assert payload["python"]["status"] == check.OK
        assert set(payload["presets"]) == set(PRESETS)
        assert all(preset["usable"] for preset in payload["presets"].values())

    def test_json_says_not_ready_and_exits_one_when_a_package_is_missing(
        self, tmp_path, capsys, no_tools
    ):
        req = tmp_path / "requirements.txt"
        req.write_text("no-such-distribution-xyz>=1.0\n")

        code = check.main(["--json", "--requirements", str(req)])
        payload = json.loads(capsys.readouterr().out)

        assert code == 1
        assert payload["ready"] is False
        assert payload["packages"][0]["status"] == check.MISSING

    def test_a_missing_requirements_file_is_reported_not_fatal(self, tmp_path, capsys, no_tools):
        code = check.main(["--json", "--requirements", str(tmp_path / "gone.txt")])
        payload = json.loads(capsys.readouterr().out)

        # Unknown, not missing: we cannot say the packages are absent, only that we did
        # not look. It is not required, so it does not block a run.
        assert payload["packages"][0]["status"] == check.UNKNOWN
        assert code == 0

    def test_the_text_report_names_every_section(self, tmp_path, capsys, no_tools):
        req = tmp_path / "requirements.txt"
        req.write_text("pytest\n")

        code = check.main(["--requirements", str(req)])
        out = capsys.readouterr().out

        assert code == 0
        assert "CORASON preflight check" in out
        assert "Presets available" in out
        assert "Ready to run CORASON." in out

    def test_a_failure_points_at_the_install_docs(self, tmp_path, capsys, no_tools):
        req = tmp_path / "requirements.txt"
        req.write_text("no-such-distribution-xyz>=1.0\n")

        code = check.main(["--requirements", str(req)])
        out = capsys.readouterr().out

        assert code == 1
        assert "Not ready." in out
        assert "pip install 'no-such-distribution-xyz>=1.0'" in out
        assert "docs/installation.md" in out

    def test_verbose_shows_the_interpreter_path(self, tmp_path, capsys, no_tools):
        req = tmp_path / "requirements.txt"
        req.write_text("pytest\n")

        check.main(["--verbose", "--requirements", str(req)])
        assert sys.executable in capsys.readouterr().out
