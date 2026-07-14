#!/usr/bin/env python3
"""Preflight check: can this machine run CORASON?

Run it before your first job, or when something has gone wrong:

    python3 tools/check_requirements.py
    python3 tools/check_requirements.py --json     # for a script to consume

It reports the Python version, every package in requirements.txt, every external
binary CORASON can use, and which ``--preset`` values are therefore available. Exit
status is 0 when a run is possible and 1 when it is not.

Two constraints shape this file.

**It imports nothing but the standard library.** A preflight check that imports
``corason`` cannot tell you that ``corason`` is not installed, and one that imports
``pydantic`` dies on the very machine it exists to diagnose. It also avoids modern
syntax, so an ancient interpreter reports "your Python is too old" instead of raising
``SyntaxError``.

**It never executes Gblocks.** Gblocks has no version flag, and every argument set that
is not a readable alignment file drops it into an interactive menu -- where it re-prompts
on EOF rather than exiting, so closing stdin does not save you. Presence on PATH is all
that is checked. Every other probe runs with stdin closed and a deadline.
"""

import argparse
import json
import os
import re
import shutil
import subprocess
import sys

MIN_PYTHON = (3, 10)
PROBE_TIMEOUT = 15.0

OK, MISSING, OUTDATED, UNKNOWN = "ok", "missing", "outdated", "unknown"

# The lookbehind, not \b, is what makes this correct. Tools prefix versions with a
# letter -- "MUSCLE v3.8.1551" -- and \b does not match between "v" and "3", so a
# \b-anchored pattern would start at the second number and report "8.1551", i.e.
# major version 8. This is the same pattern corason.external uses.
VERSION_RE = re.compile(r"(?<![\d.])(\d+(?:\.\d+)+[\w.+-]*)")

# Distributions whose import name differs from their package name.
IMPORT_NAMES = {"biopython": "Bio"}

# name -> (probe argument sets, required?, what it is for)
# An empty list of argument sets means "do not execute this tool".
TOOLS = [
    ("makeblastdb", [["-version"]], True, "builds the BLAST database"),
    ("blastp", [["-version"]], True, "the similarity search"),
    ("FastTree", [[], ["-expert"]], False, "trees; else --tree nj (pure Python)"),
    ("muscle", [["-version"], ["--version"]], False, "only for --preset legacy"),
    ("Gblocks", [], False, "only for --preset legacy"),
    ("diamond", [["--version"]], False, "only for --search diamond"),
]

# FastTree is packaged under three names on different distributions.
ALIASES = {"FastTree": ["FastTree", "fasttree", "FastTreeMP"]}

PRESETS = {
    "default": ["makeblastdb", "blastp", "FastTree"],
    "pure-python": ["makeblastdb", "blastp"],
    "legacy": ["makeblastdb", "blastp", "muscle", "Gblocks", "FastTree"],
}

INSTALL_HINTS = {
    "makeblastdb": "conda install -c bioconda blast   (or: apt install ncbi-blast+)",
    "blastp": "conda install -c bioconda blast   (or: apt install ncbi-blast+)",
    "FastTree": "conda install -c bioconda fasttree   (or run with --tree nj)",
    "muscle": "conda install -c bioconda muscle",
    "Gblocks": "conda install -c bioconda gblocks",
    "diamond": "conda install -c bioconda diamond",
}


class Check(object):
    """One line of the report."""

    def __init__(self, name, status, detail="", remedy="", required=False, path=""):
        self.name = name
        self.status = status
        self.detail = detail
        self.remedy = remedy
        self.required = required
        self.path = path

    @property
    def failed(self):
        return self.required and self.status != OK

    def as_dict(self):
        return {
            "name": self.name,
            "status": self.status,
            "detail": self.detail,
            "remedy": self.remedy,
            "required": self.required,
            "path": self.path,
        }


# ---------------------------------------------------------------------------
# versions
# ---------------------------------------------------------------------------


def parse_version(text):
    """``"2.17.0+"`` -> ``(2, 17, 0)``. Trailing non-numeric junk is ignored."""
    return tuple(int(part) for part in re.findall(r"\d+", text or "")[:4])


def at_least(found, wanted):
    """Compare two version strings, padding the shorter with zeros."""
    a, b = parse_version(found), parse_version(wanted)
    if not a:
        return False
    width = max(len(a), len(b))
    return a + (0,) * (width - len(a)) >= b + (0,) * (width - len(b))


def first_version(text):
    match = VERSION_RE.search(text or "")
    return match.group(1) if match else ""


# ---------------------------------------------------------------------------
# the checks
# ---------------------------------------------------------------------------


def check_python():
    found = "%d.%d.%d" % sys.version_info[:3]
    wanted = "%d.%d" % MIN_PYTHON
    if sys.version_info[:2] >= MIN_PYTHON:
        return Check("Python", OK, found, required=True, path=sys.executable)
    return Check(
        "Python",
        OUTDATED,
        "%s (need >= %s)" % (found, wanted),
        "install a newer Python, e.g. `conda create -n corason python=3.12`",
        required=True,
        path=sys.executable,
    )


def read_requirements(path):
    """``[(distribution, minimum_or_None)]`` from requirements.txt.

    Parsed rather than duplicated, so this script cannot drift from the file it checks.
    """
    specs = []
    try:
        with open(path) as handle:
            lines = handle.readlines()
    except IOError:
        return None

    for line in lines:
        line = line.split("#", 1)[0].strip()
        if not line or line.startswith("-"):
            continue
        match = re.match(r"^([A-Za-z0-9_.\-]+)\s*(?:>=\s*([0-9][\w.]*))?", line)
        if match:
            specs.append((match.group(1), match.group(2)))
    return specs


def installed_version(distribution):
    """Version of an installed distribution, or ``None``. Never imports corason."""
    try:
        from importlib import metadata
    except ImportError:  # Python < 3.8
        metadata = None

    if metadata is not None:
        try:
            return metadata.version(distribution)
        except Exception:
            pass

    # Fall back to importing the module and reading __version__.
    module_name = IMPORT_NAMES.get(distribution, distribution)
    try:
        module = __import__(module_name)
    except Exception:
        return None
    return getattr(module, "__version__", "") or "unknown"


def check_packages(specs):
    checks = []
    for distribution, minimum in specs:
        found = installed_version(distribution)
        want = ">= %s" % minimum if minimum else "any version"
        pin = "'%s>=%s'" % (distribution, minimum) if minimum else distribution

        if found is None:
            checks.append(
                Check(distribution, MISSING, want, "pip install %s" % pin, required=True)
            )
        elif minimum and not at_least(found, minimum):
            checks.append(
                Check(
                    distribution,
                    OUTDATED,
                    "%s (need %s)" % (found, want),
                    "pip install -U %s" % pin,
                    required=True,
                )
            )
        else:
            checks.append(Check(distribution, OK, "%s  (%s)" % (found, want), required=True))
    return checks


def probe(path, argument_sets):
    """First version-looking token any argument set produces. ``""`` if none do.

    stdin is closed and every call is bounded, because a version probe that hangs is
    worse than one that fails: it hangs the thing meant to tell you what is wrong.
    """
    for args in argument_sets:
        try:
            proc = subprocess.Popen(
                [path] + args,
                stdin=subprocess.DEVNULL,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                universal_newlines=True,
            )
        except OSError:
            continue
        try:
            out, err = proc.communicate(timeout=PROBE_TIMEOUT)
        except subprocess.TimeoutExpired:
            proc.kill()
            proc.communicate()
            continue
        version = first_version(out) or first_version(err)
        if version:
            return version
    return ""


def which_any(names):
    for name in names:
        found = shutil.which(name)
        if found:
            return name, found
    return None, None


def check_tools():
    checks = []
    for name, argument_sets, required, purpose in TOOLS:
        spelling, path = which_any(ALIASES.get(name, [name]))
        if path is None:
            status = MISSING if required else "absent"
            remedy = INSTALL_HINTS.get(name, "")
            checks.append(Check(name, status, purpose, remedy, required=required))
            continue

        if not argument_sets:
            # Gblocks. Present is all we can safely learn.
            checks.append(
                Check(name, OK, "present (not probed: no version flag)", required=required,
                      path=path)
            )
            continue

        version = probe(path, argument_sets)
        detail = version if version else "present, version unknown"
        status = OK if version else UNKNOWN
        note = "" if version else "the binary did not answer a version probe"
        checks.append(Check(name, status, detail, note, required=required, path=path))
        if spelling != name:
            checks[-1].detail += "  (found as %r)" % spelling
    return checks


def check_corason():
    """Is CORASON itself installed? Reported, but never imported."""
    version = installed_version("corason")
    entry = shutil.which("corason")
    if version is None:
        return Check(
            "corason",
            MISSING,
            "not installed",
            "pip install -e .   (from the repository root)",
            required=False,
        )
    detail = version if entry else "%s (importable, but no `corason` command on PATH)" % version
    return Check("corason", OK, detail, required=False, path=entry or "")


def usable_presets(tool_checks):
    have = set(c.name for c in tool_checks if c.status == OK)
    out = []
    for preset in ("default", "pure-python", "legacy"):
        missing = [t for t in PRESETS[preset] if t not in have]
        out.append((preset, not missing, missing))
    return out


# ---------------------------------------------------------------------------
# output
# ---------------------------------------------------------------------------

SYMBOL = {OK: "ok", MISSING: "MISSING", OUTDATED: "OUTDATED", UNKNOWN: "?", "absent": "absent"}
COLOR = {OK: "\033[32m", MISSING: "\033[31m", OUTDATED: "\033[31m",
         UNKNOWN: "\033[33m", "absent": "\033[2m"}
RESET = "\033[0m"


def paint(text, status, tty):
    if not tty or os.environ.get("NO_COLOR"):
        return text
    return COLOR.get(status, "") + text + RESET


def render(check, tty, verbose):
    label = paint("%-9s" % SYMBOL.get(check.status, check.status), check.status, tty)
    line = "  %s %-16s %s" % (label, check.name, check.detail)
    if verbose and check.path:
        line += "  [%s]" % check.path
    return line.rstrip()


def report(sections, presets, tty, verbose):
    print("CORASON preflight check\n")
    for title, checks in sections:
        if not checks:
            continue
        print(title)
        for check in checks:
            print(render(check, tty, verbose))
            if check.remedy and check.status != OK:
                print("  %-9s %-16s -> %s" % ("", "", check.remedy))
        print()

    print("Presets available")
    for name, usable, missing in presets:
        mark = "yes" if usable else "no"
        detail = "" if usable else "   (needs %s)" % ", ".join(missing)
        print("  %-9s %-16s%s" % (paint(mark, OK if usable else "absent", tty), name, detail))
    print()


def main(argv=None):
    parser = argparse.ArgumentParser(description="Check that CORASON can run here.")
    parser.add_argument("--json", action="store_true", help="machine-readable output")
    parser.add_argument("--verbose", "-v", action="store_true", help="show paths")
    parser.add_argument(
        "--requirements",
        default=os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir,
                             "requirements.txt"),
        help="path to requirements.txt",
    )
    args = parser.parse_args(argv)

    python = check_python()
    specs = read_requirements(args.requirements)
    if specs is None:
        packages = [
            Check("requirements.txt", UNKNOWN, "not found at %s" % args.requirements,
                  "pass --requirements PATH; skipping package checks")
        ]
    else:
        packages = check_packages(specs)

    tools = check_tools()
    corason = check_corason()
    presets = usable_presets(tools)

    failures = [c for c in [python] + packages + tools + [corason] if c.failed]
    ready = not failures

    if args.json:
        print(json.dumps({
            "ready": ready,
            "python": python.as_dict(),
            "packages": [c.as_dict() for c in packages],
            "tools": [c.as_dict() for c in tools],
            "corason": corason.as_dict(),
            "presets": {name: {"usable": ok, "missing": miss} for name, ok, miss in presets},
        }, indent=2))
        return 0 if ready else 1

    tty = sys.stdout.isatty()
    report(
        [("Python", [python]), ("Python packages", packages),
         ("External tools", tools), ("CORASON", [corason])],
        presets, tty, args.verbose,
    )

    if ready:
        runnable = [n for n, ok, _ in presets if ok]
        print(paint("Ready to run CORASON.", OK, tty), end=" ")
        print("Usable presets: %s" % (", ".join(runnable) if runnable else "none"))
        if not runnable:
            print("  BLAST+ is present, but no preset is complete. Use --tree nj.")
        return 0

    print(paint("Not ready.", MISSING, tty), "Fix these first:")
    for check in failures:
        print("  - %s: %s" % (check.name, check.remedy or check.detail))
    print("\nSee docs/installation.md.")
    return 1


if __name__ == "__main__":
    sys.exit(main())
