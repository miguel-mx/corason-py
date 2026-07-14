"""Locating, probing, and invoking external binaries.

Two rules the Perl broke, and the reason this module exists:

**Fail at startup, not mid-pipeline.** ``CoreCluster.pl`` shells out to MUSCLE forty
minutes into a run and discovers only then that the flags are wrong. Every backend
here is probed before any stage executes, so a missing or mismatched tool is a
startup error with a remedy attached.

**Never lose stderr.** The Perl's ``system(...)`` discards it. A tool that fails
here raises :class:`ToolError` carrying the exit status and the tail of its output.
"""

from __future__ import annotations

import logging
import re
import shutil
import subprocess
from dataclasses import dataclass
from pathlib import Path

logger = logging.getLogger(__name__)

_STDERR_TAIL = 800

PROBE_TIMEOUT = 10.0
"""Seconds allowed for a --version query."""

INTERACTIVE_TIMEOUT = 600.0
"""Seconds allowed for tools that can drop into an interactive prompt (Gblocks, MUSCLE)."""


@dataclass(frozen=True, slots=True)
class ToolInfo:
    """What a backend reports about itself for the startup banner."""

    name: str
    version: str
    location: str
    """An absolute path, or ``"in-process"`` for a library backend."""

    @property
    def in_process(self) -> bool:
        return self.location == "in-process"


class ToolNotFound(RuntimeError):
    """A required binary is not on PATH."""

    def __init__(self, tool: str, hint: str = "") -> None:
        message = f"{tool!r} not found on PATH."
        if hint:
            message += f" {hint}"
        super().__init__(message)
        self.tool = tool


class ToolError(RuntimeError):
    """A binary ran and failed."""

    def __init__(self, argv: list[str], returncode: int, stderr: str) -> None:
        tail = stderr.strip()[-_STDERR_TAIL:]
        super().__init__(
            f"{argv[0]} exited {returncode}\n"
            f"  command: {' '.join(argv)}\n"
            f"  stderr : {tail or '(empty)'}"
        )
        self.argv = argv
        self.returncode = returncode
        self.stderr = stderr


class ToolTimeout(RuntimeError):
    """A binary ran and never finished.

    Not hypothetical. Gblocks invoked with no arguments -- or with ``-h``, or with a
    filename that does not exist -- opens an interactive menu and waits, and it keeps
    waiting even when stdin is ``/dev/null``. Any invocation that could reach a prompt
    carries a deadline.
    """

    def __init__(self, argv: list[str], timeout: float) -> None:
        super().__init__(
            f"{argv[0]} did not finish within {timeout:g}s and was killed\n"
            f"  command: {' '.join(argv)}"
        )
        self.argv = argv
        self.timeout = timeout


def find_tool(name: str, hint: str = "") -> Path:
    """Absolute path to ``name`` on PATH, or raise :class:`ToolNotFound`."""
    found = shutil.which(name)
    if found is None:
        raise ToolNotFound(name, hint)
    return Path(found)


def run(
    argv: list[str],
    *,
    stdin: str | None = None,
    check: bool = True,
    cwd: Path | None = None,
    timeout: float | None = None,
) -> subprocess.CompletedProcess[str]:
    """Invoke ``argv``, capturing both streams.

    ``check=False`` is for tools that signal success with a non-zero status --
    Gblocks being the specimen -- where the caller inspects the output instead.

    ``timeout`` kills the child and raises :class:`ToolTimeout`. Closing stdin is
    not sufficient protection: Gblocks re-prompts on EOF rather than exiting.
    """
    logger.debug("run: %s", " ".join(argv))
    try:
        proc = subprocess.run(
            argv,
            input=stdin,
            capture_output=True,
            text=True,
            cwd=cwd,
            timeout=timeout,
            # Never inherit the parent's stdin.
            stdin=subprocess.DEVNULL if stdin is None else None,
        )
    except subprocess.TimeoutExpired as exc:
        raise ToolTimeout(argv, timeout or 0.0) from exc

    if check and proc.returncode != 0:
        raise ToolError(argv, proc.returncode, proc.stderr)
    return proc


# The lookbehind, not \b, is what makes this correct. Tools prefix versions with a
# letter -- "MUSCLE v3.8.1551" -- and \b does not match between "v" and "3", so a
# \b-anchored pattern starts at the *second* number and yields "8.1551".
_VERSION_RE = re.compile(r"(?<![\d.])(\d+(?:\.\d+)+[\w.+-]*)")


def probe_version(
    executable: Path, *arg_sets: list[str], timeout: float = PROBE_TIMEOUT
) -> str:
    """First version-looking token from the first argument set that produces one.

    Tools disagree about how to be asked: BLAST+ wants ``-version``, DIAMOND wants
    ``--version``, MUSCLE v3 wants ``-version`` and v5 accepts both. Each candidate
    is tried in turn, under a deadline, and a tool that never answers is reported as
    ``"unknown"`` rather than hanging the run.

    Do not probe Gblocks. It has no version flag, and every argument set that is not
    a readable alignment file drops it into an interactive menu.
    """
    for args in arg_sets:
        try:
            proc = run([str(executable), *args], check=False, timeout=timeout)
        except (OSError, ToolTimeout):
            logger.debug("version probe failed: %s %s", executable, " ".join(args))
            continue
        text = f"{proc.stdout}\n{proc.stderr}"
        match = _VERSION_RE.search(text)
        if match:
            return match.group(1)
    return "unknown"
