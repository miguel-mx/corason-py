"""Structured progress on stdout.

The Perl printed an ASCII logo, then forty lines of unstructured
``print "Se corrió el blast\\n"`` interleaved with raw ``system()`` echoes. None of it
answered the questions a user actually has: did it find my gene, in how many genomes,
how many clusters survived filtering, why is that organism missing.

Three output modes, chosen from the environment rather than a flag:

* **interactive** -- a TTY, ``--log-format text``: aligned, colored, unadorned.
* **plain** -- not a TTY: identical content, ISO-timestamped, no ANSI. Suitable for a
  log file or a CI transcript, and what a future web worker's stdout would hold.
* **json** -- ``--log-format json``: one event object per line, for a supervisor to
  consume without parsing prose.

When the result is streamed to stdout (``--emit-json``), the caller passes
``stream=sys.stderr`` so that ``corason run ... --emit-json | jq`` sees only JSON.

Warnings are accumulated and replayed at the end. In a run that emits thirty progress
lines, a warning printed once in the middle is a warning nobody reads.
"""

from __future__ import annotations

import json
import sys
import time
from contextlib import contextmanager
from dataclasses import dataclass, field
from datetime import datetime, timezone
from typing import IO, Iterator, Sequence

from rich.console import Console as RichConsole

from .external import ToolInfo

STAGE_TOTAL = 5
"""Stages in a full run. See :func:`corason.run.run`: load, context, filter, core,
tree+report."""

_LABEL_WIDTH = 12
_TITLE_WIDTH = 36


@dataclass(frozen=True, slots=True)
class RunWarning:
    """Something the user should know, attached to the thing it happened to."""

    scope: str
    """What it happened to: an organism, a file, a gene family."""

    message: str
    remedy: str = ""
    """An imperative the user can act on, if one exists."""


@dataclass
class Stage:
    """A running pipeline stage. ``detail`` is set once the work is done."""

    index: int
    title: str
    parts: list[str] = field(default_factory=list)

    def detail(self, *parts: str) -> None:
        """Facts to show on this stage's line, joined by a separator."""
        self.parts.extend(p for p in parts if p)


class Console:
    """Human-facing output. Never used for machine-readable results."""

    def __init__(
        self,
        *,
        stream: IO[str] | None = None,
        quiet: bool = False,
        verbose: bool = False,
        log_format: str = "text",
        force_terminal: bool | None = None,
    ) -> None:
        if log_format not in ("text", "json"):
            raise ValueError(f"unknown log format {log_format!r}; choose text or json")

        self.quiet = quiet
        self.verbose = verbose
        self.log_format = log_format
        self.warnings: list[RunWarning] = []

        stream = stream if stream is not None else sys.stdout
        self._json = log_format == "json"
        self.is_tty = stream.isatty() if force_terminal is None else force_terminal

        self._rich = RichConsole(
            file=stream,
            force_terminal=self.is_tty or None,
            no_color=not self.is_tty,
            highlight=False,
            soft_wrap=True,
        )
        self._stage_no = 0
        self._warnings_replayed = False

    # -- primitives --------------------------------------------------------

    def _emit(self, event: str, text: str, *, style: str = "", **fields: object) -> None:
        """One line out. ``text`` is for humans; ``fields`` for the json mode."""
        if self._json:
            payload = {"ts": _now(), "event": event, **fields}
            self._rich.print(json.dumps(payload, default=str), markup=False, style=None)
            return

        if self.is_tty:
            self._rich.print(text, markup=False, style=style or None)
        else:
            self._rich.print(f"{_now()}  {text}".rstrip(), markup=False)

    def _blank(self) -> None:
        # A blank line is layout, and layout is meaningless in a log or a json stream.
        if not self._json and self.is_tty and not self.quiet:
            self._rich.print()

    def _section(self, title: str, style: str = "bold") -> None:
        self._emit("section", title, style=style, name=title)

    # -- run header --------------------------------------------------------

    def banner(self, version: str, rows: Sequence[tuple[str, str]]) -> None:
        if self.quiet:
            return
        self._emit("start", f"CORASON {version}", style="bold", version=version)
        self._blank()
        for label, value in rows:
            self._emit(
                "param", f"  {label:<{_LABEL_WIDTH}}{value}", key=label, value=value
            )
        self._blank()

    def backends(self, rows: Sequence[tuple[str, ToolInfo]]) -> None:
        """The four resolved backends, with versions and paths.

        Printed before any stage runs, because that is when they are probed. A missing
        binary must surface here, not forty minutes in.
        """
        if self.quiet:
            return
        self._section("Backends")
        # Sized to the content: "pytrimal (automated1) 0.8.5" overflows any constant
        # narrow enough to look right for "nj biopython 1.85", and ran into its path.
        described = {c: f"{t.name} {t.version}" for c, t in rows}
        width = max((len(text) for text in described.values()), default=0) + 2

        for capability, tool in rows:
            text = (
                f"  {capability:<{_LABEL_WIDTH}}"
                f"{described[capability]:<{width}}{tool.location}"
            )
            self._emit(
                "backend",
                text,
                capability=capability,
                tool=tool.name,
                version=tool.version,
                location=tool.location,
            )
        self._blank()

    # -- stages ------------------------------------------------------------

    @contextmanager
    def stage(self, title: str, total: int = STAGE_TOTAL) -> Iterator[Stage]:
        """Time a stage and print its line on exit, once its detail is known.

        Deliberately prints *after* the work rather than before: the interesting
        numbers -- how many hits, how many clusters survived -- do not exist until the
        stage has run, and a progress line without them says nothing.
        """
        self._stage_no += 1
        current = Stage(index=self._stage_no, title=title)
        started = time.perf_counter()
        try:
            yield current
        except Exception:
            # Attribute the failure to a stage; the traceback alone would not.
            self._emit(
                "stage_failed",
                f"[{current.index}/{total}]  {title:<{_TITLE_WIDTH}}failed",
                style="bold red",
                stage=current.index,
                title=title,
            )
            raise

        elapsed = time.perf_counter() - started
        if self.quiet:
            return

        detail = "  ·  ".join(current.parts)
        if self.verbose:
            detail = f"{detail}  ({elapsed:.2f}s)" if detail else f"({elapsed:.2f}s)"
        self._emit(
            "stage",
            f"[{current.index}/{total}]  {title:<{_TITLE_WIDTH}}{detail}",
            stage=current.index,
            title=title,
            detail=current.parts,
            seconds=round(elapsed, 3),
        )

    def command(self, argv: Sequence[str]) -> None:
        """Echo an external invocation. ``--verbose`` only."""
        if not self.verbose or self.quiet:
            return
        self._emit("command", f"       $ {' '.join(argv)}", style="dim", argv=list(argv))

    # -- warnings ----------------------------------------------------------

    def warn(self, scope: str, message: str, remedy: str = "") -> None:
        """Record a warning. Replayed by :meth:`finish`, never lost in the scroll."""
        self.warnings.append(RunWarning(scope, message, remedy))
        if self._json:
            self._emit(
                "warning", "", scope=scope, message=message, remedy=remedy or None
            )

    def error(self, message: str, remedy: str = "") -> None:
        """A fatal condition, on the way out. Always shown, even under ``--quiet``."""
        self._emit("error", f"Error: {message}", style="bold red", message=message)
        if remedy:
            self._emit("error_remedy", f"  {remedy}", style="yellow", remedy=remedy)

    # -- tail --------------------------------------------------------------

    def summary(
        self,
        rows: Sequence[tuple[str, str]],
        outputs: Sequence[tuple[str, str]] = (),
    ) -> None:
        # Warnings come first: a summary that says "9 clusters retained" is read
        # differently once you know one of the twelve was truncated at a contig edge.
        self._replay_warnings()
        if self.quiet:
            return

        self._blank()
        self._section("Summary")
        for label, value in rows:
            self._emit(
                "summary", f"  {label:<{_LABEL_WIDTH}}{value}", key=label, value=value
            )
        if outputs:
            self._blank()
            width = max(len(path) for path, _ in outputs) + 4
            for path, note in outputs:
                self._emit(
                    "output", f"  {path:<{width}}{note}", path=path, note=note
                )

    def finish(self, elapsed: float) -> None:
        """Replay any warnings not yet shown, then the wall clock."""
        self._replay_warnings()
        if self.quiet:
            return
        self._blank()
        self._emit(
            "done", f"Completed in {elapsed:.1f}s", style="bold", seconds=round(elapsed, 3)
        )

    def _replay_warnings(self) -> None:
        """Show the collected warnings once, wherever they are first requested.

        Idempotent because both :meth:`summary` and :meth:`finish` call it: a run that
        fails before reaching the summary must still surface its warnings, and a run
        that reaches it must not print them twice. ``--quiet`` suppresses progress,
        never warnings.
        """
        if self._warnings_replayed or not self.warnings or self._json:
            # In json mode each warning was already emitted as its own event.
            return
        self._warnings_replayed = True

        self._blank()
        self._section(f"Warnings ({len(self.warnings)})", style="bold yellow")
        width = max(len(w.scope) for w in self.warnings) + 2
        for w in self.warnings:
            self._emit("warning", f"  {w.scope:<{width}}{w.message}", style="yellow")
            if w.remedy:
                self._emit("warning_remedy", f"  {'':<{width}}({w.remedy})", style="dim")


def _now() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="milliseconds")
