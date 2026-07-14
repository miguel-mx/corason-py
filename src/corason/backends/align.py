"""Multiple sequence alignment.

Default is FAMSA, in-process via ``pyfamsa``. MUSCLE remains available for
``--preset legacy``, with its two mutually incompatible command-line interfaces
detected at startup rather than discovered mid-run.
"""

from __future__ import annotations

import logging
import tempfile
from pathlib import Path
from typing import Iterable

from ..external import INTERACTIVE_TIMEOUT, ToolInfo, find_tool, probe_version, run
from .base import Alignment, BackendError, Sequence, from_fasta, restore, surrogate, to_fasta

logger = logging.getLogger(__name__)


def _passthrough(sequences: list[Sequence]) -> Alignment | None:
    """An alignment of fewer than two sequences is the sequences themselves."""
    if len(sequences) < 2:
        return Alignment(list(sequences))
    return None


class FamsaAligner:
    """FAMSA, in-process. No subprocess, no temp files, no version archaeology."""

    name = "pyfamsa"

    def __init__(self, threads: int = 1) -> None:
        self.threads = threads

    def info(self) -> ToolInfo:
        import pyfamsa

        return ToolInfo("pyfamsa", getattr(pyfamsa, "__version__", "unknown"), "in-process")

    def align(self, sequences: Iterable[Sequence]) -> Alignment:
        from pyfamsa import Aligner
        from pyfamsa import Sequence as FamsaSequence

        records = list(sequences)
        if (trivial := _passthrough(records)) is not None:
            return trivial

        # keep_duplicates is set explicitly: identical proteins across clusters are
        # ordinary, and a collapsed row would drop a genome from the supermatrix.
        aligner = Aligner(threads=self.threads, keep_duplicates=True)
        aligned = aligner.align(
            [FamsaSequence(r.id.encode(), r.seq.encode()) for r in records]
        )

        result = Alignment(
            [Sequence(s.id.decode(), s.sequence.decode()) for s in aligned]
        )
        result.validate()
        if len(result) != len(records):
            raise BackendError(
                f"FAMSA returned {len(result)} sequences for {len(records)} inputs"
            )
        return result


class MuscleAligner:
    """MUSCLE, via subprocess. Version 3 and version 5 take different flags.

    ``CoreCluster.pl:122`` calls ``muscle -align ... -output ...`` -- v5 syntax --
    while ``corason.yml`` pins no version and the conda environment shipped beside
    it holds v3.8.1551, which requires ``-in``/``-out``. The two are mutually
    unrunnable. Here the interface is probed once, at construction.
    """

    name = "muscle"

    def __init__(self, threads: int = 1) -> None:
        self.threads = threads
        self.path = find_tool(
            "muscle",
            hint="Install it with `conda install -c bioconda muscle`, "
            "or use the default in-process aligner (--aligner pyfamsa).",
        )
        self.version = probe_version(self.path, ["-version"], ["--version"])
        self.major = self._major(self.version)

    @staticmethod
    def _major(version: str) -> int:
        try:
            return int(version.split(".")[0])
        except (ValueError, IndexError):
            raise BackendError(
                f"cannot determine MUSCLE major version from {version!r}; "
                "expected 3.x or 5.x"
            ) from None

    def info(self) -> ToolInfo:
        return ToolInfo(f"muscle (v{self.major} interface)", self.version, str(self.path))

    def _argv(self, src: Path, dst: Path) -> list[str]:
        if self.major <= 3:
            return [str(self.path), "-in", str(src), "-out", str(dst), "-quiet"]
        return [str(self.path), "-align", str(src), "-output", str(dst)]

    def align(self, sequences: Iterable[Sequence]) -> Alignment:
        records = list(sequences)
        if (trivial := _passthrough(records)) is not None:
            return trivial

        renamed, mapping = surrogate(records)

        with tempfile.TemporaryDirectory(prefix="corason-muscle-") as tmp:
            src, dst = Path(tmp) / "in.faa", Path(tmp) / "out.faa"
            src.write_text(to_fasta(renamed))
            run(self._argv(src, dst), timeout=INTERACTIVE_TIMEOUT)

            if not dst.exists() or dst.stat().st_size == 0:
                raise BackendError(f"MUSCLE produced no output for {len(records)} sequences")
            aligned = from_fasta(dst.read_text())

        # MUSCLE reorders sequences; concatenation depends on input order.
        by_id = {s.id: s.seq for s in aligned}
        result = Alignment(restore([Sequence(r.id, by_id[r.id]) for r in renamed], mapping))
        result.validate()
        return result
