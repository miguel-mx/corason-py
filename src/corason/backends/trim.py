"""Alignment trimming.

Default is trimAl, in-process via ``pytrimal``. Gblocks remains available for
``--preset legacy``.

Every trimmer routes its result through :func:`reconcile_trim`, which guarantees
the sequence set is unchanged. That guarantee is what makes the trimmed alignments
safe to concatenate into a supermatrix.
"""

from __future__ import annotations

import logging
import tempfile
import warnings
from pathlib import Path

from ..external import INTERACTIVE_TIMEOUT, ToolInfo, find_tool, run
from .base import Alignment, BackendError, Sequence, from_fasta, reconcile_trim, surrogate, to_fasta

logger = logging.getLogger(__name__)

TRIMAL_METHODS = ("automated1", "gappyout", "strict", "strictplus", "nogaps", "noallgaps")

# The Perl's Gblocks invocation, preserved exactly:
#   -b3=5  max contiguous non-conserved positions
#   -b4=5  minimum block length
#   -b5=n  allowed gap positions: none
GBLOCKS_FLAGS = ("-b3=5", "-b4=5", "-b5=n")


class NoTrim:
    """Identity. For alignments already curated, or to isolate trimming effects."""

    name = "none"

    def info(self) -> ToolInfo:
        return ToolInfo("none", "-", "in-process")

    def trim(self, alignment: Alignment) -> Alignment:
        return alignment


class TrimalTrimmer:
    """trimAl, in-process."""

    name = "trimal"

    def __init__(self, method: str = "automated1") -> None:
        if method not in TRIMAL_METHODS:
            raise BackendError(
                f"unknown trimAl method {method!r}; choose from {', '.join(TRIMAL_METHODS)}"
            )
        self.method = method

    def info(self) -> ToolInfo:
        import pytrimal

        version = getattr(pytrimal, "__version__", "unknown")
        return ToolInfo(f"pytrimal ({self.method})", version, "in-process")

    def trim(self, alignment: Alignment) -> Alignment:
        import pytrimal

        if not alignment.sequences:
            return alignment

        source = pytrimal.Alignment(
            names=[s.id.encode() for s in alignment.sequences],
            sequences=[s.seq for s in alignment.sequences],
        )

        # trimAl warns, loudly and per-sequence, when it drops all-gap rows.
        # reconcile_trim reinstates them; the warning itself is noise here.
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            result = pytrimal.AutomaticTrimmer(method=self.method).trim(source)

        trimmed = Alignment(
            [
                Sequence(name.decode(), seq)
                for name, seq in zip(result.names, result.sequences)
            ]
        )
        return reconcile_trim(alignment, trimmed, f"trimAl ({self.method})")


class GblocksTrimmer:
    """Gblocks, via subprocess.

    A 2002 binary with two habits worth naming: it exits non-zero on success, and
    it writes an unrequested ``.htm`` report next to its output. Both are handled.
    """

    name = "gblocks"

    def __init__(self, flags: tuple[str, ...] = GBLOCKS_FLAGS) -> None:
        self.flags = flags
        self.path = find_tool(
            "Gblocks",
            hint="Install it with `conda install -c bioconda gblocks`, "
            "or use the default in-process trimmer (--trim trimal).",
        )
        # Deliberately not probed. Gblocks has no version flag, and every argument
        # set that is not a readable alignment file -- no args, `-h`, `-?`, a missing
        # filename -- opens an interactive menu that ignores EOF on stdin and hangs.
        self.version = "unknown"

    def info(self) -> ToolInfo:
        return ToolInfo("Gblocks", self.version, str(self.path))

    def trim(self, alignment: Alignment) -> Alignment:
        if len(alignment) < 2:
            return alignment

        renamed, mapping = surrogate(alignment.sequences)

        with tempfile.TemporaryDirectory(prefix="corason-gblocks-") as tmp:
            src = Path(tmp) / "aln.faa"
            src.write_text(to_fasta(renamed))

            # Gblocks signals success with a non-zero exit status, and drops into
            # an interactive menu if it dislikes its input -- hence the deadline.
            run(
                [str(self.path), str(src), *self.flags],
                check=False,
                timeout=INTERACTIVE_TIMEOUT,
            )

            out = Path(f"{src}-gb")
            if not out.exists() or out.stat().st_size == 0:
                logger.warning("Gblocks produced no output; keeping the alignment untrimmed")
                return alignment

            # Gblocks pads its output with spaces every ten residues; from_fasta strips them.
            trimmed_records = from_fasta(out.read_text())

        by_id = {s.id: s.seq for s in trimmed_records}
        trimmed = Alignment(
            [
                Sequence(mapping[r.id], by_id[r.id])
                for r in renamed
                if r.id in by_id
            ]
        )
        return reconcile_trim(alignment, trimmed, "Gblocks")
