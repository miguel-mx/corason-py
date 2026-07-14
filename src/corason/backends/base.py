"""Types and interfaces shared by every backend.

Four capabilities, each a Protocol with two or more implementations:

    SearchBackend   BLAST+ | DIAMOND
    AlignBackend    pyfamsa (in-process) | MUSCLE
    TrimBackend     pytrimal (in-process) | Gblocks | none
    TreeBackend     FastTree | neighbour-joining (in-process)

Stages depend only on these interfaces, so swapping an implementation -- or adding
one, such as a SIMD Smith-Waterman search to retire BLAST+ -- never reaches into
the pipeline.
"""

from __future__ import annotations

import logging
from dataclasses import dataclass, field
from pathlib import Path
from typing import Iterable, Protocol, runtime_checkable

from ..external import ToolInfo

logger = logging.getLogger(__name__)


class BackendError(RuntimeError):
    """A backend could not produce a usable result."""


@dataclass(frozen=True, slots=True)
class Sequence:
    """A named amino-acid sequence. Gapped when it belongs to an alignment."""

    id: str
    seq: str

    def __len__(self) -> int:
        return len(self.seq)


@dataclass(frozen=True, slots=True)
class Alignment:
    """A multiple sequence alignment: equal-length, gapped sequences."""

    sequences: list[Sequence]

    def __len__(self) -> int:
        return len(self.sequences)

    def __iter__(self):
        return iter(self.sequences)

    @property
    def width(self) -> int:
        """Number of alignment columns; 0 for an empty alignment."""
        return len(self.sequences[0].seq) if self.sequences else 0

    @property
    def ids(self) -> list[str]:
        return [s.id for s in self.sequences]

    def validate(self) -> None:
        widths = {len(s.seq) for s in self.sequences}
        if len(widths) > 1:
            raise BackendError(f"ragged alignment: sequence lengths {sorted(widths)}")


@dataclass(frozen=True, slots=True)
class Hit:
    """One row of a tabular similarity search."""

    query: str
    subject: str
    identity: float
    """Percent identity, 0-100. Drives arrow opacity in the report."""

    evalue: float
    bitscore: float


@dataclass(frozen=True, slots=True)
class Database:
    """A built search database, and the identifiers it was built from."""

    path: Path
    backend: str
    ids: dict[str, str] = field(default_factory=dict)
    """surrogate -> real subject identifier."""

    @property
    def size(self) -> int:
        return len(self.ids)


# ---------------------------------------------------------------------------
# Protocols
# ---------------------------------------------------------------------------


@runtime_checkable
class Backend(Protocol):
    name: str

    def info(self) -> ToolInfo:
        """Name, version, and location, for the startup banner."""


@runtime_checkable
class SearchBackend(Backend, Protocol):
    def make_db(self, sequences: Iterable[Sequence], prefix: Path) -> Database:
        """Build a protein database, returning the handle to pass to :meth:`search`."""

    def search(
        self,
        queries: Iterable[Sequence],
        db: Database,
        *,
        evalue: float,
        min_bitscore: float = 0.0,
        threads: int = 1,
        max_targets: int | None = None,
    ) -> list[Hit]:
        """Every hit at or below ``evalue`` and at or above ``min_bitscore``."""


@runtime_checkable
class AlignBackend(Backend, Protocol):
    def align(self, sequences: Iterable[Sequence]) -> Alignment:
        """Align the sequences. Fewer than two are returned unchanged."""


@runtime_checkable
class TrimBackend(Backend, Protocol):
    def trim(self, alignment: Alignment) -> Alignment:
        """Remove poorly aligned columns.

        Must never return a zero-width alignment: an over-aggressive trim on a
        divergent orthogroup would silently delete the phylogenetic signal. When
        trimming would empty the alignment, implementations return it untouched
        and warn.
        """


@runtime_checkable
class TreeBackend(Backend, Protocol):
    def build(self, alignment: Alignment) -> str:
        """Infer a tree, returning a Newick string."""


# ---------------------------------------------------------------------------
# FASTA helpers, shared by the subprocess-backed implementations
# ---------------------------------------------------------------------------


def to_fasta(sequences: Iterable[Sequence], width: int = 60) -> str:
    lines: list[str] = []
    for record in sequences:
        lines.append(f">{record.id}")
        seq = record.seq
        if width:
            lines.extend(seq[i : i + width] for i in range(0, len(seq), width))
        else:
            lines.append(seq)
    return "\n".join(lines) + "\n"


def from_fasta(text: str) -> list[Sequence]:
    """Parse FASTA, discarding whitespace inside sequences.

    Gblocks interleaves its output with spaces, so the whitespace strip is load
    bearing, not cosmetic.
    """
    records: list[Sequence] = []
    header: str | None = None
    chunks: list[str] = []

    for line in text.splitlines():
        if line.startswith(">"):
            if header is not None:
                records.append(Sequence(header, "".join(chunks)))
            header = line[1:].strip()
            chunks = []
        elif header is not None:
            chunks.append("".join(line.split()))

    if header is not None:
        records.append(Sequence(header, "".join(chunks)))
    return records


def surrogate(sequences: Iterable[Sequence]) -> tuple[list[Sequence], dict[str, str]]:
    """Rename to ``s0, s1, ...`` before handing sequences to a subprocess.

    Every binary in this pipeline mangles identifiers in its own way: BLAST parses
    ``|`` as a seqid separator, MUSCLE v3 truncates at whitespace, Gblocks rewrites
    headers. Surrogate names sidestep all of it. The Perl instead built identifiers
    like ``fig|6666666.279397.peg.231|501926`` and hoped.
    """
    renamed: list[Sequence] = []
    mapping: dict[str, str] = {}
    for i, record in enumerate(sequences):
        key = f"s{i}"
        mapping[key] = record.id
        renamed.append(Sequence(key, record.seq))
    return renamed, mapping


def restore(sequences: Iterable[Sequence], mapping: dict[str, str]) -> list[Sequence]:
    """Undo :func:`surrogate`."""
    return [Sequence(mapping.get(s.id, s.id), s.seq) for s in sequences]


def reconcile_trim(original: Alignment, trimmed: Alignment, backend: str) -> Alignment:
    """Make a trimmed alignment safe to concatenate.

    Trimming is allowed to remove columns. It is *not* allowed to change which
    sequences exist, because each orthogroup alignment becomes one block of a
    concatenated supermatrix -- a vanished sequence would shift every row after it.

    trimAl drops sequences that consist only of gaps in the retained columns, and
    with an aggressive method it can remove every column outright. So:

    * zero columns left -> keep the untrimmed alignment;
    * some sequences dropped -> reinstate them as all-gap rows, which is what
      "no data in these columns" honestly means;
    * order is restored to the input order, which concatenation depends on.
    """
    if trimmed.width == 0 or not trimmed.sequences:
        logger.warning(
            "%s removed every column from a %d-sequence alignment; keeping it untrimmed",
            backend,
            len(original),
        )
        return original

    kept = {s.id: s.seq for s in trimmed.sequences}
    missing = [s.id for s in original.sequences if s.id not in kept]
    if missing:
        logger.warning(
            "%s dropped %d of %d sequences (all-gap after trimming); "
            "reinstating them as gaps to keep rows aligned",
            backend,
            len(missing),
            len(original),
        )

    gap_row = "-" * trimmed.width
    return Alignment(
        [Sequence(s.id, kept.get(s.id, gap_row)) for s in original.sequences]
    )
