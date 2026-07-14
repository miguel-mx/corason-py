"""Backend selection.

Every backend is constructed and probed *before* any pipeline stage runs, so a
missing binary or an unrecognized MUSCLE interface is a startup error with a remedy
attached, not a failure forty minutes into a job.

``--preset legacy`` reproduces the original toolchain (MUSCLE + Gblocks + FastTree).
It is a configuration choice, not a separate code path -- which is the point of
routing every stage through these four Protocols.
"""

from __future__ import annotations

from dataclasses import dataclass

from ..external import ToolInfo
from .align import FamsaAligner, MuscleAligner
from .base import (
    Alignment,
    AlignBackend,
    Backend,
    BackendError,
    Database,
    Hit,
    SearchBackend,
    Sequence,
    TreeBackend,
    TrimBackend,
    from_fasta,
    to_fasta,
)
from .search import BlastSearch, DiamondSearch
from .tree import FastTreeBuilder, NeighborJoiningBuilder, leaf_order, newick_safe
from .trim import TRIMAL_METHODS, GblocksTrimmer, NoTrim, TrimalTrimmer

__all__ = [
    "TRIMAL_METHODS",
    "Alignment",
    "AlignBackend",
    "Backend",
    "BackendError",
    "BackendSet",
    "Database",
    "Hit",
    "SearchBackend",
    "Sequence",
    "TreeBackend",
    "TrimBackend",
    "build_backends",
    "from_fasta",
    "leaf_order",
    "newick_safe",
    "to_fasta",
]

SEARCH_CHOICES = ("blast", "diamond")
ALIGN_CHOICES = ("pyfamsa", "muscle")
TRIM_CHOICES = ("trimal", "gblocks", "none")
TREE_CHOICES = ("fasttree", "nj")

PRESETS: dict[str, dict[str, str]] = {
    "default": {"search": "blast", "aligner": "pyfamsa", "trim": "trimal", "tree": "fasttree"},
    # The 2019 toolchain, for comparison against historical runs.
    "legacy": {"search": "blast", "aligner": "muscle", "trim": "gblocks", "tree": "fasttree"},
    # No external binaries at all except BLAST+.
    "pure-python": {"search": "blast", "aligner": "pyfamsa", "trim": "trimal", "tree": "nj"},
}


@dataclass(frozen=True, slots=True)
class BackendSet:
    """The four backends a run will use, already constructed and probed."""

    search: SearchBackend
    aligner: AlignBackend
    trimmer: TrimBackend
    tree: TreeBackend

    def report(self) -> list[tuple[str, ToolInfo]]:
        """Rows for the startup banner: (capability, tool info)."""
        return [
            ("search", self.search.info()),
            ("aligner", self.aligner.info()),
            ("trimmer", self.trimmer.info()),
            ("tree", self.tree.info()),
        ]


def build_backends(
    *,
    search: str = "blast",
    aligner: str = "pyfamsa",
    trim: str = "trimal",
    trim_method: str = "automated1",
    tree: str = "fasttree",
    threads: int = 1,
) -> BackendSet:
    """Construct and probe every backend. Raises on the first one unavailable."""
    _reject_unknown("--search", search, SEARCH_CHOICES)
    _reject_unknown("--aligner", aligner, ALIGN_CHOICES)
    _reject_unknown("--trim", trim, TRIM_CHOICES)
    _reject_unknown("--tree", tree, TREE_CHOICES)

    searcher = BlastSearch() if search == "blast" else DiamondSearch()
    align = FamsaAligner(threads=threads) if aligner == "pyfamsa" else MuscleAligner(threads=threads)

    if trim == "trimal":
        trimmer: TrimBackend = TrimalTrimmer(method=trim_method)
    elif trim == "gblocks":
        trimmer = GblocksTrimmer()
    else:
        trimmer = NoTrim()

    builder = FastTreeBuilder() if tree == "fasttree" else NeighborJoiningBuilder()

    return BackendSet(search=searcher, aligner=align, trimmer=trimmer, tree=builder)


def resolve_preset(name: str) -> dict[str, str]:
    if name not in PRESETS:
        raise BackendError(
            f"unknown preset {name!r}; choose from {', '.join(sorted(PRESETS))}"
        )
    return dict(PRESETS[name])


def _reject_unknown(flag: str, value: str, choices: tuple[str, ...]) -> None:
    if value not in choices:
        raise BackendError(f"unknown {flag} {value!r}; choose from {', '.join(choices)}")
