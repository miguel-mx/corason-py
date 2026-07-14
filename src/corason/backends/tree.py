"""Phylogenetic inference, and reading leaf order back out.

Default is FastTree. Neighbour-joining via Biopython is the fallback, which makes
BLAST+ the only binary CORASON strictly requires.

``leaf_order`` replaces the Perl's ``nw_labels -I``; ``Bio.Phylo`` replaces the
whole of ``newick_utils``.
"""

from __future__ import annotations

import io
import logging
import re
from typing import Iterable

from Bio import Phylo

from ..external import ToolInfo, find_tool, probe_version, run
from .base import Alignment, BackendError, surrogate

logger = logging.getLogger(__name__)

# Newick reserves these; a label containing one silently corrupts the tree.
_NEWICK_UNSAFE = re.compile(r"[\s(),:;'\[\]]+")

_FASTTREE_NAMES = ("FastTree", "fasttree", "FastTreeMP")


def newick_safe(label: str) -> str:
    """Collapse Newick-reserved characters to underscores.

    The Perl did this with ``s/[\\[\\)\\(\\,\\.\\-\\]\\=]/_/g``, which also destroyed
    dots and hyphens while leaving colons and semicolons -- both structural in
    Newick -- untouched.
    """
    return _NEWICK_UNSAFE.sub("_", label.strip()).strip("_") or "unnamed"


def leaf_order(newick: str) -> list[str]:
    """Tip labels, left to right. The row order of the figure."""
    tree = Phylo.read(io.StringIO(newick), "newick")
    return [tip.name for tip in tree.get_terminals() if tip.name]


def _rename_terminals(newick: str, mapping: dict[str, str]) -> str:
    """Swap surrogate tip labels back for real ones, via the parser rather than regex."""
    tree = Phylo.read(io.StringIO(newick), "newick")
    for tip in tree.get_terminals():
        if tip.name in mapping:
            tip.name = mapping[tip.name]
    for clade in tree.get_nonterminals():
        clade.name = None  # Biopython names inner nodes "Inner1", "Inner2", ...

    out = io.StringIO()
    Phylo.write(tree, out, "newick", format_branch_length="%1.6f")
    return out.getvalue().strip()


def _trivial_newick(labels: Iterable[str]) -> str:
    """A star topology. Every inference method needs at least three taxa."""
    joined = ",".join(newick_safe(label) for label in labels)
    return f"({joined});"


def _check(alignment: Alignment) -> str | None:
    if len(alignment) == 0:
        raise BackendError("cannot build a tree from an empty alignment")
    if alignment.width == 0:
        raise BackendError("cannot build a tree from a zero-width alignment")
    if len(alignment) < 3:
        return _trivial_newick(alignment.ids)
    return None


class FastTreeBuilder:
    """FastTree. Approximately-maximum-likelihood; JTT+CAT for proteins."""

    name = "fasttree"

    def __init__(self) -> None:
        for candidate in _FASTTREE_NAMES:
            try:
                self.path = find_tool(candidate)
                break
            except Exception:  # noqa: PERF203 -- three candidates, tried in order
                continue
        else:
            raise BackendError(
                "FastTree not found on PATH (looked for "
                f"{', '.join(_FASTTREE_NAMES)}). Install it with "
                "`conda install -c bioconda fasttree`, or use --tree nj, which is "
                "pure Python."
            )
        self.version = probe_version(self.path, [], ["-expert"])

    def info(self) -> ToolInfo:
        return ToolInfo("FastTree", self.version, str(self.path))

    def build(self, alignment: Alignment) -> str:
        if (trivial := _check(alignment)) is not None:
            return trivial

        renamed, mapping = surrogate(alignment.sequences)
        fasta = "".join(f">{r.id}\n{r.seq}\n" for r in renamed)

        proc = run([str(self.path), "-quiet", "-nopr"], stdin=fasta)
        newick = proc.stdout.strip()
        if not newick:
            raise BackendError(f"FastTree produced no tree\n{proc.stderr.strip()[-400:]}")

        return _rename_terminals(newick, mapping)


class NeighborJoiningBuilder:
    """Neighbour-joining over a BLOSUM62 distance matrix, in-process.

    Lower quality than maximum likelihood, and quadratic in taxa. Its purpose is to
    remove FastTree from the set of binaries CORASON cannot run without.
    """

    name = "nj"

    def info(self) -> ToolInfo:
        import Bio

        return ToolInfo("neighbour-joining", f"biopython {Bio.__version__}", "in-process")

    def build(self, alignment: Alignment) -> str:
        if (trivial := _check(alignment)) is not None:
            return trivial

        from Bio.Align import MultipleSeqAlignment
        from Bio.Phylo.TreeConstruction import DistanceCalculator, DistanceTreeConstructor
        from Bio.Seq import Seq
        from Bio.SeqRecord import SeqRecord

        renamed, mapping = surrogate(alignment.sequences)
        msa = MultipleSeqAlignment(
            [SeqRecord(Seq(r.seq), id=r.id, description="") for r in renamed]
        )

        matrix = DistanceCalculator("blosum62").get_distance(msa)
        tree = DistanceTreeConstructor().nj(matrix)

        out = io.StringIO()
        Phylo.write(tree, out, "newick")
        return _rename_terminals(out.getvalue(), mapping)
