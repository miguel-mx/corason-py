"""Write the output directory.

```
results/
├── report.html          # generated from corason.json
├── figure.svg           # the same figure, static, for a manuscript
├── corason.json         # canonical result
├── clusters.tsv         # one row per gene
├── tree.newick          # absent when no tree was inferred
├── params.json          # exact invocation + backend versions
├── core/                # per-orthogroup and concatenated alignments
└── gbk/                 # one GenBank per cluster
```

Every file is derived from :class:`CorasonResult`. The Perl wrote fifteen intermediate
files into the output directory and then deleted eleven of them in ``cleanFiles()``,
including — with `rm $outname_dir/*.txt` — any file the user had put there themselves.
"""

from __future__ import annotations

import csv
import json
import logging
from pathlib import Path

from ..backends import to_fasta
from ..steps.tree_order import TreeResult
from .genbank import write_genbank
from .html import write_html
from .result import CorasonResult
from .svg import write_svg

logger = logging.getLogger(__name__)

TSV_COLUMNS = (
    "cluster_id",
    "row",
    "organism",
    "genome_id",
    "contig",
    "gene_id",
    "start",
    "end",
    "strand",
    "family",
    "identity",
    "is_anchor",
    "product",
)


def write_outputs(
    result: CorasonResult,
    outdir: Path,
    *,
    ordering: TreeResult | None = None,
) -> list[tuple[str, str]]:
    """Write every artifact. Returns ``(path, note)`` rows for the console summary.

    ``ordering`` carries the alignments, which are large and deliberately absent from
    :class:`CorasonResult`. Without it the ``core/`` directory is skipped.
    """
    outdir.mkdir(parents=True, exist_ok=True)
    written: list[tuple[str, str]] = []

    written.append(_write_json(result, outdir / "corason.json"))
    written.append(_write_params(result, outdir / "params.json"))
    written.append(_write_tsv(result, outdir / "clusters.tsv"))

    if result.newick:
        written.append(_write_newick(result.newick, outdir / "tree.newick"))

    if ordering is not None and ordering.supermatrix is not None:
        written.extend(_write_core(ordering, outdir / "core"))

    written.extend(write_genbank(result, outdir))
    written.extend(write_html(result, outdir))
    written.extend(write_svg(result, outdir))
    return written


def _write_json(result: CorasonResult, path: Path) -> tuple[str, str]:
    path.write_text(result.model_dump_json(indent=2) + "\n", encoding="utf-8")
    return (str(path), "canonical result; report.html is generated from it")


def _write_params(result: CorasonResult, path: Path) -> tuple[str, str]:
    payload = {
        "version": result.version,
        "params": result.params,
        "backends": {k: v.model_dump() for k, v in result.backends.items()},
    }
    path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    return (str(path), "exact invocation and backend versions")


def _write_newick(newick: str, path: Path) -> tuple[str, str]:
    text = newick if newick.endswith("\n") else newick + "\n"
    path.write_text(text, encoding="utf-8")
    return (str(path), "leaf order is the row order of the figure")


def _write_tsv(result: CorasonResult, path: Path) -> tuple[str, str]:
    """One row per gene, in figure order. Coordinates are 1-based inclusive."""
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(TSV_COLUMNS)
        for row, cluster in enumerate(result.ordered_clusters(), start=1):
            for gene in cluster.genes:
                writer.writerow(
                    [
                        cluster.id,
                        row,
                        cluster.organism,
                        cluster.genome_id,
                        cluster.contig,
                        gene.id,
                        gene.start,
                        gene.end,
                        "+" if gene.strand >= 0 else "-",
                        "" if gene.family is None else gene.family,
                        f"{gene.identity:.1f}",
                        "yes" if gene.is_anchor else "",
                        gene.product,
                    ]
                )
    return (str(path), "one row per gene, in figure order")


def _write_core(ordering: TreeResult, coredir: Path) -> list[tuple[str, str]]:
    """The alignments the tree was inferred from.

    In ``core`` mode that is one trimmed alignment per orthogroup plus the concatenated
    supermatrix. In ``anchor`` mode there are no blocks, and ``supermatrix`` holds the
    trimmed alignment of the query's homologs -- named for what it is, not for what the
    core path would have produced.
    """
    coredir.mkdir(parents=True, exist_ok=True)
    written: list[tuple[str, str]] = []

    for block in ordering.blocks:
        if block.alignment is None:
            continue
        path = coredir / f"orthogroup_{block.group_id:03d}.faa"
        path.write_text(to_fasta(block.alignment.sequences), encoding="utf-8")

    if ordering.blocks:
        written.append(
            (str(coredir / "orthogroup_*.faa"), f"{len(ordering.blocks)} trimmed alignments")
        )

    name = "supermatrix.faa" if ordering.method == "core" else "anchors.faa"
    path = coredir / name
    path.write_text(to_fasta(ordering.supermatrix.sequences), encoding="utf-8")
    written.append((str(path), f"{ordering.columns} columns; the tree was inferred from this"))

    return written
