"""Legacy loader for RAST annotation dumps.

A RAST genome is a pair of files, ``{id}.faa`` and ``{id}.txt``. Only the ``.txt``
is read: it is a 13-column tab-separated table whose last column already holds the
amino-acid sequence, making the ``.faa`` entirely redundant. (Verified on the
bundled example: ``501926.faa`` holds 7283 records; ``501926.txt`` holds those same
7283 CDS rows plus 83 RNA features.)

Columns::

    0  contig_id            7  function
    1  feature_id           8  aliases
    2  type                 9  figfam
    3  location            10  evidence_codes
    4  start               11  nucleotide_sequence
    5  stop                12  aa_sequence
    6  strand

Coordinates are 1-based inclusive, and on the minus strand ``start > stop``.
Both are normalized here to 0-based half-open ``[start, end)``.
"""

from __future__ import annotations

import csv
import logging
from pathlib import Path

from ..models import Contig, Gene, Genome

logger = logging.getLogger(__name__)

_N_COLUMNS = 13
_TYPE = 2
_AA_SEQUENCE = 12


def is_rast_genome(path: Path) -> bool:
    """Whether ``path`` is a RAST ``.txt`` table with an adjacent ``.faa``."""
    return path.suffix == ".txt" and path.with_suffix(".faa").exists()


def load_rast(path: Path, name: str | None = None) -> Genome:
    """Load a RAST ``.txt`` table into a :class:`Genome`.

    Only ``peg`` features (protein-encoding genes) are retained. RNA features
    carry no amino-acid sequence and cannot participate in a protein BLAST, but
    the Perl's ``getInfo`` grep pattern -- ``fig|[0-9]*.[0-9]*.[a-z]*.$peg\\t``,
    with ``[a-z]*`` matching either ``peg`` or ``rna`` -- could match them by
    accident.
    """
    genome = Genome(
        id=path.stem,
        name=name or path.stem,
        source_path=path,
    )

    skipped_no_seq = 0
    by_contig: dict[str, list[Gene]] = {}

    with open(path, newline="") as handle:
        reader = csv.reader(handle, delimiter="\t")
        header = next(reader, None)
        if header is None:
            raise ValueError(f"{path}: file is empty")
        if len(header) < _N_COLUMNS:
            raise ValueError(
                f"{path}: expected {_N_COLUMNS} columns, header has {len(header)}. "
                "Is this a RAST feature table?"
            )

        for row_num, row in enumerate(reader, start=2):
            if len(row) < _N_COLUMNS:
                continue
            if row[_TYPE] != "peg":
                continue

            translation = row[_AA_SEQUENCE].strip().rstrip("*")
            if not translation:
                skipped_no_seq += 1
                continue

            contig_id, feature_id = row[0], row[1]
            try:
                lo, hi = int(row[4]), int(row[5])
            except ValueError:
                logger.warning("%s line %d: unparseable coordinates, skipping", path.name, row_num)
                continue

            # RAST encodes strand both in column 6 and implicitly via start > stop.
            strand = -1 if row[6] == "-" else 1
            start, end = min(lo, hi) - 1, max(lo, hi)

            by_contig.setdefault(contig_id, []).append(
                Gene(
                    id=feature_id,
                    contig=contig_id,
                    index=-1,  # assigned below, after sorting
                    start=start,
                    end=end,
                    strand=strand,
                    product=row[7],
                    translation=translation,
                )
            )

    if skipped_no_seq:
        logger.warning(
            "%s: skipped %d CDS with no amino-acid sequence", path.name, skipped_no_seq
        )

    _finalize_contigs(genome, by_contig)

    if genome.n_genes == 0:
        raise ValueError(f"{path}: no protein-coding features found")

    return genome


def _finalize_contigs(genome: Genome, by_contig: dict[str, list[Gene]]) -> None:
    """Sort each contig's genes by coordinate and assign their positional index."""
    for contig_id, genes in by_contig.items():
        genes.sort(key=lambda g: (g.start, g.end))
        for index, gene in enumerate(genes):
            gene.index = index
        genome.contigs[contig_id] = Contig(
            id=contig_id,
            genes=genes,
            length=max(g.end for g in genes),
        )
