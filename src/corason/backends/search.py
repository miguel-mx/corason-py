"""Protein similarity search.

Default is BLAST+, the only binary CORASON strictly requires. DIAMOND is available
for large genome sets, where it is orders of magnitude faster at comparable recall.

Identifiers are surrogated before every invocation. BLAST treats ``|`` as a seqid
separator and rewrites headers containing it -- the exact character the Perl built
its identifiers around (``fig|6666666.279397.peg.231|501926``).
"""

from __future__ import annotations

import logging
import tempfile
from pathlib import Path
from typing import Iterable

from ..external import ToolInfo, find_tool, probe_version, run
from .base import Database, Hit, Sequence, surrogate, to_fasta

logger = logging.getLogger(__name__)

# qseqid sseqid pident evalue bitscore
_COLUMNS = ("qseqid", "sseqid", "pident", "evalue", "bitscore")


def _parse_hits(
    stdout: str,
    query_ids: dict[str, str],
    subject_ids: dict[str, str],
    min_bitscore: float,
) -> list[Hit]:
    hits: list[Hit] = []
    for line in stdout.splitlines():
        if not line.strip():
            continue
        qseqid, sseqid, pident, evalue, bitscore = line.split("\t")[: len(_COLUMNS)]
        score = float(bitscore)
        if score < min_bitscore:
            continue
        hits.append(
            Hit(
                query=query_ids.get(qseqid, qseqid),
                subject=subject_ids.get(sseqid, sseqid),
                identity=float(pident),
                evalue=float(evalue),
                bitscore=score,
            )
        )
    return hits


class BlastSearch:
    """NCBI BLAST+ (``makeblastdb`` + ``blastp``)."""

    name = "blast"

    def __init__(self) -> None:
        hint = (
            "Install it with `conda install -c bioconda blast`. "
            "See docs/installation.md."
        )
        self.makeblastdb = find_tool("makeblastdb", hint=hint)
        self.blastp = find_tool("blastp", hint=hint)
        self.version = probe_version(self.blastp, ["-version"])

    def info(self) -> ToolInfo:
        return ToolInfo("BLAST+", self.version, str(self.blastp))

    def make_db(self, sequences: Iterable[Sequence], prefix: Path) -> Database:
        renamed, mapping = surrogate(sequences)
        if not renamed:
            raise ValueError("cannot build a BLAST database from zero sequences")

        prefix.parent.mkdir(parents=True, exist_ok=True)
        faa = prefix.with_suffix(".faa")
        faa.write_text(to_fasta(renamed))

        run([str(self.makeblastdb), "-in", str(faa), "-dbtype", "prot", "-out", str(prefix)])
        logger.debug("built BLAST db %s (%d sequences)", prefix, len(renamed))
        return Database(path=prefix, backend=self.name, ids=mapping)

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
        query_records = list(queries)
        if not query_records:
            return []

        renamed, mapping = surrogate(query_records)

        with tempfile.TemporaryDirectory(prefix="corason-blast-") as tmp:
            query_file = Path(tmp) / "query.faa"
            query_file.write_text(to_fasta(renamed))

            argv = [
                str(self.blastp),
                "-db", str(db.path),
                "-query", str(query_file),
                "-outfmt", "6 " + " ".join(_COLUMNS),
                "-evalue", repr(evalue),
                "-num_threads", str(threads),
            ]
            # blastp defaults to 500 subjects. An all-vs-all over a whole genome set
            # would be silently truncated, so the ceiling is always explicit.
            argv += ["-max_target_seqs", str(max_targets if max_targets else db.size or 500)]

            proc = run(argv)

        return _parse_hits(proc.stdout, mapping, db.ids, min_bitscore)


class DiamondSearch:
    """DIAMOND. Same interface, built for large genome sets."""

    name = "diamond"

    def __init__(self, sensitivity: str = "--very-sensitive") -> None:
        self.path = find_tool(
            "diamond",
            hint="Install it with `conda install -c bioconda diamond`, "
            "or use the default (--search blast).",
        )
        self.version = probe_version(self.path, ["--version"])
        self.sensitivity = sensitivity

    def info(self) -> ToolInfo:
        return ToolInfo("DIAMOND", self.version, str(self.path))

    def make_db(self, sequences: Iterable[Sequence], prefix: Path) -> Database:
        renamed, mapping = surrogate(sequences)
        if not renamed:
            raise ValueError("cannot build a DIAMOND database from zero sequences")

        prefix.parent.mkdir(parents=True, exist_ok=True)
        faa = prefix.with_suffix(".faa")
        faa.write_text(to_fasta(renamed))

        run([str(self.path), "makedb", "--in", str(faa), "-d", str(prefix), "--quiet"])
        return Database(path=prefix.with_suffix(".dmnd"), backend=self.name, ids=mapping)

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
        query_records = list(queries)
        if not query_records:
            return []

        renamed, mapping = surrogate(query_records)

        with tempfile.TemporaryDirectory(prefix="corason-diamond-") as tmp:
            query_file = Path(tmp) / "query.faa"
            query_file.write_text(to_fasta(renamed))

            argv = [
                str(self.path), "blastp",
                "-d", str(db.path),
                "-q", str(query_file),
                "--outfmt", "6", *_COLUMNS,
                "-e", repr(evalue),
                "--threads", str(threads),
                self.sensitivity,
                "--quiet",
                # 0 means "report all", matching the explicit BLAST ceiling above.
                "--max-target-seqs", str(max_targets if max_targets else 0),
            ]
            proc = run(argv)

        return _parse_hits(proc.stdout, mapping, db.ids, min_bitscore)
