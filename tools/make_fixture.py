"""Build the test fixture from the bundled CORASON example.

Produces a three-genome mini-dataset in both input formats. Each genome is carved
down to a window of CDS around the *real* BLAST homolog of the query, with
coordinates re-based to the start of that window. Small enough for a fast test
suite, real enough to drive the whole pipeline.

    tests/data/query.faa
    tests/data/genomes_rast/{id}.txt   + {id}.faa
    tests/data/genomes_gbk/{id}.gbk

The two formats describe the same genes, so the loaders can be tested for
equivalence. RNA features falling inside the window are retained in the RAST
tables (and absent from the GenBank), which exercises the CDS-only filter.

Run from the repo root, with BLAST+ on PATH:

    python tools/make_fixture.py

This is a developer tool, not part of the package or the test suite.
"""

from __future__ import annotations

import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import SeqFeature, SimpleLocation
from Bio.SeqRecord import SeqRecord

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))

from corason.io import load_names, load_rast  # noqa: E402
from corason.models import Gene, Genome  # noqa: E402

EXAMPLE = Path("/home/ccmunam/Dev/corason-conda/EXAMPLE")
OUT = Path(__file__).resolve().parent.parent / "tests" / "data"

REFERENCE = "501926"
N_GENOMES = 3
WINDOW = 30  # CDS retained either side of the homolog


def main() -> None:
    for tool in ("makeblastdb", "blastp"):
        if not shutil.which(tool):
            sys.exit(f"{tool} not found on PATH. Activate an env with BLAST+.")

    query = EXAMPLE / "ctg2_515.query"
    names = load_names(EXAMPLE / "Example.Ids")

    print("Loading example genomes ...")
    genomes = {
        gid: load_rast(EXAMPLE / "GENOMES" / f"{gid}.txt", name=name)
        for gid, name in names.items()
    }

    print("BLASTing query to find real homologs ...")
    best = blast_best_hits(query, genomes)
    chosen = pick_genomes(best)

    print(f"\nSelected {len(chosen)} genomes:")
    for gid in chosen:
        gene, bits = best[gid]
        peg = gene.id.split(".peg.")[-1]
        print(f"  {gid}  {genomes[gid].name[:36]:<36} peg.{peg:<6} {bits:.0f} bits")

    rast_dir = OUT / "genomes_rast"
    gbk_dir = OUT / "genomes_gbk"
    for d in (rast_dir, gbk_dir):
        shutil.rmtree(d, ignore_errors=True)
        d.mkdir(parents=True)
    shutil.copy(query, OUT / "query.faa")

    print("\nWriting fixture ...")
    for gid in chosen:
        genome = genomes[gid]
        hit = best[gid][0]
        contig = genome.contigs[hit.contig]

        window, truncated = contig.neighborhood(hit.index, WINDOW)
        offset = min(g.start for g in window)
        end = max(g.end for g in window)

        rows = read_rast_rows(EXAMPLE / "GENOMES" / f"{gid}.txt", hit.contig)
        coding = {r[1]: r[11].strip().upper() for r in rows[1:] if len(r) > 11}
        kept = shift_rows(rows, {g.id for g in window}, offset, end)

        write_rast(rast_dir, gid, kept)
        write_genbank(gbk_dir / f"{gid}.gbk", genome, hit.contig, window, coding, offset, end)

        n_rna = sum(1 for r in kept[1:] if r[2] != "peg")
        print(
            f"  {gid}: {len(window):>3} CDS  (+{n_rna} RNA)  span {end - offset:>6} bp"
            f"  hit at index {min(hit.index, WINDOW)}"
            f"{'  [contig-truncated]' if truncated else ''}"
        )

    total = sum(f.stat().st_size for f in OUT.rglob("*") if f.is_file())
    print(f"\nFixture written to {OUT}  ({total / 1024:.0f} KB)")


def blast_best_hits(query: Path, genomes: dict[str, Genome]) -> dict[str, tuple[Gene, float]]:
    """Best homolog of the query in each genome, as (Gene, bitscore)."""
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        faa = tmp / "all.faa"
        index: dict[str, tuple[str, Gene]] = {}
        with open(faa, "w") as fh:
            for gid, genome in genomes.items():
                for gene in genome.genes():
                    tag = f"{gid}|{gene.id}"
                    index[tag] = (gid, gene)
                    fh.write(f">{tag}\n{gene.translation}\n")

        subprocess.run(
            ["makeblastdb", "-in", str(faa), "-dbtype", "prot", "-out", str(tmp / "db")],
            check=True, capture_output=True,
        )
        proc = subprocess.run(
            ["blastp", "-db", str(tmp / "db"), "-query", str(query),
             "-outfmt", "6 sseqid bitscore", "-evalue", "1e-15", "-max_target_seqs", "500"],
            check=True, capture_output=True, text=True,
        )

    best: dict[str, tuple[Gene, float]] = {}
    for line in proc.stdout.splitlines():
        sseqid, raw = line.split("\t")
        gid, gene = index[sseqid]
        bits = float(raw)
        if gid not in best or bits > best[gid][1]:
            best[gid] = (gene, bits)
    return best


def pick_genomes(best: dict[str, tuple[Gene, float]]) -> list[str]:
    """The reference, plus the next best-scoring genomes."""
    if REFERENCE not in best:
        sys.exit(f"query has no hit in reference genome {REFERENCE}")
    others = sorted((g for g in best if g != REFERENCE), key=lambda g: -best[g][1])
    return [REFERENCE, *others[: N_GENOMES - 1]]


def read_rast_rows(txt: Path, contig_id: str) -> list[list[str]]:
    """Header row, plus every row belonging to ``contig_id``."""
    with open(txt) as fh:
        header = next(fh).rstrip("\n").split("\t")
        rows = [header]
        rows.extend(
            parts
            for line in fh
            if (parts := line.rstrip("\n").split("\t")) and parts[0] == contig_id
        )
    return rows


def shift_rows(
    rows: list[list[str]], keep_ids: set[str], offset: int, end: int
) -> list[list[str]]:
    """Keep the windowed CDS and any RNA inside the span, re-basing coordinates.

    RAST coordinates are 1-based inclusive with ``start > stop`` on the minus
    strand, so both columns shift by the same 0-based offset.
    """
    kept = [rows[0]]
    for row in rows[1:]:
        if len(row) < 13:
            continue
        lo, hi = int(row[4]), int(row[5])
        low, high = min(lo, hi), max(lo, hi)

        in_window = row[1] in keep_ids
        rna_inside = row[2] != "peg" and low > offset and high <= end
        if not (in_window or rna_inside):
            continue

        shifted = list(row)
        shifted[4], shifted[5] = str(lo - offset), str(hi - offset)
        kept.append(shifted)
    return kept


def write_rast(out_dir: Path, gid: str, rows: list[list[str]]) -> None:
    with open(out_dir / f"{gid}.txt", "w") as fh:
        for row in rows:
            fh.write("\t".join(row) + "\n")

    # The .faa is redundant with column 12, but the RAST loader keys off its existence.
    with open(out_dir / f"{gid}.faa", "w") as fh:
        for row in rows[1:]:
            if row[2] == "peg" and row[12].strip():
                fh.write(f">{row[1]}\n{row[12].strip()}\n")


def write_genbank(
    path: Path,
    genome: Genome,
    contig_id: str,
    window: list[Gene],
    coding: dict[str, str],
    offset: int,
    end: int,
) -> None:
    """Emit the window as a GenBank record, reconstructing its nucleotide sequence.

    RAST stores each CDS's coding sequence (already reverse-complemented on the
    minus strand). Splicing those back onto an N-filled contig at their recorded
    coordinates yields a record whose /translation can be *derived* as well as
    read -- which is what lets the tests exercise the translation fallback path.
    """
    nucleotides = ["N"] * (end - offset)
    for gene in window:
        seq = coding.get(gene.id, "")
        if len(seq) != gene.length:
            continue  # coordinates and stored CDS disagree; leave as N
        placed = str(Seq(seq).reverse_complement()) if gene.strand == -1 else seq
        nucleotides[gene.start - offset : gene.end - offset] = list(placed)

    accession = _accession(contig_id)
    record = SeqRecord(
        Seq("".join(nucleotides)),
        id=accession,
        name=accession.split(".")[0][:16],
        description=f"{genome.name} contig {accession}",
        annotations={
            "molecule_type": "DNA",
            "organism": genome.name,
            "source": genome.name,
            "topology": "linear",
            "data_file_division": "BCT",
        },
    )

    for gene in window:
        record.features.append(
            SeqFeature(
                SimpleLocation(gene.start - offset, gene.end - offset, strand=gene.strand),
                type="CDS",
                qualifiers={
                    "locus_tag": [gene.id],
                    "product": [gene.product],
                    "translation": [gene.translation],
                    "transl_table": ["11"],
                },
            )
        )

    SeqIO.write(record, path, "genbank")


def _accession(contig_id: str) -> str:
    """``gi|925499314|gb|LGDR01000273.1|`` -> ``LGDR01000273.1``."""
    parts = [p for p in contig_id.split("|") if p]
    return parts[-1] if parts else contig_id


if __name__ == "__main__":
    main()
