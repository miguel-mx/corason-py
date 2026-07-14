"""Primary loader: GenBank flat files.

GenBank is what antiSMASH emits, what NCBI serves, and what BiG-SCAPE and clinker
consume. Each record in the file becomes a :class:`Contig`.

This loader is deliberately defensive about the things that differ between a RAST
dump, an NCBI RefSeq download, a Prokka run, and a funannotate fungal annotation:

* **Identifiers** fall back ``locus_tag`` -> ``protein_id`` -> ``gene`` ->
  synthesized. No integer is ever parsed out of an identifier.
* **Isoforms** -- several CDS sharing one ``locus_tag`` -- collapse to one gene. A
  locus is one arrow in the figure and one position in a neighborhood.
* **Compound locations** (``join(...)``, spliced eukaryotic CDS) keep their exon
  extents. The Perl read two integer columns and could not represent an intron,
  which is why the fungal pipeline shipped alongside it was never usable.
* **Translations** are taken from ``/translation`` when present and derived from
  the contig sequence otherwise, honoring ``/transl_table``.
* **Pseudogenes** are skipped rather than translated into nonsense.
"""

from __future__ import annotations

import logging
from pathlib import Path

from Bio import SeqIO
from Bio.Seq import Seq

from ..models import Contig, Gene, Genome
from .rast import _finalize_contigs

logger = logging.getLogger(__name__)

GENBANK_SUFFIXES = frozenset({".gbk", ".gb", ".gbff", ".genbank"})

_DEFAULT_TRANSL_TABLE = 11  # bacterial / archaeal / plant plastid


def is_genbank(path: Path) -> bool:
    return path.suffix.lower() in GENBANK_SUFFIXES


def load_genbank(path: Path, name: str | None = None) -> Genome:
    """Load every record of a GenBank file into one :class:`Genome`."""
    genome = Genome(id=path.stem, name=name or "", source_path=path)

    by_contig: dict[str, list[Gene]] = {}
    contig_lengths: dict[str, int | None] = {}
    counts = _SkipCounts()

    for record in SeqIO.parse(path, "genbank"):
        contig_id = record.id or record.name
        if not contig_id or contig_id == "<unknown id>":
            contig_id = f"{path.stem}_{len(by_contig) + 1}"

        if record.id and record.id not in genome.accessions:
            genome.accessions.append(record.id)
        if not genome.name:
            genome.name = record.annotations.get("organism", "") or ""

        contig_lengths[contig_id] = len(record.seq) if _has_sequence(record.seq) else None
        genes: list[Gene] = []

        for feature in record.features:
            if feature.type != "CDS":
                continue
            gene = _build_gene(feature, record, contig_id, len(genes), counts)
            if gene is not None:
                genes.append(gene)

        genes = _collapse_isoforms(genes, counts)
        if genes:
            by_contig[contig_id] = genes

    if not genome.name:
        genome.name = path.stem

    counts.report(path)
    _finalize_contigs(genome, by_contig)

    # _finalize_contigs infers length from gene extents; prefer the true record length.
    for contig_id, length in contig_lengths.items():
        if length is not None and contig_id in genome.contigs:
            genome.contigs[contig_id].length = length

    if genome.n_genes == 0:
        raise ValueError(f"{path}: no usable CDS features found")

    return genome


class _SkipCounts:
    """Tally of features dropped during parsing, reported once rather than per-feature."""

    def __init__(self) -> None:
        self.pseudo = 0
        self.untranslatable = 0
        self.ambiguous = 0
        self.no_strand = 0
        self.isoforms = 0

    def report(self, path: Path) -> None:
        if self.pseudo:
            logger.warning("%s: skipped %d pseudogene CDS", path.name, self.pseudo)
        if self.isoforms:
            logger.warning(
                "%s: collapsed %d CDS sharing a locus_tag (alternative start codons or "
                "ribosomal frameshifts); kept the longest product of each locus",
                path.name,
                self.isoforms,
            )
        if self.untranslatable:
            logger.warning(
                "%s: skipped %d CDS with no /translation and no derivable sequence",
                path.name,
                self.untranslatable,
            )
        if self.ambiguous:
            logger.warning(
                "%s: skipped %d CDS lying entirely in an assembly gap (all-N)",
                path.name,
                self.ambiguous,
            )
        if self.no_strand:
            logger.warning(
                "%s: %d CDS had no strand; assumed forward", path.name, self.no_strand
            )


def _collapse_isoforms(genes: list[Gene], counts: _SkipCounts) -> list[Gene]:
    """One gene per identifier. Several CDS may legitimately share a ``locus_tag``.

    Real NCBI annotation records isoforms of one locus as separate CDS features that
    share its ``locus_tag`` and differ only in ``protein_id``. In *E. coli* K-12 there
    are nine such loci: alternative start codons (``mrcB``/PBP-1Bgamma, ``clpB``/ClpB80,
    ``cobB``/CobB-S, and ``infB``, which has three) and programmed ribosomal frameshifts
    (``dnaX`` tau/gamma, ``copA``), the latter carrying ``join()`` locations.

    Keeping both would be wrong twice over. ``Gene.index`` is the gene's *ordinal along
    its contig*, so a duplicated locus pushes every later gene along and a ``--radius 10``
    window would span fewer real genes than it claims. And the figure would draw two
    overlapping arrows for one locus, which is not what a reader of a synteny diagram
    understands an arrow to mean.

    The longest product wins -- it is the primary, full-length isoform in every case
    above -- with coordinates and the identifier breaking ties, so the choice never
    depends on the order features happen to appear in the file.
    """
    best: dict[str, Gene] = {}
    order: list[str] = []

    for gene in genes:
        held = best.get(gene.id)
        if held is None:
            best[gene.id] = gene
            order.append(gene.id)
            continue
        counts.isoforms += 1
        if _isoform_key(gene) < _isoform_key(held):
            best[gene.id] = gene

    return [best[gene_id] for gene_id in order]


def _isoform_key(gene: Gene) -> tuple[int, int, int, str]:
    return (-len(gene.translation), gene.start, gene.end, gene.translation)


def _has_sequence(seq: Seq | None) -> bool:
    """Whether a record carries real residues, as opposed to a CONTIG stub."""
    if seq is None or len(seq) == 0:
        return False
    try:
        bytes(seq)
    except Exception:  # Bio.Seq raises UndefinedSequenceError for CONTIG-only records
        return False
    return True


def _build_gene(feature, record, contig_id: str, ordinal: int, counts: _SkipCounts) -> Gene | None:
    if "pseudo" in feature.qualifiers or "pseudogene" in feature.qualifiers:
        counts.pseudo += 1
        return None

    translation = _translation(feature, record, counts)
    if not translation:
        return None

    location = feature.location
    parts = [(int(p.start), int(p.end)) for p in location.parts]
    is_compound = len(parts) > 1

    strand = location.strand
    if strand is None:
        # Mixed-strand compound features, or an unstranded record.
        counts.no_strand += 1
        strand = 1

    return Gene(
        id=_gene_id(feature, contig_id, ordinal),
        contig=contig_id,
        index=-1,  # assigned by _finalize_contigs, after sorting
        start=int(location.start),
        end=int(location.end),
        strand=1 if strand >= 0 else -1,
        product=_first(feature, "product") or "hypothetical protein",
        translation=translation,
        is_compound=is_compound,
        parts=parts if is_compound else [],
    )


def _gene_id(feature, contig_id: str, ordinal: int) -> str:
    """Stable identifier, preferring the most specific qualifier available."""
    for key in ("locus_tag", "protein_id", "gene"):
        value = _first(feature, key)
        if value:
            return value
    return f"{contig_id}_cds_{ordinal + 1}"


def _first(feature, key: str) -> str | None:
    values = feature.qualifiers.get(key)
    return values[0].strip() if values else None


def _translation(feature, record, counts: _SkipCounts) -> str | None:
    """The protein sequence, from ``/translation`` or derived from the contig.

    Deriving it is the funannotate / bare-Prokka case: an annotation with coordinates
    and no precomputed protein. Two details decide whether the result is right.

    ``/transl_table`` -- *Mycoplasma* uses code 4, where ``TGA`` is tryptophan rather
    than a stop. Translating its 524 CDS under the bacterial default truncates 142 of
    the first 200 proteins at the first internal ``TGA``.

    ``/codon_start`` and the initiator -- a CDS may begin with ``GTG``, ``TTG``, ``ATT``
    or ``CTG``, all of which encode methionine *as an initiator* and valine, leucine or
    isoleucine anywhere else. GenBank writes ``M``; a naive ``translate()`` writes the
    literal residue, differing from the record's own ``/translation`` in exactly the
    first position -- for *M. genitalium*, in 61 of 504 proteins. ``cds=True`` applies
    the initiator rule, verifies the reading frame and requires a terminal stop, so a
    partial or frameshifted CDS falls back to a plain translation rather than vanishing.
    """
    stated = _first(feature, "translation")
    if stated:
        return stated.replace(" ", "").rstrip("*")

    if not _has_sequence(record.seq):
        counts.untranslatable += 1
        return None

    table = _first(feature, "transl_table") or str(_DEFAULT_TRANSL_TABLE)
    try:
        table_id = int(table)
        nucleotides = feature.extract(record.seq)
        # /codon_start is 1-based: 2 or 3 means the feature opens mid-codon, as a CDS
        # truncated by a contig edge does.
        offset = int(_first(feature, "codon_start") or 1) - 1
        nucleotides = nucleotides[offset:]
    except Exception:
        counts.untranslatable += 1
        return None

    try:
        protein = nucleotides.translate(table=table_id, cds=True)
    except Exception:
        # Not a well-formed CDS: partial, internal stop, or no terminal stop. Translate
        # what is there. Trimming to whole codons avoids Biopython's partial-codon warning.
        whole = nucleotides[: len(nucleotides) // 3 * 3]
        try:
            protein = whole.translate(table=table_id, to_stop=True)
        except Exception:
            counts.untranslatable += 1
            return None

    protein = str(protein).rstrip("*")
    if not protein:
        counts.untranslatable += 1
        return None

    # A CDS annotated across an assembly gap translates to a run of X. Draft genomes
    # are full of these; admitting them would seed the BLAST database with nonsense.
    if set(protein) <= {"X"}:
        counts.ambiguous += 1
        return None

    return protein
