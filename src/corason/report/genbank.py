"""One GenBank record per cluster, for downstream tools (clinker, antiSMASH, Artemis).

Re-derived from ``GbkCreator.pl``, which is broken in a way nothing downstream tolerates:

```perl
my $seq_obj = Bio::Seq->new(-seq => "aaaaaaa", -display_id => "$originalcontig");
```

Every record carries a seven-base sequence, while its CDS features are annotated at their
real coordinates on the source contig -- routinely in the millions. The features lie
entirely outside the sequence. Biopython and Artemis both reject the result; clinker
reads the features and ignores the sequence, which is the only reason the file was ever
useful.

Two honest departures:

**Coordinates are made local to the cluster.** Features are shifted so the cluster begins
at position 1, and the record's length is the cluster's span. Nothing then lies outside
the sequence.

**The nucleotide sequence is `N`, and says so.** Neither loader retains contig DNA: RAST
``.txt`` has no nucleotide column at all, and the GenBank loader keeps translations. A run
of `N` of the correct length is the truthful representation of "the coordinates are real,
the bases are not recorded" -- and it is what lets the record parse. A `/note` on the
source feature states it, so nobody mistakes the file for an assembly.

Each CDS keeps its ``/translation``, so clinker's own alignment works, and carries the
CORASON gene family as ``/note`` for cross-referencing with ``corason.json``.

**Spliced CDS keep their exons**, written as ``join(...)``. The Perl could not have done
this -- it read two integer coordinate columns from a flat table -- and it is why
``run_funannotate_pipeline.sh`` sits unused in the original repository.
"""

from __future__ import annotations

import logging
from pathlib import Path

from Bio.Seq import Seq
from Bio.SeqFeature import CompoundLocation, FeatureLocation, SeqFeature
from Bio.SeqIO import write as seqio_write
from Bio.SeqRecord import SeqRecord

from .result import ClusterOut, CorasonResult, GeneOut

logger = logging.getLogger(__name__)

UNKNOWN_BASES_NOTE = (
    "nucleotide sequence not retained by CORASON; positions are true offsets "
    "within this cluster, bases are placeholders"
)


def write_genbank(result: CorasonResult, outdir: Path) -> list[tuple[str, str]]:
    """Write ``gbk/<cluster>.gbk`` for every cluster, in figure order."""
    gbkdir = outdir / "gbk"
    gbkdir.mkdir(parents=True, exist_ok=True)

    for cluster in result.ordered_clusters():
        record = cluster_record(cluster)
        path = gbkdir / f"{_safe(cluster.id)}.gbk"
        with path.open("w", encoding="utf-8") as handle:
            seqio_write(record, handle, "genbank")

    logger.debug("wrote %d GenBank records", len(result.clusters))
    return [
        (str(gbkdir / "*.gbk"), f"{len(result.clusters)} clusters, one record each")
    ]


def cluster_record(cluster: ClusterOut) -> SeqRecord:
    """A GenBank record for one cluster, with coordinates local to it.

    ``ClusterOut`` coordinates are 1-based inclusive. Biopython's ``FeatureLocation`` is
    0-based half-open, which is exactly the internal convention -- so the conversion made
    in ``result.py`` is undone here rather than being done twice in different directions.
    """
    span = cluster.end - cluster.start + 1
    record = SeqRecord(
        Seq("N" * span),
        id=_accession(cluster),
        name=_accession(cluster),
        description=f"{cluster.organism} {cluster.contig} CORASON cluster",
        annotations={
            "molecule_type": "DNA",
            "organism": cluster.organism,
            "source": cluster.organism,
            "topology": "linear",
            "data_file_division": "BCT",
            "comment": UNKNOWN_BASES_NOTE,
        },
    )

    record.features.append(
        SeqFeature(
            FeatureLocation(0, span),
            type="source",
            qualifiers={
                "organism": [cluster.organism],
                "mol_type": ["genomic DNA"],
                "note": [
                    UNKNOWN_BASES_NOTE,
                    f"source contig {cluster.contig} "
                    f"{cluster.start}..{cluster.end}",
                ],
            },
        )
    )

    for gene in cluster.genes:
        qualifiers: dict[str, list[str]] = {
            "locus_tag": [gene.id],
            "product": [gene.product or "hypothetical protein"],
            "translation": [gene.translation],
        }
        notes = []
        if gene.family is not None:
            notes.append(f"CORASON gene family {gene.family}")
            notes.append(f"{gene.identity:.1f}% identity to the reference cluster")
        else:
            notes.append("no homolog in the reference cluster")
        if gene.is_anchor:
            notes.append("query homolog; this cluster is centred on it")
        qualifiers["note"] = notes

        record.features.append(
            SeqFeature(_location(gene, cluster.start), type="CDS", qualifiers=qualifiers)
        )

    return record


def _location(gene: GeneOut, offset: int) -> FeatureLocation | CompoundLocation:
    """The CDS location, made local to the cluster.

    A spliced gene becomes ``join(...)``. Emitting one interval spanning its introns
    would produce a feature whose span disagrees with its own ``/translation`` -- for
    yeast ``RPS17A`` that is 809 bp of feature for a 136 aa protein needing 411 -- and
    anything that re-translates the record gets nonsense.

    ``ClusterOut`` coordinates are 1-based inclusive; Biopython wants 0-based half-open,
    which is what the pipeline used before ``result.py`` converted them.
    """
    strand = 1 if gene.strand >= 0 else -1
    if not gene.parts:
        return FeatureLocation(gene.start - offset, gene.end - offset + 1, strand=strand)

    # Parts arrive in transcription order, so a minus-strand gene's descend. Biopython
    # and GenBank both expect exactly that, so the order is preserved rather than sorted.
    return CompoundLocation(
        [
            FeatureLocation(start - offset, end - offset + 1, strand=strand)
            for start, end in gene.parts
        ]
    )


def _accession(cluster: ClusterOut) -> str:
    """GenBank LOCUS names must be short and free of spaces."""
    return _safe(cluster.id)[:20] or "CLUSTER"


def _safe(text: str) -> str:
    return "".join(char if char.isalnum() or char in "._-" else "_" for char in text)
