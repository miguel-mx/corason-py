"""Format autodetection and genome-set loading.

``--genomes`` accepts a directory, a glob, or explicit paths, in either GenBank or
legacy RAST form. This replaces the Perl's ``--list 1,2,4:6`` syntax, which was
documented as genome *indices* but consumed as *filenames* -- so a range like
``4:6`` looked for ``GENOMES/4.faa`` and only bare job ids ever worked.
"""

from __future__ import annotations

import logging
from pathlib import Path

from ..models import Genome
from .genbank import GENBANK_SUFFIXES, is_genbank, load_genbank
from .names import load_names
from .rast import is_rast_genome, load_rast

logger = logging.getLogger(__name__)


class ReferenceNotFound(LookupError):
    """Raised when ``--reference`` matches no loaded genome."""


def discover(paths: list[Path]) -> list[Path]:
    """Expand directories into the genome files they contain.

    A directory yields its GenBank files if it has any, else its RAST ``.txt``
    tables. Mixing the two formats in one directory is not supported: the RAST
    ``.txt`` is a lossy projection of the same data and silently loading both
    would double-count genomes.
    """
    found: list[Path] = []

    for path in paths:
        if path.is_file():
            found.append(path)
            continue
        if not path.is_dir():
            raise FileNotFoundError(f"{path}: no such file or directory")

        genbanks = sorted(p for p in path.iterdir() if is_genbank(p))
        if genbanks:
            found.extend(genbanks)
            continue

        rast = sorted(p for p in path.iterdir() if is_rast_genome(p))
        if rast:
            found.extend(rast)
            continue

        raise FileNotFoundError(
            f"{path}: no genome files found. Expected GenBank "
            f"({', '.join(sorted(GENBANK_SUFFIXES))}) or RAST .faa/.txt pairs."
        )

    if not found:
        raise FileNotFoundError("no genome files found")
    return found


def load_genomes(paths: list[Path], names_file: Path | None = None) -> list[Genome]:
    """Load every genome in ``paths``, applying an optional name override table."""
    names = load_names(names_file) if names_file else {}
    genomes: list[Genome] = []

    for path in discover(paths):
        override = names.get(path.stem)
        if is_genbank(path):
            genome = load_genbank(path, name=override)
        elif is_rast_genome(path):
            genome = load_rast(path, name=override)
        else:
            raise ValueError(
                f"{path}: unrecognized genome format. Expected a GenBank file, or a "
                f"RAST .txt table with a sibling {path.stem}.faa."
            )
        genomes.append(genome)

    _disambiguate(genomes)
    return genomes


def resolve_reference(genomes: list[Genome], token: str) -> Genome:
    """Find the genome named by ``--reference``.

    Accepts a filename stem, an accession, or an organism name. The Perl accepted
    only a bare RAST job id.
    """
    matches = [g for g in genomes if g.matches(token)]

    if len(matches) == 1:
        return matches[0]
    if not matches:
        known = ", ".join(sorted(g.id for g in genomes)[:8])
        raise ReferenceNotFound(
            f"--reference {token!r} matched no genome. Loaded: {known}"
            f"{' ...' if len(genomes) > 8 else ''}"
        )
    ambiguous = ", ".join(g.id for g in matches)
    raise ReferenceNotFound(
        f"--reference {token!r} is ambiguous, matching {len(matches)} genomes: {ambiguous}. "
        "Use a filename stem or an accession."
    )


def _disambiguate(genomes: list[Genome]) -> None:
    """Make organism names unique.

    Names become Newick leaf labels, where duplicates make the tree ambiguous and
    silently collapse rows in the figure. Uniqueness is the invariant; the accession
    is only the preferred way to achieve it. Two files carved from the same record
    share an accession, so it is used only when it actually separates the group.
    """
    groups: dict[str, list[Genome]] = {}
    for genome in genomes:
        groups.setdefault(genome.name, []).append(genome)

    for name, group in groups.items():
        if len(group) == 1:
            continue

        accessions = [g.accessions[0] if g.accessions else None for g in group]
        distinct = all(accessions) and len(set(accessions)) == len(accessions)
        logger.warning(
            "%d genomes share the organism name %r; disambiguating with %s",
            len(group),
            name,
            "accession" if distinct else "filename",
        )
        for genome in group:
            suffix = genome.accessions[0] if distinct else genome.id
            genome.name = f"{name} {suffix}"

    _enforce_unique_names(genomes)


def _enforce_unique_names(genomes: list[Genome]) -> None:
    """Last resort: two genomes may still collide if they share a filename stem."""
    taken: set[str] = set()
    for genome in genomes:
        if genome.name not in taken:
            taken.add(genome.name)
            continue
        ordinal = 2
        while f"{genome.name} {ordinal}" in taken:
            ordinal += 1
        logger.warning("organism name %r is still duplicated; suffixing", genome.name)
        genome.name = f"{genome.name} {ordinal}"
        taken.add(genome.name)
