"""The command line. Thin: arguments -> ``RunParams`` -> :func:`corason.run.run` -> write.

Every default lives in :mod:`corason.config`, not here, so the CLI and a future HTTP
endpoint validate the same constraints against one definition. ``corason.pl`` kept its
defaults in a ``GetOptions`` block and *printed* different ones from its usage text
(``cluster_radio`` 15 vs 10, ``rescale`` 8500 vs 85000).

The legacy spellings ``-q``, ``-s``, ``--rast_ids``, ``--e_value``, ``--cluster_radio``,
``--e_cluster`` and ``--e_core`` are accepted as aliases, so the tutorial published with
the Nature Chemical Biology paper keeps working:

```
corason run -q ctg2_515.query -rast_ids Example.Ids -s 501926
```

``--list`` is not accepted. It was documented as taking genome indices with ranges
(``1,2,4:6``) but ``makeDB()`` opened ``GENOMES/$element.faa``, so a range looked for
``GENOMES/4.faa``. Use ``--genomes`` with paths.
"""

from __future__ import annotations

import logging
import sys
from pathlib import Path
from typing import Optional

import typer
from pydantic import ValidationError

from . import __version__
from .backends import BackendError
from .config import (
    DEFAULT_CORE_FRACTION,
    DEFAULT_E_CLUSTER,
    DEFAULT_E_CORE,
    DEFAULT_EVALUE,
    DEFAULT_MIN_BITSCORE,
    DEFAULT_MIN_SHARED_FAMILIES,
    DEFAULT_RADIUS,
    RunParams,
)
from .console import Console
from .run import PIPELINE_ERRORS, run as run_pipeline

app = typer.Typer(
    add_completion=False,
    no_args_is_help=True,
    help="CORASON — find and compare the genomic context of a query enzyme.",
)


def _version_callback(value: bool) -> None:
    if value:
        typer.echo(f"corason {__version__}")
        raise typer.Exit()


@app.callback()
def main(
    version: bool = typer.Option(
        False, "--version", callback=_version_callback, is_eager=True,
        help="Show the version and exit.",
    ),
) -> None:
    """CORASON: CORe Analysis of Syntenic Orthologs to prioritize Natural Product BGCs."""


@app.command()
def run(  # noqa: PLR0913 -- a CLI is a parameter list
    query: Path = typer.Option(
        ..., "--query", "-q", help="FASTA file holding the query protein."
    ),
    genomes: list[Path] = typer.Option(
        ..., "--genomes", "-g",
        help="Directories, globs, or genome files. Repeatable. GenBank or legacy RAST.",
    ),
    reference: str = typer.Option(
        ..., "--reference", "-s", "--special_org",
        help="The genome the query came from: filename stem, accession, or organism name.",
    ),
    out: Path = typer.Option(Path("./results"), "--out", "-o", help="Output directory."),
    names: Optional[Path] = typer.Option(
        None, "--names", "--rast-ids", "--rast_ids",
        help="TSV overriding organism names. Only needed when GenBank metadata is poor.",
    ),
    # -- thresholds --------------------------------------------------------
    evalue: float = typer.Option(
        DEFAULT_EVALUE, "--e-value", "--e_value", "-e",
        help="Significance for the query's homologs.",
    ),
    min_bitscore: float = typer.Option(
        DEFAULT_MIN_BITSCORE, "--bitscore", "-b",
        help="Minimum bit score for the query's homologs. 0 disables.",
    ),
    radius: int = typer.Option(
        DEFAULT_RADIUS, "--radius", "--cluster_radio", "-c",
        help="Genes on each side of the hit. The window is symmetric: 2r+1 genes.",
    ),
    e_cluster: float = typer.Option(
        DEFAULT_E_CLUSTER, "--e-cluster", "--e_cluster",
        help="Significance for assigning a neighbour to a reference gene family.",
    ),
    e_core: float = typer.Option(
        DEFAULT_E_CORE, "--e-core", "--e_core",
        help="Significance for the all-vs-all search that builds orthogroups.",
    ),
    core_fraction: float = typer.Option(
        DEFAULT_CORE_FRACTION, "--core-fraction",
        help="Fraction of clusters an orthogroup must span to count as core. "
        "1.0 matches the original; lower it for draft genomes.",
    ),
    min_shared_families: int = typer.Option(
        DEFAULT_MIN_SHARED_FAMILIES, "--min-shared-families",
        help="Gene families a cluster must share with the reference, "
        "excluding the query's own.",
    ),
    # -- backends ----------------------------------------------------------
    preset: str = typer.Option(
        "default", "--preset", help="default | legacy | pure-python."
    ),
    search: Optional[str] = typer.Option(None, "--search", help="blast | diamond."),
    aligner: Optional[str] = typer.Option(None, "--aligner", help="pyfamsa | muscle."),
    trim: Optional[str] = typer.Option(None, "--trim", help="trimal | gblocks | none."),
    trim_method: str = typer.Option("automated1", "--trim-method", help="trimAl method."),
    tree: Optional[str] = typer.Option(None, "--tree", help="fasttree | nj."),
    # -- execution ---------------------------------------------------------
    threads: int = typer.Option(1, "--threads", "-t", help="Threads for the search."),
    keep_work: bool = typer.Option(
        False, "--keep-work", help="Keep the scratch directory (BLAST databases)."
    ),
    # -- output ------------------------------------------------------------
    quiet: bool = typer.Option(False, "--quiet", help="Only warnings and errors."),
    verbose: bool = typer.Option(False, "--verbose", "-v", help="Per-stage timings."),
    log_format: str = typer.Option(
        "text", "--log-format", help="text | json (one event per line)."
    ),
    emit_json: bool = typer.Option(
        False, "--emit-json",
        help="Write corason.json to stdout too. Progress moves to stderr, "
        "so `corason run ... --emit-json | jq` works.",
    ),
) -> None:
    """Find the query's homologs and compare their genomic neighborhoods."""
    logging.basicConfig(
        level=logging.DEBUG if verbose else logging.WARNING,
        format="%(name)s: %(message)s",
        stream=sys.stderr,
    )

    console = Console(
        # The result owns stdout under --emit-json; feedback must not corrupt it.
        stream=sys.stderr if emit_json else sys.stdout,
        quiet=quiet,
        verbose=verbose,
        log_format=log_format,
    )

    try:
        params = RunParams.build(
            preset=preset,
            search=search,
            aligner=aligner,
            trim=trim,
            tree=tree,
            query=query,
            genomes=genomes,
            reference=reference,
            out=out,
            names=names,
            evalue=evalue,
            min_bitscore=min_bitscore,
            radius=radius,
            e_cluster=e_cluster,
            e_core=e_core,
            core_fraction=core_fraction,
            min_shared_families=min_shared_families,
            trim_method=trim_method,
            threads=threads,
            keep_work=keep_work,
        )
    # BackendError, not just ValueError: `--preset bogus` is rejected by resolve_preset()
    # inside build(), and an unknown preset is a bad argument, not a failed run.
    except (ValidationError, ValueError, BackendError) as exc:
        console.error("invalid arguments", _first_problem(exc))
        raise typer.Exit(code=2) from exc

    try:
        outcome = run_pipeline(params, console)
    except PIPELINE_ERRORS as exc:
        console.error(str(exc))
        raise typer.Exit(code=1) from exc

    if emit_json:
        sys.stdout.write(outcome.result.model_dump_json(indent=2) + "\n")


def _first_problem(exc: Exception) -> str:
    """Pydantic reports every failure; a user acts on the first one."""
    if isinstance(exc, ValidationError):
        errors = exc.errors()
        if errors:
            field = ".".join(str(part) for part in errors[0]["loc"]) or "argument"
            return f"{field}: {errors[0]['msg']}"
    return str(exc)


if __name__ == "__main__":  # pragma: no cover
    app()
