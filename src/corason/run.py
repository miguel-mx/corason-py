"""``run(params) -> RunOutcome`` -- the whole pipeline, as a library call.

The shaping constraint from PLAN.md §5: an importable library with no ``cwd`` dependence,
no globals, and one serialization point, so that a future FastAPI worker and today's CLI
both just call this function. ``1_Context_text.pl`` hardcodes the relative path
``GENOMES/``, so the Perl only runs if you ``cd EXAMPLE`` first, and each stage
communicates with the next through files in the output directory.

Backends are probed *before* any stage runs. A missing binary is then a startup error
with a remedy attached, rather than a failure forty minutes into a job -- which is what
``system("muscle ...")`` gives you when MUSCLE is absent, since the Perl never checks a
return code.
"""

from __future__ import annotations

import logging
import tempfile
import time
from contextlib import contextmanager
from dataclasses import dataclass
from pathlib import Path
from typing import Iterator

from .backends import BackendError, BackendSet, build_backends
from .config import RunParams
from .console import Console
from .external import ToolError, ToolNotFound, ToolTimeout
from .io.loader import ReferenceNotFound, discover, load_genomes, resolve_reference
from .report import CorasonResult, build_result, write_outputs
from .steps.context import ContextError, build_context, load_query
from .steps.filter import FilterError, filter_clusters
from .steps.orthogroups import OrthoGroupError, build_orthogroups
from .steps.tree_order import TreeOrderError, TreeResult, order_clusters

logger = logging.getLogger(__name__)

PIPELINE_ERRORS = (
    BackendError,
    ContextError,
    FilterError,
    OrthoGroupError,
    TreeOrderError,
    ReferenceNotFound,
    ToolNotFound,
    ToolError,
    ToolTimeout,
)
"""Everything ``run()`` raises that is the user's problem, not a bug.

The CLI turns these into an error message with a remedy and exit status 1. Anything else
reaching the top level is a defect and keeps its traceback.

The three ``Tool*`` errors are plain ``RuntimeError`` subclasses, *not* ``BackendError``.
Omitting them means an absent BLAST+ -- the single most likely thing to go wrong on a
first run -- surfaces as a traceback instead of the remedy ``ToolNotFound`` carefully
put in its message.
"""

_TREE_NOTE = {
    "core": "concatenated core supermatrix",
    "anchor": "query homologs only (no core to concatenate)",
    "bitscore": "none inferred; rows ordered by bit score",
}


@dataclass(frozen=True, slots=True)
class RunOutcome:
    """What a completed run produced."""

    result: CorasonResult
    ordering: TreeResult
    outputs: list[tuple[str, str]]
    """``(path, note)`` per artifact written."""


def run(params: RunParams, console: Console | None = None) -> RunOutcome:
    """Execute the pipeline. Raises one of :data:`PIPELINE_ERRORS` on user error."""
    console = console or Console(quiet=True)
    started = time.perf_counter()

    backends = build_backends(
        search=params.search,
        aligner=params.aligner,
        trim=params.trim,
        trim_method=params.trim_method,
        tree=params.tree,
        threads=params.threads,
    )

    console.banner(_version(), _banner_rows(params))
    console.backends(backends.report())

    with _workdir(params) as work:
        outcome = _pipeline(params, console, backends, work)

    console.summary(_summary_rows(outcome), outcome.outputs)
    console.finish(time.perf_counter() - started)
    return outcome


def _pipeline(
    params: RunParams, console: Console, backends: BackendSet, work: Path
) -> RunOutcome:
    with console.stage("Loading genomes") as stage:
        genomes = load_genomes(params.genomes, params.names)
        reference = resolve_reference(genomes, params.reference)
        query = load_query(params.query, console.warn)
        stage.detail(
            f"{len(genomes)} genomes",
            f"{sum(g.n_genes for g in genomes):,} CDS",
            f"reference {reference.name}",
        )

    with console.stage("Finding homologs and neighborhoods") as stage:
        context = build_context(
            query=query,
            genomes=genomes,
            reference=reference,
            params=params,
            search=backends.search,
            workdir=work,
            warn=console.warn,
        )
        stage.detail(
            f"{context.n_hits} hits @ e <= {params.evalue:g}",
            f"±{params.radius} genes",
            f"{len(context.families)} gene families",
        )

    with console.stage("Filtering clusters") as stage:
        filtered = filter_clusters(
            context.clusters,
            min_shared_families=params.min_shared_families,
            families=context.families,
            warn=console.warn,
        )
        stage.detail(
            f"{filtered.n_kept} kept of {context.n_hits}",
            f">= {params.min_shared_families} shared families",
        )

    with console.stage("Detecting the core") as stage:
        ortho = build_orthogroups(
            clusters=filtered.kept,
            params=params,
            search=backends.search,
            workdir=work,
            warn=console.warn,
        )
        stage.detail(
            f"{len(ortho.groups)} orthogroups",
            f"{ortho.n_core} core",
            f"in >= {ortho.required_clusters} of {ortho.n_clusters} clusters",
        )

    with console.stage("Building tree and report") as stage:
        ordering = order_clusters(
            clusters=filtered.kept,
            ortho=ortho,
            align=backends.aligner,
            trim=backends.trimmer,
            tree=backends.tree,
            warn=console.warn,
        )
        result = build_result(
            params=params,
            context=context,
            filtered=filtered,
            ortho=ortho,
            ordering=ordering,
            backends=dict(backends.report()),
            warnings=console.warnings,
            n_genomes=len(genomes),
        )
        outputs = write_outputs(result, params.out, ordering=ordering)
        stage.detail(
            f"{len(ordering.order)} taxa",
            f"{ordering.columns} aa supermatrix" if ordering.columns else "no alignment",
            _TREE_NOTE[ordering.method],
        )

    return RunOutcome(result=result, ordering=ordering, outputs=outputs)


# ---------------------------------------------------------------------------
# scaffolding
# ---------------------------------------------------------------------------


@contextmanager
def _workdir(params: RunParams) -> Iterator[Path]:
    """Scratch space for BLAST databases. Removed unless ``--keep-work``.

    The Perl wrote fifteen intermediates into the *output* directory and deleted eleven
    in ``cleanFiles()`` -- including ``rm $outname_dir/*.txt``, which takes any file the
    user had put there.
    """
    if params.keep_work:
        work = params.out / "work"
        work.mkdir(parents=True, exist_ok=True)
        logger.debug("keeping work directory %s", work)
        yield work
        return

    with tempfile.TemporaryDirectory(prefix="corason-") as tmp:
        yield Path(tmp)


def _version() -> str:
    from . import __version__

    return __version__


def _banner_rows(params: RunParams) -> list[tuple[str, str]]:
    files = discover(params.genomes)
    return [
        ("Query", params.query.name),
        ("Genomes", f"{len(files)} files"),
        ("Reference", params.reference),
        ("Output", str(params.out)),
    ]


def _summary_rows(outcome: RunOutcome) -> list[tuple[str, str]]:
    stats = outcome.result.stats
    rows = [
        (
            "Clusters",
            f"{stats.clusters_kept} retained of {stats.clusters_found} candidates",
        ),
        ("Core genes", str(stats.core_orthogroups)),
        ("Tree", _TREE_NOTE[outcome.result.order_method]),
    ]
    if stats.paralogous_orthogroups:
        rows.append(
            (
                "Excluded",
                f"{stats.paralogous_orthogroups} orthogroups with two genes in one cluster",
            )
        )
    return rows
