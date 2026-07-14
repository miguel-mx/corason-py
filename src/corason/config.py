"""Run parameters: every default, in one place.

``RunParams`` is the entire input to :func:`corason.run`. It is a pydantic model so
that the CLI, and one day a FastAPI endpoint, validate identical constraints against
a single definition rather than two that drift.

Deliberately absent: verbosity, ``--quiet``, ``--log-format``. Those describe how a
*particular* invocation talks to a *particular* terminal, not what the pipeline should
compute. A web worker submitting a job has no use for them, and folding them in here
would put them in the request schema. They live on the CLI and are handed to
:class:`corason.console.Console`.

Also absent: ``rescale`` (Perl default 85000), which scaled the fixed-width SVG canvas.
The HTML report reflows, so there is nothing to scale.
"""

from __future__ import annotations

from pathlib import Path
from typing import Literal

from pydantic import BaseModel, ConfigDict, Field, field_validator, model_validator

from .backends import PRESETS, TRIMAL_METHODS, resolve_preset

SearchChoice = Literal["blast", "diamond"]
AlignChoice = Literal["pyfamsa", "muscle"]
TrimChoice = Literal["trimal", "gblocks", "none"]
TreeChoice = Literal["fasttree", "nj"]
PresetChoice = Literal["default", "legacy", "pure-python"]

# Perl defaults, from corason.pl's GetOptions block. Kept where they encode a
# methodological choice; replaced where they encoded a bug (see docs/perl-differences.md).
DEFAULT_EVALUE = 1e-15
"""``-e_value``. Minimum significance for the query's homologs. Perl: 1E-15."""

DEFAULT_MIN_BITSCORE = 0.0
"""``-bitscore``. Perl: 0, i.e. disabled."""

DEFAULT_RADIUS = 10
"""``-cluster_radio``. Genes on each side of the hit. Perl: 10, but see below."""

DEFAULT_E_CLUSTER = 1e-3
"""``-e_cluster``. Significance for assigning a neighbor to a reference gene family."""

DEFAULT_E_CORE = 1e-3
"""``-e_core``. Significance for the all-vs-all search that builds orthogroups."""

DEFAULT_CORE_FRACTION = 1.0
"""Fraction of clusters an orthogroup must appear in to count as core.

The Perl hardcoded "all of them" (``awk '$1 > $NUM-1'``). One cluster truncated at a
contig edge therefore collapsed the core to zero and silently downgraded the run to a
single-gene tree. 1.0 reproduces that; lower it for draft genomes.
"""

DEFAULT_MIN_SHARED_FAMILIES = 2
"""Gene families a cluster must share with the reference, excluding the query's own.

The Perl asked for ``>= 3`` *distinct column-4 values*, a count that included the
``0`` no-homolog sentinel and the query's hardcoded ``1``. Because ``0`` appears only
when a cluster happens to contain a gene with no homolog, two clusters with identical
shared-family content received opposite verdicts. 2 is the threshold its comment
claimed. See docs/perl-differences.md.
"""


class RunParams(BaseModel):
    """A complete, validated CORASON invocation."""

    model_config = ConfigDict(frozen=True, extra="forbid")

    # -- inputs ------------------------------------------------------------
    query: Path
    """FASTA file holding the query protein."""

    genomes: list[Path] = Field(min_length=1)
    """Directories, globs, or explicit genome files. Expanded by ``io.loader.discover``."""

    reference: str
    """The genome the query came from: filename stem, accession, or organism name."""

    out: Path
    names: Path | None = None
    """Optional TSV overriding organism names, for GenBank records with poor metadata."""

    # -- thresholds --------------------------------------------------------
    evalue: float = DEFAULT_EVALUE
    min_bitscore: float = DEFAULT_MIN_BITSCORE
    radius: int = DEFAULT_RADIUS
    e_cluster: float = DEFAULT_E_CLUSTER
    e_core: float = DEFAULT_E_CORE
    core_fraction: float = DEFAULT_CORE_FRACTION
    min_shared_families: int = DEFAULT_MIN_SHARED_FAMILIES

    # -- backends ----------------------------------------------------------
    search: SearchChoice = "blast"
    aligner: AlignChoice = "pyfamsa"
    trim: TrimChoice = "trimal"
    trim_method: str = "automated1"
    tree: TreeChoice = "fasttree"

    # -- execution ---------------------------------------------------------
    threads: int = 1
    keep_work: bool = False

    @field_validator("evalue", "e_cluster", "e_core")
    @classmethod
    def _positive_evalue(cls, v: float, info) -> float:
        # The Perl checked `if ($e_value < 0)`, admitting 0 -- which BLAST rejects
        # forty minutes later, from inside a subprocess.
        if v <= 0:
            raise ValueError(f"{info.field_name} must be greater than 0, got {v}")
        return v

    @field_validator("radius")
    @classmethod
    def _positive_radius(cls, v: int) -> int:
        if v < 1:
            raise ValueError(f"radius must be at least 1, got {v}")
        return v

    @field_validator("min_bitscore")
    @classmethod
    def _non_negative_bitscore(cls, v: float) -> float:
        if v < 0:
            raise ValueError(f"min_bitscore cannot be negative, got {v}")
        return v

    @field_validator("core_fraction")
    @classmethod
    def _fraction(cls, v: float) -> float:
        if not 0 < v <= 1:
            raise ValueError(f"core_fraction must lie in (0, 1], got {v}")
        return v

    @field_validator("min_shared_families")
    @classmethod
    def _non_negative_families(cls, v: int) -> int:
        if v < 0:
            raise ValueError(f"min_shared_families cannot be negative, got {v}")
        return v

    @field_validator("threads")
    @classmethod
    def _positive_threads(cls, v: int) -> int:
        if v < 1:
            raise ValueError(f"threads must be at least 1, got {v}")
        return v

    @field_validator("trim_method")
    @classmethod
    def _known_trim_method(cls, v: str) -> str:
        if v not in TRIMAL_METHODS:
            raise ValueError(
                f"unknown trimAl method {v!r}; choose from {', '.join(TRIMAL_METHODS)}"
            )
        return v

    @model_validator(mode="after")
    def _inputs_exist(self) -> RunParams:
        """Fail before probing backends, so a typo costs a second, not a BLAST db."""
        if not self.query.is_file():
            raise ValueError(f"--query {self.query}: no such file")
        for path in self.genomes:
            if not path.exists():
                raise ValueError(f"--genomes {path}: no such file or directory")
        if self.names is not None and not self.names.is_file():
            raise ValueError(f"--names {self.names}: no such file")
        return self

    @classmethod
    def build(
        cls,
        *,
        preset: PresetChoice = "default",
        search: str | None = None,
        aligner: str | None = None,
        trim: str | None = None,
        tree: str | None = None,
        **kwargs: object,
    ) -> RunParams:
        """Resolve ``--preset`` first, then let explicit backend flags override it.

        ``None`` means "not given on the command line". This is why the CLI declares
        those four options with a ``None`` default rather than the real one: without
        it, ``--preset legacy --tree nj`` could not be distinguished from
        ``--preset legacy`` alone.
        """
        chosen = resolve_preset(preset)
        explicit = {"search": search, "aligner": aligner, "trim": trim, "tree": tree}
        chosen.update({k: v for k, v in explicit.items() if v is not None})
        return cls(**chosen, **kwargs)  # type: ignore[arg-type]

    @property
    def preset_equivalent(self) -> str | None:
        """The preset name matching this backend selection, if any. For the banner."""
        selection = {
            "search": self.search,
            "aligner": self.aligner,
            "trim": self.trim,
            "tree": self.tree,
        }
        for name, preset in PRESETS.items():
            if preset == selection:
                return name
        return None
