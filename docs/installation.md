# Installation

CORASON needs **Python 3.10 or newer** and **one external binary: BLAST+**. Everything
else is a pip wheel.

That is the whole story. The rest of this page explains the options, and what to do when
something is missing.

---

## The short version

```bash
pip install -r requirements.txt
pip install -e .

# BLAST+ — the one required binary
conda install -c bioconda blast     # or: apt install ncbi-blast+ / brew install blast

corason run --query query.faa --genomes ./genomes/ --reference 501926 --out ./results/
```

Check it worked:

```bash
corason --version
```

---

## What needs installing, and what does not

| | Tool | Needed? | If it is missing |
|---|---|---|---|
| search | **BLAST+** (`makeblastdb`, `blastp`) | **required** | CORASON cannot run |
| aligner | FAMSA | bundled — `pip install pyfamsa` | — |
| trimmer | trimAl | bundled — `pip install pytrimal` | — |
| tree | FastTree | recommended | pass `--tree nj` (pure Python) |

The Perl needed MUSCLE, Gblocks, FastTree, `newick_utils` (`nw_display`, `nw_labels`,
`nw_topology`) and BLAST+ — five external installs, one of them a 2002 binary shipped as
a `.tar.Z`. Alignment and trimming now run **in-process** through `pyfamsa` and
`pytrimal`, which are ordinary wheels, and the tree is drawn by CORASON rather than by
`nw_display`. Only BLAST+ remains, because the pipeline's thresholds are stated as BLAST
E-values.

### A completely binary-free install?

Not quite. `--preset pure-python` removes FastTree but still uses BLAST+ for the
similarity search. Replacing that too (with `pyswrd`/`pyopal`) is noted as future work in
[PLAN.md](../PLAN.md) §4 — it is deferred because those libraries have not been confirmed
to produce E-values comparable to BLAST's, and the defaults `1e-15` and `1e-3` are stated
in those terms.

---

## Option 1 — pip (recommended)

Works anywhere, and gives you a full run.

```bash
python3 -m venv .venv
source .venv/bin/activate

pip install -r requirements.txt
pip install -e .
```

Then install BLAST+ by whatever route your machine prefers:

```bash
conda install -c bioconda blast          # any platform
sudo apt install ncbi-blast+             # Debian / Ubuntu
brew install blast                       # macOS
```

FastTree is worth adding — it is a better tree than neighbour-joining and it is one file:

```bash
conda install -c bioconda fasttree
```

Without it, use the pure-Python path:

```bash
corason run ... --preset pure-python
```

which selects BLAST+ · FAMSA · trimAl · Biopython neighbour-joining. This is a real,
supported configuration and is exercised by the test suite.

## Option 2 — conda

If you would rather not install binaries by hand, or you want `--preset legacy`:

```bash
conda env create -f environment.yml
conda activate corason
pip install -e .
```

This adds MUSCLE and Gblocks alongside BLAST+ and FastTree, so `--preset legacy`
reproduces the 2019 toolchain. See [usage.md](usage.md#presets) for when that matters.

---

## Verifying the install

### Before the first run — the preflight check

`tools/check_requirements.py` answers one question: *can this machine run CORASON?* It
imports nothing but the standard library, so it still works when the install itself is
what is broken — a checker that imports `pydantic` dies on the very machine it exists to
diagnose.

```bash
python3 tools/check_requirements.py
```

```
CORASON preflight check

Python
  ok        Python           3.12.2

Python packages
  ok        biopython        1.87  (>= 1.83)
  ok        pyfamsa          0.7.0  (>= 0.7)
  ok        pytrimal         0.8.5  (>= 0.8)
  ok        networkx         3.6.1  (>= 3.0)
  ok        pydantic         2.13.4  (>= 2.0)
  ok        typer            0.26.8  (>= 0.12)
  ok        rich             15.0.0  (>= 13.0)

External tools
  ok        makeblastdb      2.17.0+
  ok        blastp           2.17.0+
  ok        FastTree         2.2.0
  ok        muscle           3.8.1551
  ok        Gblocks          present (not probed: no version flag)
  absent    diamond          only for --search diamond
                             -> conda install -c bioconda diamond

CORASON
  ok        corason          0.1.0

Presets available
  yes       default
  yes       pure-python
  yes       legacy

Ready to run CORASON. Usable presets: default, pure-python, legacy
```

It exits **0** when a run is possible and **1** when it is not, and every failing line
carries the command that fixes it. An `absent` optional tool — `diamond`, above — is not
a failure; it only narrows which `--preset` and `--search` values you can use, which is
what the *Presets available* block summarises.

| Flag | Use |
|---|---|
| `--json` | the same report, for a script or CI job to consume |
| `-v` | show the resolved path of every binary |
| `--requirements PATH` | check against a different `requirements.txt` |

`-v` is the one to reach for when the wrong conda environment is active and the `blastp`
on `PATH` is not the `blastp` you meant.

The check parses `requirements.txt` rather than duplicating it, so it cannot drift from
the file it checks. It never executes Gblocks: Gblocks has no version flag, and answers
an unexpected argument with an interactive menu that re-prompts on EOF, so presence on
`PATH` is all that can safely be established. Every other probe runs with stdin closed
and a deadline.

### At the start of every run

CORASON constructs and version-probes every backend **before** the first stage runs, and
prints what it found:

```
Backends
  search      BLAST+ 2.17.0+                    /opt/conda/envs/corason/bin/blastp
  aligner     pyfamsa 0.7.0                     in-process
  trimmer     pytrimal (automated1) 0.8.5       in-process
  tree        FastTree 2.2.0                    /opt/conda/envs/corason/bin/FastTree
```

A missing binary is therefore a **startup error with an install command attached**, not a
failure forty minutes into a job:

```
Error: 'makeblastdb' not found on PATH. Install it with `conda install -c bioconda blast`.
       See docs/installation.md.
```

(The Perl called `system("muscle ...")` and never checked the return code, so an absent
MUSCLE produced an empty alignment file and the run continued to a meaningless tree.)

### The test suite

To run it:

```bash
pip install -e '.[dev]'
pytest -q
```

Tests that need a binary skip cleanly when it is absent, so a pip-only install still
gives a green run — with a larger skip count.

---

## Troubleshooting

**`'makeblastdb' not found on PATH`** — BLAST+ is not installed, or not in the shell
CORASON is running in. `which makeblastdb` should print a path. Inside a conda
environment, confirm it is *activated*, not merely created.

**`pip install pytrimal` fails to build** — you are on a platform with no prebuilt wheel.
Either install via conda (`conda install -c bioconda trimal` is *not* enough — CORASON
uses the library, not the binary), or run with `--trim none`, which skips trimming
entirely. Trimming improves the tree; skipping it does not invalidate the run.

**`FastTree not found on PATH (looked for FastTree, fasttree, FastTreeMP)`** — either
install it, or pass `--tree nj`. The error names all three spellings because the binary
is packaged under different names on different distributions.

**Gblocks hangs** — only reachable via `--preset legacy` or `--trim gblocks`. Gblocks
opens an interactive menu on any invocation it does not understand and ignores EOF on
stdin, so it waits forever. CORASON puts a deadline on every external call and will kill
it, but if you are invoking Gblocks yourself, that is why. Prefer the default `--trim
trimal`.

**Results differ from the 2019 paper** — expected, and intentional. FAMSA is not MUSCLE
and trimAl is not Gblocks, so branch lengths and occasionally the leaf order differ.
Several outright bugs in the Perl are also fixed rather than reproduced. Every difference
is catalogued in [perl-differences.md](perl-differences.md). Use `--preset legacy` to get
closer to the original toolchain.
