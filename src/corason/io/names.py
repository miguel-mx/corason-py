"""Optional organism-name override table.

In GenBank mode names come from the ``SOURCE``/``ORGANISM`` records, so no table is
needed. RAST mode has no embedded names, so the original ``Example.Ids`` file is
still read here:

    501926<TAB>6666666.279397<TAB>Streptomyces sp. H021 LGDR01

Column 0 is the key (the genome's filename stem) and the *last* column is the
display name. A two-column ``id<TAB>name`` file works identically, which is the
form to use for non-RAST inputs that need a name override.
"""

from __future__ import annotations

import csv
import logging
from pathlib import Path

logger = logging.getLogger(__name__)


def load_names(path: Path) -> dict[str, str]:
    """Parse a names table into ``{genome_id: organism_name}``."""
    names: dict[str, str] = {}

    with open(path, newline="") as handle:
        for row in csv.reader(handle, delimiter="\t"):
            if not row or not row[0].strip():
                continue
            key = row[0].strip().removesuffix(".faa")
            if len(row) < 2:
                logger.warning("%s: no name for %r, ignoring row", path.name, key)
                continue
            names[key] = row[-1].strip()

    if not names:
        raise ValueError(f"{path}: no usable rows found")
    return names
