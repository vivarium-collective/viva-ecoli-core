"""One-time migrator for param-DB cache dirs (full copy -> base + thin overlay)."""
from __future__ import annotations

from pathlib import Path

from viva_ecoli_core.paramdb import schema
from viva_ecoli_core.paramdb.overlay import BASE_REF_FILENAME

# DirKind constants
FULL = "full"
THIN = "thin"
BASE = "base"
OTHER = "other"

_INITIAL_STATE = "initial_state.json"


def classify_dir(path) -> str:
    """Classify a cache dir: THIN > FULL > BASE > OTHER."""
    p = Path(path)
    if (p / BASE_REF_FILENAME).exists():
        return THIN
    if (p / schema.DB_FILENAME).exists():
        return FULL if (p / _INITIAL_STATE).exists() else BASE
    return OTHER
