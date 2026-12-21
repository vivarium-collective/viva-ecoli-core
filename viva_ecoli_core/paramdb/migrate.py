"""One-time migrator for param-DB cache dirs (full copy -> base + thin overlay)."""
from __future__ import annotations

import json
import os
import shutil
from pathlib import Path

from viva_ecoli_core.paramdb import overlay, schema
from viva_ecoli_core.paramdb.fingerprint import NEUTRALIZE_SEED, base_fit_key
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


# Swap / recovery contract:
#   backup suffix  BACKUP_SUFFIX  (``<fit_key>.migrating``, sibling of the dir)
#   temp thin dirs <store_root>/TMP_DIRNAME/<fit_key>/
# Order: (a) split+verify into tmp, (b) rename full -> .migrating,
# (c) rename tmp -> full, (d) rmtree backup. Nothing heavy is removed before (d).
BACKUP_SUFFIX = ".migrating"
TMP_DIRNAME = ".migrate-tmp"


def _dir_bytes(path) -> int:
    total = 0
    for root, _dirs, files in os.walk(path):
        for f in files:
            try:
                total += os.path.getsize(os.path.join(root, f))
            except OSError:
                pass
    return total


def migrate_one(full_dir, store_root, *, keep_backup: bool = False) -> dict:
    """Convert one FULL cache dir to base + thin overlay with a crash-safe swap.

    Verification errors from ``split_to_base_overlay`` propagate; the original
    is untouched in that case.
    """
    full_dir = Path(full_dir)
    store_root = Path(store_root)
    if classify_dir(full_dir) != FULL:
        raise ValueError(f"not a FULL param-DB dir: {full_dir}")
    fit_key = full_dir.name
    with open(full_dir / overlay.META_FILENAME, encoding="utf-8") as fh:
        build_params = json.load(fh)["build"]
    base_key = base_fit_key(build_params, neutralize_seed=NEUTRALIZE_SEED)

    tmp = store_root / TMP_DIRNAME / fit_key
    if tmp.exists():
        shutil.rmtree(tmp)
    bytes_before = _dir_bytes(full_dir)
    try:
        overlay.split_to_base_overlay(full_dir, store_root, base_key, fit_key,
                                      overlay_dir=tmp)
    except BaseException:
        shutil.rmtree(tmp, ignore_errors=True)
        raise
    bytes_after = _dir_bytes(tmp)

    backup = Path(str(full_dir) + BACKUP_SUFFIX)
    # Process-crash-safe, NOT power-loss-safe (no fsync); assumes a single
    # process (no concurrent migrate/recover). A keep_backup backup is cleaned
    # by the next run's recover_interrupted.
    os.rename(full_dir, backup)
    try:
        os.rename(tmp, full_dir)
    except BaseException:
        if not full_dir.exists():
            os.rename(backup, full_dir)
        raise
    if not keep_backup:
        shutil.rmtree(backup)
    return {"fit_key": fit_key, "base_key": base_key,
            "bytes_before": bytes_before, "bytes_after": bytes_after,
            "freed": bytes_before - bytes_after}


def recover_interrupted(store_root) -> list[str]:
    """Resolve interrupted swaps under ``store_root``; return recovered fit keys."""
    store_root = Path(store_root)
    recovered: list[str] = []
    if store_root.is_dir():
        for backup in sorted(store_root.glob("*" + BACKUP_SUFFIX)):
            if not backup.is_dir():
                continue
            primary = store_root / backup.name[: -len(BACKUP_SUFFIX)]
            if primary.exists() and classify_dir(primary) in (THIN, FULL):
                shutil.rmtree(backup)               # primary is good; never delete it
            else:
                if primary.exists():                # partial/invalid primary
                    shutil.rmtree(primary)
                os.rename(backup, primary)          # crash between (b) and (c)
            recovered.append(primary.name)
    shutil.rmtree(store_root / TMP_DIRNAME, ignore_errors=True)
    return recovered
