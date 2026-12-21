"""One-time migrator for param-DB cache dirs (full copy -> base + thin overlay)."""
from __future__ import annotations

import argparse
import fcntl
import json
import os
import shutil
import sys
from dataclasses import dataclass, field
from pathlib import Path

from viva_ecoli_core.paramdb import overlay, schema
from viva_ecoli_core.paramdb.fingerprint import (NEUTRALIZE_SEED, base_fit_key,
                                                 fit_content_key)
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
    is untouched in that case. ``env_mismatch`` is True when the dir name is not
    this env's ``fit_content_key`` (future builds here won't reuse the base).
    """
    full_dir = Path(full_dir)
    store_root = Path(store_root)
    if classify_dir(full_dir) != FULL:
        raise ValueError(f"not a FULL param-DB dir: {full_dir}")
    fit_key = full_dir.name
    with open(full_dir / overlay.META_FILENAME, encoding="utf-8") as fh:
        build_params = json.load(fh)["build"]
    base_key = base_fit_key(build_params, neutralize_seed=NEUTRALIZE_SEED)
    env_mismatch = fit_content_key(build_params) != fit_key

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
        shutil.rmtree(backup, ignore_errors=True)
    return {"fit_key": fit_key, "base_key": base_key,
            "bytes_before": bytes_before, "bytes_after": bytes_after,
            "freed": bytes_before - bytes_after,
            "env_mismatch": env_mismatch}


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


@dataclass
class MigrationReport:
    migrated: int = 0
    skipped_thin: int = 0
    skipped_base: int = 0
    skipped_other: int = 0
    failed: int = 0
    total_freed: int = 0      # gross heavy bytes removed from thin dirs
    base_bytes: int = 0       # bytes of the distinct shared base dirs
    net_freed: int = 0        # total_freed - base_bytes
    failures: list = field(default_factory=list)
    warnings: list = field(default_factory=list)


class MigrationLockedError(RuntimeError):
    """Another migrator holds ``<store_root>/.migrate.lock``."""


LOCK_FILENAME = ".migrate.lock"


def _heavy_bytes(d: Path) -> int:
    total = 0
    db = d / schema.DB_FILENAME
    if db.exists():
        total += db.stat().st_size
    total += _dir_bytes(d / schema.ARRAYS_SUBDIR)
    ch = d / overlay.CHASSIS_FILENAME
    if ch.exists():
        total += ch.stat().st_size
    return total


def _migrate_store(store_root, *, dry_run: bool = False, keep_backup: bool = False,
                   verbose: bool = False) -> MigrationReport:
    """Migrate every FULL dir directly under ``store_root`` (fail-closed per dir).

    ``net_freed`` is approximate: a real run counts pre-existing bases in
    ``base_bytes``; dry-run assumes a new base per key and cannot detect collisions.
    """
    store_root = Path(store_root)
    rep = MigrationReport()
    if not dry_run:
        recover_interrupted(store_root)
    base_keys: dict[str, None] = {}          # ordered distinct set
    dry_base_sizes: dict[str, int] = {}
    for child in sorted(store_root.iterdir()):
        if (not child.is_dir() or child.name == TMP_DIRNAME
                or child.name.endswith(BACKUP_SUFFIX)):
            continue
        try:
            kind = classify_dir(child)
        except Exception as exc:
            rep.failed += 1
            rep.failures.append((child.name, repr(exc)))
            continue
        if kind == THIN:
            rep.skipped_thin += 1
        elif kind == BASE:
            rep.skipped_base += 1
        elif kind == OTHER:
            rep.skipped_other += 1
        elif dry_run:
            try:
                with open(child / overlay.META_FILENAME, encoding="utf-8") as fh:
                    bk = base_fit_key(json.load(fh)["build"],
                                      neutralize_seed=NEUTRALIZE_SEED)
                size = _heavy_bytes(child)
            except Exception as exc:
                rep.failed += 1
                rep.failures.append((child.name, repr(exc)))
                continue
            rep.total_freed += size
            dry_base_sizes.setdefault(bk, size)
            if verbose:
                print(f"would migrate {child.name} -> base {bk} ({size} bytes)")
        else:
            try:
                r = migrate_one(child, store_root, keep_backup=keep_backup)
            except Exception as exc:
                rep.failed += 1
                rep.failures.append((child.name, repr(exc)))
                if verbose:
                    print(f"FAILED {child.name}: {exc!r}")
                continue
            rep.migrated += 1
            rep.total_freed += r["freed"]
            base_keys[r["base_key"]] = None
            if r["env_mismatch"]:
                rep.warnings.append(
                    f"{child.name}: dir name != fit_content_key in this env; "
                    f"future builds here will not reuse its migrated base")
            if verbose:
                print(f"migrated {child.name} -> base {r['base_key']} (freed {r['freed']})")
    if not dry_run:
        shutil.rmtree(store_root / TMP_DIRNAME, ignore_errors=True)
    if dry_run:
        rep.base_bytes = sum(dry_base_sizes.values())
    else:
        rep.base_bytes = sum(_dir_bytes(store_root / k) for k in base_keys)
    rep.net_freed = rep.total_freed - rep.base_bytes
    return rep


def migrate_store(store_root, *, dry_run: bool = False, keep_backup: bool = False,
                  verbose: bool = False) -> MigrationReport:
    """Run :func:`_migrate_store` under an exclusive non-blocking store lock.

    Raises :class:`MigrationLockedError` if another migrator holds the lock.
    Dry-run is read-only and takes no lock.
    """
    kw = dict(dry_run=dry_run, keep_backup=keep_backup, verbose=verbose)
    if dry_run:
        return _migrate_store(store_root, **kw)
    lockf = open(Path(store_root) / LOCK_FILENAME, "a")  # "a": no mtime churn
    try:
        try:
            fcntl.flock(lockf, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except OSError as exc:
            raise MigrationLockedError(
                f"another migrator holds {Path(store_root) / LOCK_FILENAME}") from exc
        return _migrate_store(store_root, **kw)
    finally:
        lockf.close()   # closing the fd releases the flock


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(
        description="Migrate full param-DB cache dirs to shared base + thin overlay. "
                    "Run only when no simulation build is writing this store "
                    "(single-process; not safe against concurrent builds).")
    ap.add_argument("store_root")
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--keep-backup", action="store_true")
    ap.add_argument("--verbose", action="store_true")
    a = ap.parse_args(argv)
    if not Path(a.store_root).is_dir():
        print(f"error: store_root is not a directory: {a.store_root}", file=sys.stderr)
        return 2
    try:
        rep = migrate_store(a.store_root, dry_run=a.dry_run,
                            keep_backup=a.keep_backup, verbose=a.verbose)
    except MigrationLockedError as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 3
    mb = 1024 * 1024
    print(f"{'DRY-RUN ' if a.dry_run else ''}migrated={rep.migrated} "
          f"skipped_thin={rep.skipped_thin} skipped_base={rep.skipped_base} "
          f"skipped_other={rep.skipped_other} failed={rep.failed} "
          f"gross_freed={rep.total_freed / mb:.2f}MB base={rep.base_bytes / mb:.2f}MB "
          f"net_freed={rep.net_freed / mb:.2f}MB")
    for name, why in rep.failures:
        print(f"  FAILED {name}: {why}")
    for w in rep.warnings:
        print(f"  WARNING {w}")
    if not a.dry_run and rep.migrated > 0 and rep.net_freed <= 0:
        print("No space saved now: a lone condition can't share a base; dirs were "
              "converted to base+thin so FUTURE conditions/seeds reuse the shared base.")
    return 0 if rep.failed == 0 else 1


if __name__ == "__main__":
    raise SystemExit(main())
