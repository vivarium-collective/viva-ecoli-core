"""Content-addressed store for parameter DBs (Phase 2, Task 4).

A :class:`ParamStore` lays each fit's parameter DB out at
``<store_root>/<content_key>/`` and writes it atomically under a file lock,
mirroring the temp-dir + ``os.rename`` + ``flock`` pattern in
``viva_ecoli_core.core._write_sim_input_bundle``: the DB is built into a sibling
temp directory and only renamed into place once complete, so a concurrent reader
sees either no directory or a COMPLETE one — never a half-written DB. A second
concurrent builder of the same key blocks on the lock, then finds the first
builder's result and does not rebuild.
"""
from __future__ import annotations

import os
import shutil
import tempfile
from pathlib import Path

from viva_ecoli_core.paramdb import schema

try:  # POSIX file locking; absent on non-POSIX, where single-writer still holds
    import fcntl
except ImportError:  # pragma: no cover - non-POSIX
    fcntl = None


class ParamStore:
    """A directory of content-addressed parameter DBs."""

    def __init__(self, store_root):
        self.store_root = Path(store_root)

    def path_for(self, key: str) -> Path:
        """The directory a DB with content ``key`` lives (or would live) at."""
        return self.store_root / key

    def is_hit(self, key: str, marker: str = schema.DB_FILENAME) -> bool:
        """True iff a COMPLETE entry is stored for ``key`` (the ``marker`` file
        — the DB for a full/base dir, ``base_ref.json`` for a thin overlay dir —
        is present; only a fully-built dir is ever renamed into place)."""
        return (self.path_for(key) / marker).exists()

    def store_atomic(self, key: str, build_fn, *,
                     marker: str = schema.DB_FILENAME) -> Path:
        """Build the DB for ``key`` via ``build_fn(target_dir)`` and store it
        atomically; return its directory.

        ``build_fn`` is handed a fresh staging directory to write the DB into.
        The staging dir is renamed onto ``path_for(key)`` only after
        ``build_fn`` returns, under an exclusive lock on ``<dir>.lock``. If the
        key was built by a concurrent process while we waited for the lock,
        ``build_fn`` is NOT called and the existing directory is returned.
        """
        target = self.path_for(key)
        parent = target.parent
        parent.mkdir(parents=True, exist_ok=True)

        lock_path = str(target) + ".lock"
        lockf = open(lock_path, "w")
        try:
            if fcntl is not None and hasattr(fcntl, "flock"):
                fcntl.flock(lockf, fcntl.LOCK_EX)
            # Re-check under the lock: another builder may have just landed it.
            if self.is_hit(key, marker):
                return target

            tmp = tempfile.mkdtemp(prefix=".build-", dir=str(parent))
            try:
                build_fn(tmp)
                # Clear any incomplete leftover at the target, then land it.
                if os.path.isdir(target):
                    shutil.rmtree(target, ignore_errors=True)
                os.rename(tmp, target)
            except BaseException:
                shutil.rmtree(tmp, ignore_errors=True)
                raise
        finally:
            # The `<key>.lock` file is intentionally NOT unlinked: a waiter
            # blocked on flock() holds an fd to this inode, so removing it would
            # let a fresh opener create a new inode and acquire a second,
            # independent lock — two concurrent builders of the same key. A
            # tiny, bounded set of empty lock files beside the store dirs is the
            # safe trade.
            lockf.close()
        return target
