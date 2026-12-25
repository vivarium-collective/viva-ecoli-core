"""Task 2: migrate_one (full -> base + thin, crash-safe swap) and recovery."""
from __future__ import annotations

import json
import os
from pathlib import Path

from .test_overlay_writer import _basal, _stage
from viva_ecoli_core.paramdb import migrate
from viva_ecoli_core.paramdb import schema
from viva_ecoli_core.paramdb.equivalence import assert_configs_equal
from viva_ecoli_core.paramdb.overlay import BASE_REF_FILENAME, CHASSIS_FILENAME
from viva_ecoli_core.paramdb.reader import ParamDBReader


def _full(store, name, condition="basal", configs=None):
    d = _stage(store, name, configs if configs is not None else _basal())
    meta = json.loads((d / "meta.json").read_text())  # keep source_content_sha256
    meta["build"] = {"condition": condition, "seed": 0, "mode": "fast"}
    (d / "meta.json").write_text(json.dumps(meta))
    return d


def _snapshot(d):
    r = ParamDBReader(d)
    return {n: r.get_config(n) for n in r.config_names()}


def test_migrate_one_recomposes_identically(tmp_path):
    store = tmp_path / "store"
    store.mkdir()
    var = _basal()
    var["cfg-a"]["p7"] = 123.5
    d = _full(store, "fit1", "glucose", var)
    before = _snapshot(d)
    init_bytes = (d / "initial_state.json").read_bytes()

    res = migrate.migrate_one(d, store)

    assert migrate.classify_dir(d) == migrate.THIN
    assert (d / BASE_REF_FILENAME).exists()
    assert not (d / schema.DB_FILENAME).exists()
    assert not (d / CHASSIS_FILENAME).exists()
    assert not (d / schema.ARRAYS_SUBDIR).exists()
    assert (store / res["base_key"]).is_dir()
    assert not Path(str(d) + ".migrating").exists()
    after = _snapshot(d)
    assert sorted(before) == sorted(after)
    for n in before:
        assert_configs_equal(before[n], after[n], name=n)
    assert (d / "initial_state.json").read_bytes() == init_bytes
    assert res["fit_key"] == "fit1"
    assert res["freed"] > 0
    assert res["freed"] == res["bytes_before"] - res["bytes_after"]


def _thin_pair(store):
    """Migrate a dir, keeping the backup, to obtain a valid THIN + FULL copy."""
    d = _full(store, "fitC")
    migrate.migrate_one(d, store, keep_backup=True)
    return d, Path(str(d) + ".migrating")


def test_recover_after_backup_rename(tmp_path):
    store = tmp_path / "store"
    store.mkdir()
    d, bak = _thin_pair(store)          # valid thin C + leftover C.migrating
    assert bak.is_dir() and migrate.classify_dir(d) == migrate.THIN
    rec = migrate.recover_interrupted(store)
    assert not bak.exists()
    assert migrate.classify_dir(d) == migrate.THIN
    assert rec == ["fitC"]


def test_recover_before_second_rename(tmp_path):
    store = tmp_path / "store"
    store.mkdir()
    d, bak = _thin_pair(store)
    import shutil
    shutil.rmtree(d)                    # state: C missing, C.migrating present
    (store / ".migrate-tmp" / "fitC").mkdir(parents=True)
    rec = migrate.recover_interrupted(store)
    assert not bak.exists()
    assert migrate.classify_dir(d) == migrate.FULL
    assert rec == ["fitC"]
    assert not (store / ".migrate-tmp").exists()


def test_c_rename_failure_rolls_back(tmp_path, monkeypatch):
    import pytest
    store = tmp_path / "store"
    store.mkdir()
    d = _full(store, "fitR")
    real = os.rename

    def flaky(src, dst, *a, **k):
        if Path(dst) == d and ".migrate-tmp" in str(src):   # step (c)
            raise OSError("boom")
        return real(src, dst, *a, **k)

    monkeypatch.setattr(os, "rename", flaky)
    with pytest.raises(OSError):
        migrate.migrate_one(d, store)
    monkeypatch.setattr(os, "rename", real)
    assert d.is_dir() and migrate.classify_dir(d) == migrate.FULL
    assert not Path(str(d) + ".migrating").exists()
    migrate.migrate_one(d, store)                            # plain retry works
    assert migrate.classify_dir(d) == migrate.THIN


def test_migrate_one_rejects_non_full(tmp_path):
    import pytest
    store = tmp_path / "store"
    store.mkdir()
    d = _full(store, "fitT")
    migrate.migrate_one(d, store)
    with pytest.raises(ValueError):
        migrate.migrate_one(d, store)


def test_recovery_keeps_valid_full_primary(tmp_path):
    import shutil
    store = tmp_path / "store"
    store.mkdir()
    d = _full(store, "fitK")
    shutil.copytree(d, str(d) + ".migrating")
    (d / "initial_state.json").write_text('{"rebuilt": true}')   # primary differs
    snap = (d / "initial_state.json").read_bytes()
    migrate.recover_interrupted(store)
    assert migrate.classify_dir(d) == migrate.FULL
    assert (d / "initial_state.json").read_bytes() == snap
    assert not Path(str(d) + ".migrating").exists()
