"""Task 4: real-store integration + storage proof (env-guarded)."""
from __future__ import annotations

import json
import os
import shutil
from pathlib import Path

import pytest

from viva_ecoli_core.paramdb import migrate
from viva_ecoli_core.paramdb.equivalence import assert_configs_equal
from viva_ecoli_core.paramdb.overlay import BASE_REF_FILENAME
from viva_ecoli_core.paramdb.reader import ParamDBReader

ENV = "VIVA_PARAMDB_MIGRATE_REAL"


def _real_root():
    raw = os.environ.get(ENV)
    if not raw:
        pytest.skip(f"{ENV} not set")
    p = Path(raw)
    if not p.is_dir():
        pytest.skip(f"{ENV} path missing: {p}")
    return p


def _read_all(d):
    r = ParamDBReader(d)
    return {n: r.get_config(n) for n in r.config_names()}


def test_integration_skips_without_env(monkeypatch):
    monkeypatch.delenv(ENV, raising=False)
    with pytest.raises(pytest.skip.Exception):
        _real_root()


def test_migrate_real_laptop_store(tmp_path):
    real = _real_root()
    store = tmp_path / "store"
    shutil.copytree(real, store, ignore=shutil.ignore_patterns("*.lock"))

    fulls = [c for c in sorted(store.iterdir())
             if c.is_dir() and migrate.classify_dir(c) == migrate.FULL]
    assert fulls, "real store has no FULL dirs"
    if len(fulls) == 1:
        # One dir cannot show sharing savings (base == a copy of it); clone it as a
        # second condition so the shared-base storage proof is meaningful.
        src = fulls[0]
        dup = store / "clone_condition"
        shutil.copytree(src, dup)
        meta = json.loads((dup / "meta.json").read_text())
        meta.setdefault("build", {})["condition"] = "cloned_condition"
        (dup / "meta.json").write_text(json.dumps(meta))
        fulls.append(dup)
    before = {}
    for d in fulls:
        before[d.name] = (_read_all(d), (d / "initial_state.json").read_bytes())

    rep = migrate.migrate_store(store)
    print(f"\nREAL: migrated={rep.migrated} failed={rep.failed} "
          f"total_freed={rep.total_freed} base_bytes={rep.base_bytes} "
          f"net_freed={rep.net_freed}")
    assert rep.failed == 0, rep.failures
    assert rep.net_freed > 0

    base_keys = set()
    for d in fulls:
        assert migrate.classify_dir(d) == migrate.THIN
        assert (d / BASE_REF_FILENAME).exists()
        assert not (d / "parameters.duckdb").exists()
        assert not (d / "chassis.pkl").exists()
        assert not (d / "arrays").exists()
        base_keys.add(json.dumps(json.loads((d / BASE_REF_FILENAME).read_text()),
                                 sort_keys=True))
        assert (d / "initial_state.json").read_bytes() == before[d.name][1]
        after = _read_all(d)
        exp = before[d.name][0]
        assert set(after) == set(exp)
        for n in exp:
            assert_configs_equal(exp[n], after[n], name=n)

    bases = [c for c in store.iterdir()
             if c.is_dir() and migrate.classify_dir(c) == migrate.BASE]
    print(f"REAL: fulls={len(fulls)} bases={len(bases)} distinct_refs={len(base_keys)}")
    assert len(bases) == len(base_keys)

    assert migrate.migrate_store(store).migrated == 0
