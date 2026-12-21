"""Task 3: migrate_store (walk, dry-run, report) and the CLI."""
from __future__ import annotations

import json
import pickle
import types

from .test_overlay_writer import CHASSIS, _basal, _stage
from viva_ecoli_core.paramdb import migrate
from viva_ecoli_core.paramdb.overlay import BASE_REF_FILENAME


def _full(store, name, condition="basal", chassis=CHASSIS, configs=None):
    d = _stage(store, name, configs if configs is not None else _basal(), chassis=chassis)
    (d / "meta.json").write_text(json.dumps(
        {"build": {"condition": condition, "seed": 0, "mode": "fast"}}))
    return d


def _store(tmp_path):
    store = tmp_path / "store"
    store.mkdir()
    return store


def test_two_conditions_share_one_base(tmp_path):
    store = _store(tmp_path)
    a = _full(store, "fitA", "basal")
    b = _full(store, "fitB", "glucose")
    rep = migrate.migrate_store(store)
    assert rep.migrated == 2 and rep.failed == 0
    assert migrate.classify_dir(a) == migrate.THIN
    assert migrate.classify_dir(b) == migrate.THIN
    bases = [p for p in store.iterdir() if p.is_dir() and migrate.classify_dir(p) == migrate.BASE]
    assert len(bases) == 1
    for d in (a, b):
        ref = json.loads((d / BASE_REF_FILENAME).read_text())
        assert bases[0].name in json.dumps(ref)
    assert rep.base_bytes > 0
    assert rep.net_freed == rep.total_freed - rep.base_bytes


def test_idempotent_rerun_is_noop(tmp_path):
    store = _store(tmp_path)
    a = _full(store, "fitA", "basal")
    b = _full(store, "fitB", "glucose")
    migrate.migrate_store(store)
    m = {d: d.stat().st_mtime_ns for d in (a, b)}
    rep = migrate.migrate_store(store)
    assert rep.migrated == 0 and rep.failed == 0
    assert rep.skipped_thin == 2
    assert {d: d.stat().st_mtime_ns for d in (a, b)} == m


def test_dry_run_changes_nothing(tmp_path):
    store = _store(tmp_path)
    a = _full(store, "fitA", "basal")
    b = _full(store, "fitB", "glucose")
    rep = migrate.migrate_store(store, dry_run=True)
    assert migrate.classify_dir(a) == migrate.FULL
    assert migrate.classify_dir(b) == migrate.FULL
    assert sorted(p.name for p in store.iterdir()) == ["fitA", "fitB"]
    assert rep.total_freed > 0 and rep.net_freed < rep.total_freed
    assert rep.migrated == 0


def test_collision_fails_loud(tmp_path):
    store = _store(tmp_path)
    a = _full(store, "fitA", "basal")
    bad = pickle.dumps(types.SimpleNamespace(condition="x", d=1))
    b = _full(store, "fitB", "glucose", chassis=bad)
    rep = migrate.migrate_store(store)
    assert rep.failed == 1 and rep.migrated == 1
    assert rep.failures[0][0] == "fitB"
    assert migrate.classify_dir(a) == migrate.THIN
    assert migrate.classify_dir(b) == migrate.FULL


def test_cli_dry_run_exit_zero(tmp_path, capsys):
    store = _store(tmp_path)
    _full(store, "fitA")
    assert migrate.main([str(store), "--dry-run"]) == 0
    assert "net_freed" in capsys.readouterr().out
