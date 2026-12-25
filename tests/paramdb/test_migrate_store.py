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
    meta = json.loads((d / "meta.json").read_text())  # keep source_content_sha256
    meta["build"] = {"condition": condition, "seed": 0, "mode": "fast"}
    (d / "meta.json").write_text(json.dumps(meta))
    return d


def _store(tmp_path):
    store = tmp_path / "store"
    store.mkdir()
    return store


def _snap(store):
    out = {}
    for p in store.rglob("*"):
        if p.is_file():
            st = p.stat()
            out[str(p.relative_to(store))] = (st.st_size, st.st_mtime_ns)
    return out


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
    assert rep.base_bytes == migrate._dir_bytes(bases[0]) > 0
    assert rep.net_freed == rep.total_freed - rep.base_bytes


def test_idempotent_rerun_is_noop(tmp_path):
    store = _store(tmp_path)
    a = _full(store, "fitA", "basal")
    b = _full(store, "fitB", "glucose")
    migrate.migrate_store(store)
    m = {d: d.stat().st_mtime_ns for d in (a, b)}
    snap = _snap(store)
    rep = migrate.migrate_store(store)
    assert _snap(store) == snap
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
    # two conditions share ONE projected base: counted once, not twice
    assert rep.net_freed == rep.total_freed - migrate._heavy_bytes(a)
    assert rep.base_bytes == migrate._heavy_bytes(a)


def test_dry_run_leaves_scratch_untouched(tmp_path):
    store = _store(tmp_path)
    a = _full(store, "fitA", "basal")
    b = _full(store, "fitB", "glucose")
    stale = _full(store, "zzz.migrating", "basal")
    tmpk = store / ".migrate-tmp" / "k"
    tmpk.mkdir(parents=True)
    (tmpk / "x").write_text("x")
    before = _snap(store)
    expected = migrate._heavy_bytes(a) + migrate._heavy_bytes(b)
    rep = migrate.migrate_store(store, dry_run=True)
    assert _snap(store) == before
    assert stale.is_dir() and tmpk.is_dir()
    assert sorted(p.name for p in store.iterdir()) == [".migrate-tmp", "fitA", "fitB", "zzz.migrating"]
    assert migrate.classify_dir(a) == migrate.FULL == migrate.classify_dir(b)
    assert rep.skipped_other == 0 and rep.failed == 0
    assert rep.total_freed == expected


def _collision_store(tmp_path):
    store = _store(tmp_path)
    a = _full(store, "fitA", "basal")
    bad = pickle.dumps(types.SimpleNamespace(condition="x", d=1))
    b = _full(store, "fitB", "glucose", chassis=bad)
    c = _full(store, "fitC", "acetate")
    return store, a, b, c


def test_collision_fails_loud(tmp_path):
    store, a, b, c = _collision_store(tmp_path)
    rep = migrate.migrate_store(store)
    assert rep.failed == 1 and rep.migrated == 2
    assert rep.failures[0][0] == "fitB"
    assert "BaseArtifactMismatch" in rep.failures[0][1]
    assert migrate.classify_dir(c) == migrate.THIN
    assert not (store / ".migrate-tmp").exists()
    assert migrate.classify_dir(a) == migrate.THIN
    assert migrate.classify_dir(b) == migrate.FULL


def test_cli_dry_run_exit_zero(tmp_path, capsys):
    store = _store(tmp_path)
    _full(store, "fitA")
    assert migrate.main([str(store), "--dry-run"]) == 0
    assert "net_freed" in capsys.readouterr().out


def test_cli_returns_1_on_failure(tmp_path, capsys):
    store, *_ = _collision_store(tmp_path)
    assert migrate.main([str(store)]) == 1
    assert "fitB" in capsys.readouterr().out


def test_cli_missing_store_returns_2(tmp_path, capsys):
    assert migrate.main([str(tmp_path / "nope")]) == 2
    assert "not a directory" in capsys.readouterr().err


def test_migrate_store_refuses_when_locked(tmp_path):
    import fcntl
    store = _store(tmp_path)
    a = _full(store, "fitA", "basal")
    lockf = open(store / ".migrate.lock", "w")
    try:
        fcntl.flock(lockf, fcntl.LOCK_EX | fcntl.LOCK_NB)
        try:
            migrate.migrate_store(store)
        except migrate.MigrationLockedError:
            pass
        else:
            raise AssertionError("expected MigrationLockedError")
        assert migrate.main([str(store)]) == 3
        assert migrate.classify_dir(a) == migrate.FULL
    finally:
        lockf.close()


def test_cli_single_condition_reports_no_saving(tmp_path, capsys):
    store = _store(tmp_path)
    _full(store, "fitA", "basal")
    assert migrate.main([str(store)]) == 0
    out = capsys.readouterr().out
    assert "No space saved now" in out and "FUTURE" in out


def test_migrate_one_warns_on_env_mismatch(tmp_path):
    store = _store(tmp_path)
    d = _full(store, "not-a-content-key", "basal")
    r = migrate.migrate_one(d, store)
    assert r["env_mismatch"] is True
    assert migrate.classify_dir(d) == migrate.THIN
    store3 = tmp_path / "s3"
    store3.mkdir()
    _full(store3, "alsonot", "basal")
    rep = migrate.migrate_store(store3)
    assert rep.migrated == 1 and len(rep.warnings) == 1
