"""Pull-only content-addressed discovery of a store param DB for the default slot.

The composite loads ``load_cache_bundle("out/cache")``. When out/cache is not a
usable cache but a validated param DB sits in the content-addressed store, the
default slot should discover and use it — no symlink into out/cache required.
"""
import glob
import os

import pytest

from viva_ecoli_core.paramdb.resolve import resolve_store_param_db


def _a_built_store_db():
    hits = sorted(glob.glob("out/paramdb_store/*/parameters.duckdb"))
    return os.path.dirname(hits[0]) if hits else None


def test_resolve_store_param_db_finds_validated_db():
    db = _a_built_store_db()
    if db is None:
        pytest.skip("no built param DB in out/paramdb_store")
    store_root = os.path.dirname(db)
    found = resolve_store_param_db(store_root=store_root)
    assert found is not None
    assert os.path.exists(os.path.join(found, "parameters.duckdb"))


def test_resolve_store_param_db_empty_store_is_none(tmp_path):
    assert resolve_store_param_db(store_root=str(tmp_path)) is None
    assert resolve_store_param_db(store_root=str(tmp_path / "does-not-exist")) is None


def test_default_slot_prefers_store_db_over_legacy_autobuild(monkeypatch):
    """When out/cache is stale and a store DB is discoverable, the default slot
    loads the store DB and never falls to the legacy auto-build."""
    import viva_ecoli_core.core as core
    from viva_ecoli_core.library.cache_version import StaleCacheError

    def _raise(_):
        raise StaleCacheError("stale")

    built = []
    monkeypatch.setattr(core, "verify_cache_version", _raise)
    monkeypatch.setattr(core, "_cache_verify_skipped", lambda: False)
    monkeypatch.setattr(core, "resolve_store_param_db", lambda *a, **k: "/fake/store/db")
    monkeypatch.setattr(core, "_load_param_db_bundle",
                        lambda d: {"param_db_loader": "SENTINEL", "_from": d})
    monkeypatch.setattr(core, "_ensure_default_cache",
                        lambda d: built.append(d) or True)

    out = core.load_cache_bundle("out/cache")
    assert out["param_db_loader"] == "SENTINEL"
    assert out["_from"] == "/fake/store/db"
    assert built == [], "legacy auto-build must not run when a store DB is found"


def test_default_slot_falls_back_to_legacy_when_no_store_db(monkeypatch):
    """No store DB AND no shipped packaged DB → the legacy auto-build path runs.

    The default-slot resolution is now three-tier (store DB → shipped
    ``packaged_param_db`` → legacy build, I3); this pins the last tier, so both
    DB sources are nulled to reach it. The packaged-DB tier is covered by
    ``test_packaged_db_fallback``.
    """
    import viva_ecoli_core.core as core
    from viva_ecoli_core.library.cache_version import StaleCacheError

    calls = {"verify": 0}

    def _verify(_):
        calls["verify"] += 1
        if calls["verify"] == 1:
            raise StaleCacheError("stale")  # first call: stale → triggers fallback

    built = []
    monkeypatch.setattr(core, "verify_cache_version", _verify)
    monkeypatch.setattr(core, "_cache_verify_skipped", lambda: False)
    monkeypatch.setattr(core, "resolve_store_param_db", lambda *a, **k: None)
    monkeypatch.setattr(core, "packaged_param_db", lambda *a, **k: None)
    monkeypatch.setattr(core, "_ensure_default_cache",
                        lambda d: built.append(d) or True)
    monkeypatch.setattr(core, "_load_cache_bundle_cached",
                        lambda d: ({}, {"configs": {}}))

    core.load_cache_bundle("out/cache")
    assert built == ["out/cache"], "legacy auto-build should run when no store DB"
