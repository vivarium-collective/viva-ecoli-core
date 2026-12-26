"""I3.2 Task 3a (wiring): when the default ``out/cache`` is stale/absent and the
content-addressed store holds no DB, ``load_cache_bundle`` falls to the param-DB
fixture this package SHIPS (``packaged_param_db``) and returns its bundle — a DB,
not a legacy dill cache built from a raw pickle.
"""
from __future__ import annotations

import copy

import pytest

from viva_ecoli_core.library.cache_version import StaleCacheError
from viva_ecoli_core.paramdb.equivalence import live_loader
from viva_ecoli_core.paramdb.materialize import materialize_param_db

BP = {"mode": "fast", "seed": 0, "condition": None, "fixed_media": None}


@pytest.fixture(scope="module")
def sim_data_obj(legacy_cache_dir):
    return live_loader(str(legacy_cache_dir)).sim_data


def test_falls_to_packaged_db_when_store_empty(sim_data_obj, tmp_path, monkeypatch):
    import viva_ecoli_core.core as core

    pkg_db = tmp_path / "pkgdb"
    materialize_param_db(copy.deepcopy(sim_data_obj), pkg_db, build_params=BP)

    # Force the stale-default path: no legacy cache, no store DB, but a shipped DB.
    monkeypatch.setattr(core, "_cache_verify_skipped", lambda: False)
    monkeypatch.setattr(core, "verify_cache_version",
                        lambda *a, **k: (_ for _ in ()).throw(StaleCacheError("stale")))
    monkeypatch.setattr(core, "_is_default_cache_dir", lambda *a, **k: True)
    monkeypatch.setattr(core, "resolve_store_param_db", lambda *a, **k: None)
    monkeypatch.setattr(core, "packaged_param_db", lambda *a, **k: str(pkg_db))

    # A sentinel so a fall-through to the legacy builder is an obvious failure.
    monkeypatch.setattr(core, "_ensure_default_cache",
                        lambda *a, **k: pytest.fail("fell through to legacy dill build"))

    bundle = core.load_cache_bundle("out/cache")
    assert "configs" in bundle and "initial_state" in bundle
    assert bundle["configs"].get("ecoli-metabolism") is not None
