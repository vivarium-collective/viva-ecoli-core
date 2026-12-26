"""I3.2 Task 3b: the bridge PACKAGED_CACHE wild-type path resolves the shipped
param-DB fixture directly (no build, no raw pickle). A perturbed strain still
takes the build path (not the shipped wild-type DB).
"""
from __future__ import annotations

import copy

import pytest

from viva_ecoli_core.paramdb.equivalence import live_loader
from viva_ecoli_core.paramdb.materialize import materialize_param_db

BP = {"mode": "fast", "seed": 0, "condition": None, "fixed_media": None}


@pytest.fixture(scope="module")
def sim_data_obj(legacy_cache_dir):
    return live_loader(str(legacy_cache_dir)).sim_data


def test_packaged_wildtype_returns_shipped_db(sim_data_obj, tmp_path, monkeypatch):
    import viva_ecoli_core.bridge as bridge
    import viva_ecoli_core.paramdb.resolve as resolve

    db = tmp_path / "pkgdb"
    materialize_param_db(copy.deepcopy(sim_data_obj), db, build_params=BP)
    monkeypatch.setattr(resolve, "packaged_param_db", lambda *a, **k: str(db))
    bridge._packaged_cache_dir.cache_clear()
    try:
        got = bridge._resolve_cache_dir(bridge.PACKAGED_CACHE)
        assert got == str(db), "wild-type packaged path must return the shipped DB dir"
    finally:
        bridge._packaged_cache_dir.cache_clear()


def test_perturbation_does_not_return_wildtype_db(sim_data_obj, tmp_path, monkeypatch):
    import viva_ecoli_core.bridge as bridge
    import viva_ecoli_core.paramdb.resolve as resolve

    db = tmp_path / "pkgdb"
    materialize_param_db(copy.deepcopy(sim_data_obj), db, build_params=BP)
    monkeypatch.setattr(resolve, "packaged_param_db", lambda *a, **k: str(db))
    tu = str(sim_data_obj.process.transcription.rna_data["id"][0])

    bridge._packaged_cache_dir.cache_clear()
    try:
        # A perturbed strain must NOT be served the wild-type shipped DB. In a
        # DB-only repo (no shipped raw fixture) the perturbed path cannot build,
        # and must fail with a CLEAR message that names the fit route — not an
        # opaque FileNotFoundError on a package-internal pickle path.
        with pytest.raises(NotImplementedError) as ei:
            bridge._resolve_cache_dir(bridge.PACKAGED_CACHE, perturbations={tu: 1.1e-3})
        msg = str(ei.value)
        assert str(db) not in msg
        assert "perturb" in msg.lower() and "fit" in msg.lower(), \
            "perturbed-packaged error must direct the user to a ParCa fit"
    finally:
        bridge._packaged_cache_dir.cache_clear()
