"""DB-bundle memoization: colony daughters must reuse ONE chassis load + one
set of decoded configs, mirroring the legacy ``_load_cache_bundle_cached`` /
``load_cache_bundle`` contract (heavy load memoized, only the mutated
``initial_state`` deep-copied per call).

Bundle-gated: skips with a clear reason when ``VIVA_ECOLI_SIMDATA_CACHE`` is
unset (the reference chassis is materialized into a native DB under a tmp path).
"""
import pytest

from viva_ecoli_core import core
from viva_ecoli_core.library.sim_data import LoadSimData
from viva_ecoli_core.paramdb.equivalence import live_loader
from viva_ecoli_core.paramdb.materialize import materialize_param_db

# Wild-type, seed 0 — the same build params the other paramdb tests use.
BP = {"mode": "fast", "rnaseq_source": "reference", "rnaseq_cross_fill": True,
      "operons_on": True, "condition": None, "fixed_media": None, "seed": 0}

pytestmark = pytest.mark.filterwarnings("ignore:baking from a DIRTY tree")


def _clear_db_memo():
    """Clear the DB-bundle memo if it exists (no-op before the fix lands)."""
    fn = getattr(core, "_load_param_db_core", None)
    if fn is not None and hasattr(fn, "cache_clear"):
        fn.cache_clear()


@pytest.fixture(scope="module")
def native_db_dir(legacy_cache_dir, tmp_path_factory):
    """Materialize a native parameter DB (+ chassis.pkl + initial_state.json)
    from the reference bundle object — the db_dir under test."""
    ref = live_loader(str(legacy_cache_dir)).sim_data
    out = tmp_path_factory.mktemp("memo_db")
    db = materialize_param_db(ref, out, build_params=BP)
    assert (db / "parameters.duckdb").exists()
    assert (db / "chassis.pkl").exists()
    assert (db / "initial_state.json").exists()
    return db


def test_chassis_loaded_once_across_two_bundle_loads(native_db_dir, monkeypatch):
    """Two ``load_cache_bundle`` calls on the same db_dir must load the ~300MB
    chassis EXACTLY once (the real colony-daughter regression)."""
    _clear_db_memo()
    calls = {"chassis": 0}
    orig_init = LoadSimData.__init__

    def counting_init(self, *args, **kwargs):
        # The raw chassis delegate is the ONLY LoadSimData built with a
        # sim_data_path (pickle.load of chassis.pkl). from_param_db uses
        # __new__ (no __init__); the mock path never constructs from a path.
        path = kwargs.get("sim_data_path")
        if path is None and args:
            path = args[0]
        if path is not None:
            calls["chassis"] += 1
        return orig_init(self, *args, **kwargs)

    monkeypatch.setattr(LoadSimData, "__init__", counting_init)

    b1 = core.load_cache_bundle(str(native_db_dir))
    b2 = core.load_cache_bundle(str(native_db_dir))

    # Both bundles must be fully populated (sanity: we actually exercised the
    # chassis-reading path, not an early return).
    assert "unique_names" in b1 and "unique_names" in b2
    assert "configs" in b1 and "configs" in b2

    # unique_names / dry_mass_inc_dict are now DB-sourced, so the ~300MB chassis
    # is not loaded AT ALL (<=1 keeps the memo contract for legacy DBs).
    assert calls["chassis"] == 0, (
        f"chassis loaded {calls['chassis']}x across two DB-bundle loads; "
        "unique_names/dry_mass_inc_dict should come from the DB")
    assert b1["configs"] is b2["configs"], "decoded configs not memoized"
    _clear_db_memo()


def test_cross_bundle_isolation_and_shared_readonly_core(native_db_dir):
    """initial_state is deep-copied per call (``build_document`` mutates it);
    the decoded configs are shared read-only across calls — exactly the legacy
    contract. This FAILS if initial_state is ever made shared-by-reference."""
    _clear_db_memo()
    b1 = core.load_cache_bundle(str(native_db_dir))
    b2 = core.load_cache_bundle(str(native_db_dir))

    # Per-daughter isolation: a fresh initial_state each call.
    assert b1["initial_state"] is not b2["initial_state"]
    b1["initial_state"]["__isolation_sentinel__"] = 123
    assert "__isolation_sentinel__" not in b2["initial_state"], (
        "mutating one bundle's initial_state leaked into another — daughters "
        "are NOT isolated")

    # Heavy read-only core is SHARED (same identity): the decoded configs are
    # reused, not re-decoded. The build path deep-copies configs before any
    # override (ecoli_baseline), so sharing them read-only is the intended,
    # legacy-matching contract.
    assert b1["configs"] is b2["configs"], (
        "decoded configs were rebuilt per call — the heavy decode is not "
        "memoized")
    name = next(iter(b1["configs"]))
    assert b1["configs"][name] is b2["configs"][name]
    _clear_db_memo()
