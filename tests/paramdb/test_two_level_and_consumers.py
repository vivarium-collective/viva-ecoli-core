"""Two-level reuse correctness + the composite-build DB-consumption path (Task 6).

Two properties are locked here:

* **Reuse correctness (R6):** :func:`resolve_or_build` is content-addressed over
  the *fit* inputs — identical ``build_params`` reuse the stored DB and never
  call ``build_fn`` again; a changed fit input rebuilds into a new directory.
  (Per R6 the projection-edit-no-refit optimization is deferred to Phase 3, so
  this asserts the CORRECTNESS property only — not that a projection edit avoids
  a refit.)

* **Composite-build consumption:** the real DB-consumption seam the composite
  generators drive is ``loader.get_config_by_name(name)`` in
  ``composites/_helpers.py``. Against a materialized DB with a DB-backed
  ``LoadSimData.from_param_db(db_dir, raw_sim_data_path=<chassis>)`` loader, the
  cached names ``_helpers`` pulls resolve from the DB and the non-cached ones
  delegate to the chassis — both matching the live path — and the ``_helpers``
  ``'division'`` branch builds against that loader.

Never runs a real fit: the materialized DB is built from the legacy reference
bundle object (Task 5's ``materialize_param_db``), and the reuse test uses a
counting fake ``build_fn`` that writes a trivial DB dir.
"""
import os
from pathlib import Path

import pytest

from viva_ecoli_core.library.sim_data import LoadSimData
from viva_ecoli_core.paramdb import schema
from viva_ecoli_core.paramdb.equivalence import assert_configs_equal, live_loader
from viva_ecoli_core.paramdb.materialize import materialize_param_db
from viva_ecoli_core.paramdb.resolve import resolve_or_build
from viva_ecoli_core.paramdb.writer import write_param_db

pytestmark = pytest.mark.filterwarnings("ignore:baking from a DIRTY tree")

BP = {"mode": "fast", "rnaseq_source": "reference", "rnaseq_cross_fill": True,
      "operons_on": True, "condition": None, "fixed_media": None, "seed": 0}

# Cached config names the composite generators pull through
# ``_helpers._get_special_step`` / ``ecoli_baseline`` — served from the DB.
HELPERS_CACHED_NAMES = (
    "ecoli-metabolism",
    "ecoli-transcript-initiation",
    "ecoli-transcript-elongation",
    "ecoli-chromosome-replication",
)


def test_identical_params_reuse_db(tmp_path):
    """R6 correctness: same fit ``build_params`` reuse the DB (no ``build_fn``);
    a changed fit input rebuilds into a new dir."""
    store = tmp_path / "store"
    calls: list[str] = []

    def build_fn(target_dir):
        calls.append(target_dir)
        # Only the sentinel file ``ParamStore.is_hit`` looks for is needed to
        # make the stored key a "hit"; no real DB build / fit is run.
        write_param_db({"cfg": {"x": 1}}, target_dir)
        (Path(target_dir) / "chassis.pkl").write_bytes(__import__("pickle").dumps(__import__("types").SimpleNamespace(condition="basal")))

    d1 = resolve_or_build(dict(BP), build_fn, store_root=store)
    assert (d1 / "base_ref.json").exists()
    assert len(calls) == 1

    # Identical build_params -> reuse the stored DB, build_fn NOT called again.
    d2 = resolve_or_build(dict(BP), build_fn, store_root=store)
    assert d2 == d1
    assert len(calls) == 1

    # A changed FIT input (seed) -> different content key -> rebuild.
    d3 = resolve_or_build({**BP, "seed": 1}, build_fn, store_root=store)
    assert d3 != d1
    assert len(calls) == 2
    assert (d3 / "base_ref.json").exists()


@pytest.fixture(scope="module")
def live(legacy_cache_dir):
    return live_loader(str(legacy_cache_dir))


@pytest.fixture(scope="module")
def materialized_db(live, tmp_path_factory):
    out = tmp_path_factory.mktemp("paramdb_consumers")
    return materialize_param_db(live.sim_data, out, build_params=BP)


def test_composite_build_path_reads_db(live, materialized_db):
    """The composite-build DB-consumption seam (``_helpers.get_config_by_name``)
    resolves cached names from the DB and non-cached names via the chassis,
    both matching the live path; the ``_helpers`` 'division' branch builds."""
    chassis = materialized_db / "chassis.pkl"
    assert chassis.exists()
    db = LoadSimData.from_param_db(materialized_db, raw_sim_data_path=str(chassis))

    # Cached names _helpers pulls: served from the DB, bit-for-bit == live.
    for name in HELPERS_CACHED_NAMES:
        assert_configs_equal(
            live.get_config_by_name(name), db.get_config_by_name(name), name=name)
    # The cached path never needed the raw chassis object.
    assert db._raw_loader_instance is None

    # A non-cached name delegates to the chassis and matches live. ``ecoli-mass``
    # stands in as a real non-cached config (``'division'`` — the brief's example
    # — is not a real config: it is handled below via the actual _helpers branch).
    from viva_ecoli_core.paramdb.equivalence import all_cached_config_names
    assert "ecoli-mass" not in all_cached_config_names()
    assert_configs_equal(
        live.get_config_by_name("ecoli-mass"),
        db.get_config_by_name("ecoli-mass"),
        name="ecoli-mass")
    assert db._raw_loader_instance is not None  # chassis delegate exercised

    # Exercise the real _helpers 'division' branch with the DB-backed loader.
    # 'division' is NOT a cached config and NOT in LoadSimData's getter map, so
    # it resolves through the chassis delegate and raises (caught by the branch),
    # exactly as on the live path — the branch then builds Division from defaults.
    with pytest.raises(KeyError):
        live.get_config_by_name("division")
    with pytest.raises(KeyError):
        db.get_config_by_name("division")

    from viva_ecoli_core.composites._helpers import _get_special_step
    from viva_ecoli_core.core import build_core

    core = build_core()
    instance, topo, edge_type = _get_special_step(db, "division", core)
    assert instance is not None
    assert edge_type == "step"
    assert "agents" in topo
