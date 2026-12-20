"""Zero-callable gate for the ``ecoli-polypeptide-elongation`` config.

After the calculator extraction (Tasks 2-4) the elongation config must be pure data:
no callables, no ``"_function"`` refs, no callable-kind nodes in the materialized param DB,
and it must survive a DB round-trip with identical dtypes. Other configs (metabolism, ...)
legitimately keep bound-method injections and are NOT checked here.
"""
from __future__ import annotations

import numpy as np
import pytest

from viva_ecoli_core.library.sim_data import LoadSimData
from viva_ecoli_core.paramdb.equivalence import live_loader
from viva_ecoli_core.paramdb.materialize import materialize_param_db
from viva_ecoli_core.paramdb.reader import ParamDBReader

CFG = "ecoli-polypeptide-elongation"
BP = {"mode": "fast", "rnaseq_source": "reference", "rnaseq_cross_fill": True,
      "operons_on": True, "condition": None, "fixed_media": None, "seed": 0}

pytestmark = pytest.mark.filterwarnings("ignore:baking from a DIRTY tree")


def _walk(obj, path="cfg"):
    """Yield (path, value) for every nested value."""
    yield path, obj
    if isinstance(obj, dict):
        for k, v in obj.items():
            yield from _walk(k, f"{path}.<key {k!r}>")
            yield from _walk(v, f"{path}[{k!r}]")
    elif isinstance(obj, (list, tuple, set, frozenset)):
        for i, v in enumerate(obj):
            yield from _walk(v, f"{path}[{i}]")


def _assert_no_callables(cfg):
    bad = []
    for path, v in _walk(cfg):
        if callable(v):
            bad.append(f"callable at {path}: {v!r}")
        if isinstance(v, dict) and "_function" in v:
            bad.append(f"_function key at {path}")
    assert not bad, "elongation config is not data-only:\n" + "\n".join(bad)


def _dtypes(cfg):
    return {p: v.dtype for p, v in _walk(cfg) if isinstance(v, np.ndarray)}


@pytest.fixture(scope="module")
def reference_sim_data(legacy_cache_dir):
    return live_loader(str(legacy_cache_dir)).sim_data


@pytest.fixture(scope="module")
def getter_config(reference_sim_data):
    return LoadSimData(sim_data=reference_sim_data, seed=0).get_config_by_name(CFG)


@pytest.fixture(scope="module")
def db_dir(reference_sim_data, tmp_path_factory):
    return materialize_param_db(
        reference_sim_data, tmp_path_factory.mktemp("elong_db"), build_params=BP)


def test_config_has_no_callable_nodes(getter_config):
    _assert_no_callables(getter_config)


def test_materialized_config_zero_callable(db_dir):
    import duckdb

    con = duckdb.connect(str(db_dir / "parameters.duckdb"), read_only=True)
    try:
        total = con.execute(
            "SELECT count(*) FROM params WHERE config_name = ?", [CFG]).fetchone()[0]
        bad = con.execute(
            "SELECT key_path, kind FROM params WHERE config_name = ? "
            "AND kind IN ('bound_method', 'alias', 'object')", [CFG]).fetchall()
    finally:
        con.close()
    assert total > 0, f"no rows materialized for {CFG}"
    assert not bad, f"callable-kind nodes in {CFG}: {bad}"


def test_reconstructed_config_round_trip(db_dir, getter_config):
    loaded = ParamDBReader(db_dir).get_config(CFG)
    _assert_no_callables(loaded)
    assert set(loaded) == set(getter_config)
    got, want = _dtypes(loaded), _dtypes(getter_config)
    assert got.keys() == want.keys()
    mism = {p: (got[p], want[p]) for p in want if got[p] != want[p]}
    assert not mism, f"dtype mismatch after round-trip: {mism}"


def test_legacy_unwrap_strips_aa_supply_scaling():
    """A pre-existing dill cache carries ``aa_supply_scaling`` as a live bound method; the
    legacy unwrap must drop it so the elongation config stays data-only."""
    from viva_ecoli_core.core import _unwrap_legacy_function_refs

    class _Metab:
        def aa_supply_scaling(self, *a):  # pragma: no cover - never called
            return 1.0

    pe_cfg = {"aa_supply_scaling": _Metab().aa_supply_scaling, "keep": 1}
    _unwrap_legacy_function_refs(pe_cfg)
    assert "aa_supply_scaling" not in pe_cfg
    assert pe_cfg["keep"] == 1
    _assert_no_callables(pe_cfg)
