"""I3.2 Task 3a: ``packaged_param_db`` resolves the param-DB fixture this package
ships (``<root>/models/parca/param_db``) — the DB counterpart of the old
``parca_state.pkl.gz``, so a fresh checkout consumes a DB, no raw pickle. It
validates the DB (schema + required configs) and returns None when absent/invalid,
searching the given roots in order (package root first in production).
"""
from __future__ import annotations

import copy

import pytest

from viva_ecoli_core.paramdb.equivalence import live_loader
from viva_ecoli_core.paramdb.materialize import materialize_param_db
from viva_ecoli_core.paramdb.resolve import packaged_param_db

BP = {"mode": "fast", "seed": 0, "condition": None, "fixed_media": None}


@pytest.fixture(scope="module")
def sim_data_obj(legacy_cache_dir):
    return live_loader(str(legacy_cache_dir)).sim_data


def _ship(root, sim_data_obj):
    """Materialize a valid DB fixture at ``root/models/parca/param_db``."""
    dest = root / "models" / "parca" / "param_db"
    dest.parent.mkdir(parents=True, exist_ok=True)
    materialize_param_db(copy.deepcopy(sim_data_obj), dest, build_params=BP)
    return dest


def test_resolves_shipped_fixture(sim_data_obj, tmp_path):
    dest = _ship(tmp_path, sim_data_obj)
    assert packaged_param_db(search_roots=[tmp_path]) == str(dest)


def test_none_when_absent(tmp_path):
    assert packaged_param_db(search_roots=[tmp_path]) is None


def test_none_when_invalid(tmp_path):
    bad = tmp_path / "models" / "parca" / "param_db"
    bad.mkdir(parents=True)
    (bad / "parameters.duckdb").write_bytes(b"not a duckdb")
    assert packaged_param_db(search_roots=[tmp_path]) is None


def test_searches_roots_in_order(sim_data_obj, tmp_path):
    empty = tmp_path / "empty"
    empty.mkdir()
    real = tmp_path / "real"
    dest = _ship(real, sim_data_obj)
    # first root empty, second has the fixture -> returns the second
    assert packaged_param_db(search_roots=[empty, real]) == str(dest)
