"""Materialize the parameter DB at fit time + CLI produces/discovers it.

Never runs a real fit: the reference object comes from the legacy bundle and the
CLI's fit is monkeypatched.
"""
import os
import pickle
import sys

import pytest

from viva_ecoli_core.library.sim_data import LoadSimData
from viva_ecoli_core.paramdb.equivalence import (
    all_cached_config_names,
    assert_configs_equal,
    live_loader,
)
from viva_ecoli_core.paramdb.fingerprint import fit_content_key
from viva_ecoli_core.paramdb.materialize import materialize_param_db

pytestmark = pytest.mark.filterwarnings("ignore:baking from a DIRTY tree")

BP = {"mode": "fast", "rnaseq_source": "reference", "rnaseq_cross_fill": True,
      "operons_on": True, "condition": None, "fixed_media": None, "seed": 0}


@pytest.fixture(scope="module")
def live(legacy_cache_dir):
    return live_loader(str(legacy_cache_dir))


@pytest.fixture(scope="module")
def sim_data_obj(live):
    return live.sim_data


def test_materialize_from_bundle_matches_live(live, sim_data_obj, tmp_path):
    out = materialize_param_db(sim_data_obj, tmp_path, build_params=BP)
    for f in ("parameters.duckdb", "chassis.pkl", "meta.json"):
        assert (out / f).exists(), f
    assert (out / "arrays").is_dir()
    db = LoadSimData.from_param_db(out, raw_sim_data_path=str(out / "chassis.pkl"))
    for n in all_cached_config_names():
        assert_configs_equal(live.get_config_by_name(n), db.get_config_by_name(n), name=n)
    # chassis: native module paths, loads back to an equivalent object
    with open(out / "chassis.pkl", "rb") as fh:
        back = pickle.load(fh)
    assert type(back).__module__.startswith("viva_ecoli_core")
    again = LoadSimData(sim_data=back, seed=0)
    for n in all_cached_config_names()[:3]:
        assert_configs_equal(live.get_config_by_name(n), again.get_config_by_name(n), name=n)


def test_cli_builds_db_at_content_key(sim_data_obj, tmp_path, monkeypatch):
    from viva_ecoli_core.cli import parca

    calls = []

    def fake_fit(args, outdir, cache_dir):
        calls.append(1)
        return {"sim_data_root": sim_data_obj}

    monkeypatch.setattr(parca, "_run_fit", fake_fit)
    store = tmp_path / "store"
    argv = ["parca", "--mode", "fast", "-o", str(tmp_path / "out"),
            "--paramdb-store", str(store)]
    monkeypatch.setattr(sys, "argv", argv)

    parca.main()
    args = parca._build_arg_parser().parse_args(argv[1:])
    key = fit_content_key(parca._build_params(args))
    # per-key dir is a THIN overlay; DB + chassis live in the shared base dir
    assert (store / key / "base_ref.json").exists()
    import json as _json
    base = store / _json.loads((store / key / "base_ref.json").read_text())["base_key"]
    assert (base / "parameters.duckdb").exists()
    assert (base / "chassis.pkl").exists()
    assert len(calls) == 1

    parca.main()  # same params -> cache hit
    assert len(calls) == 1

    # a differing mode must NOT collide
    monkeypatch.setattr(sys, "argv", ["parca", "--mode", "full", "-o", str(tmp_path / "out"),
                                      "--paramdb-store", str(store)])
    parca.main()
    assert len(calls) == 2
    # two fits (differing mode) -> 2 thin dirs + 2 distinct bases
    assert len([p for p in store.iterdir() if p.is_dir()]) == 4


def test_cli_hydrates_sibling_stores_before_materialize(tmp_path, monkeypatch):
    """A fresh fit emits sibling-store leaves (e.g. ``expected_dry_mass_increase_dict``)
    in the state tree, NOT as attributes of ``sim_data_root`` — see
    ``data_loader._SIM_DATA_SIBLING_STORES``. The CLI must hydrate them onto the
    object before ``materialize_param_db`` (mirroring ``cli/build_cache.py``), or
    the mass-listener config getter hits ``AttributeError`` /bakes an empty dict.
    Regression test for that fresh-fit materialize crash.
    """
    from types import SimpleNamespace

    import viva_ecoli_core.paramdb.materialize as mz
    import viva_ecoli_core.paramdb.resolve as rz
    from viva_ecoli_core.cli import parca

    emdid = {"minimal_000000": 150.0}
    # Mimic a fresh fit: the sibling value lives in state, not on sim_data_root.
    fake_state = {"sim_data_root": SimpleNamespace(),
                  "expected_dry_mass_increase_dict": emdid}
    monkeypatch.setattr(parca, "_run_fit", lambda *a, **k: fake_state)

    captured = {}

    def fake_materialize(sim_data_obj, target, *, build_params):
        captured["sim_data"] = sim_data_obj
        return target

    monkeypatch.setattr(mz, "materialize_param_db", fake_materialize)

    def fake_resolve(build_params, build_fn, *, store_root=None):
        target = tmp_path / "db"
        build_fn(str(target))
        return target

    monkeypatch.setattr(rz, "resolve_or_build", fake_resolve)

    monkeypatch.setattr(sys, "argv", ["parca", "--mode", "fast",
                                      "-o", str(tmp_path / "out"),
                                      "--paramdb-store", str(tmp_path / "store")])
    parca.main()

    sd = captured["sim_data"]
    assert getattr(sd, "expectedDryMassIncreaseDict", None) == emdid, (
        "CLI handed un-hydrated sim_data_root to materialize")


def test_load_cache_bundle_db_dir_and_legacy_unchanged(sim_data_obj, tmp_path):
    from viva_ecoli_core.core import load_cache_bundle, load_param_db_loader

    out = materialize_param_db(sim_data_obj, tmp_path, build_params=BP)
    bundle = load_cache_bundle(str(out))  # DB dir: no dill, no verify_cache_version
    names = all_cached_config_names()
    assert set(names) <= set(bundle["configs"])
    assert bundle["param_db_loader"] is not None
    loader = load_param_db_loader(str(out))
    assert loader.get_config_by_name(names[0]) is not None
