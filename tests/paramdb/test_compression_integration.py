"""Task 4: end-to-end proof of the base + thin-overlay parameter-DB compression.

Part A is synthetic (real writer, small hand-made configs) and runs everywhere.
Part B uses the real ``SimulationDataEcoli`` from the legacy parity bundle and
skips cleanly when ``VIVA_ECOLI_SIMDATA_CACHE`` is not set.
"""
from __future__ import annotations

import copy
import json
import os
from pathlib import Path

import numpy as np
import pytest

from .test_overlay_writer import CHASSIS, FakeSimData, _basal, _stage
from viva_ecoli_core.paramdb import overlay as ov
from viva_ecoli_core.paramdb import schema
from viva_ecoli_core.paramdb.equivalence import assert_configs_equal
from viva_ecoli_core.paramdb.reader import ParamDBReader
from viva_ecoli_core.paramdb.resolve import resolve_or_build
from viva_ecoli_core.paramdb.writer import write_param_db

import pickle

BP = {"mode": "fast", "seed": 0, "condition": None, "fixed_media": None}
BP_AA = {**BP, "condition": "with_aa"}


def _variant():
    v = _basal()
    v["cfg-a"]["p7"] = 123.5
    v["cfg-arr"]["w"] = np.arange(5, dtype=np.float64) * 2
    v["cfg-b"]["y"]["extra"] = 9
    return v


def _builder(cfgs, condition="basal"):
    chassis = pickle.dumps(FakeSimData(condition), protocol=pickle.HIGHEST_PROTOCOL)

    def build_fn(target):
        d = Path(target)
        write_param_db(cfgs, d)
        (d / "chassis.pkl").write_bytes(chassis)
        (d / "meta.json").write_text("{}")
        (d / "initial_state.json").write_text(json.dumps({"cond": condition, "x": [1, 2]}))
    return build_fn


def _du(root):
    return sum(p.stat().st_size for p in Path(root).rglob("*") if p.is_file())


# ---------------------------------------------------------------- Part A
def test_condition_compressed_matches_full_build(tmp_path):
    store = tmp_path / "store"
    resolve_or_build(BP, _builder(_basal()), store_root=store)
    var = _variant()
    thin = resolve_or_build(BP_AA, _builder(var, "with_aa"), store_root=store)
    full = tmp_path / "full"
    _builder(var, "with_aa")(full)
    fr, tr = ParamDBReader(full), ParamDBReader(thin)
    assert sorted(fr.config_names()) == sorted(tr.config_names())
    for c in fr.config_names():
        assert_configs_equal(fr.get_config(c), tr.get_config(c), name=c)
    assert (full / "initial_state.json").read_bytes() == \
        (thin / "initial_state.json").read_bytes()


def test_second_condition_reuses_base_and_saves_disk(tmp_path, capsys):
    store = tmp_path / "store"
    # a sizeable config (~16MB array) so the saving clears the thin dir's fixed
    # DuckDB file overhead (~0.8MB); real param DBs are ~140MB per condition
    big = _basal()
    big["cfg-big"] = {f"k{i}": float(i) for i in range(5000)}
    big["cfg-arr2"] = {"m": np.random.default_rng(0).random(2_000_000)}
    var = copy.deepcopy(big)
    var["cfg-big"]["k3"] = -1.0
    d1 = resolve_or_build(BP, _builder(big), store_root=store)
    d2 = resolve_or_build(BP_AA, _builder(var, "with_aa"), store_root=store)
    ref = json.loads((d2 / "base_ref.json").read_text())
    bases = [p for p in store.iterdir() if p.is_dir() and (p / "chassis.pkl").exists()]
    assert len(bases) == 1 and bases[0].name == ref["base_key"]
    for f in (schema.DB_FILENAME, "chassis.pkl", "arrays"):
        assert not (d2 / f).exists(), f
    full = tmp_path / "full"
    _builder(var, "with_aa")(full)
    full_b, thin_b, total = _du(full), _du(d2), _du(store)
    print(f"\nSTORAGE full_dir={full_b}B thin_dir={thin_b}B store_total={total}B "
          f"2x_full={2 * full_b}B ratio={total / (2 * full_b):.3f}")
    assert thin_b < 0.2 * full_b
    assert total < 1.3 * full_b


def test_structural_diff_condition_round_trips(tmp_path):
    store = tmp_path / "store"
    resolve_or_build(BP, _builder(_basal()), store_root=store)
    var = _basal()
    var["cfg-a"]["lst"] = [1, 2, 3, 4, 5]          # list length change
    var["cfg-b"]["y"] = {"z": 2, "new": {"n": 1}}  # dict keys change
    var["cfg-b"]["only_here"] = 1
    thin = resolve_or_build(BP_AA, _builder(var, "with_aa"), store_root=store)
    full = tmp_path / "full"
    _builder(var, "with_aa")(full)
    fr, tr = ParamDBReader(full), ParamDBReader(thin)
    for c in fr.config_names():
        assert_configs_equal(fr.get_config(c), tr.get_config(c), name=c)
    assert tr.get_config("cfg-b")["only_here"] == 1


# ---------------------------------------------------------------- Part B
REAL_BP = {"mode": "fast", "rnaseq_source": "reference", "rnaseq_cross_fill": True,
           "operons_on": True, "condition": None, "fixed_media": None, "seed": 0}


@pytest.fixture(scope="module")
def real_sim_data(legacy_cache_dir):
    from viva_ecoli_core.paramdb.equivalence import live_loader
    return live_loader(str(legacy_cache_dir)).sim_data


@pytest.fixture(scope="module")
def real_store(real_sim_data, tmp_path_factory):
    """basal then with_aa into ONE store, each from an independent deepcopy
    (LoadSimData mutates sim_data.condition)."""
    from viva_ecoli_core.paramdb.materialize import materialize_param_db
    store = tmp_path_factory.mktemp("real_store")
    out = {}
    for name, bp in (("basal", REAL_BP), ("with_aa", {**REAL_BP, "condition": "with_aa"})):
        sd = copy.deepcopy(real_sim_data)

        def build_fn(target, sd=sd, bp=bp):
            materialize_param_db(sd, target, build_params=bp)
        out[name] = resolve_or_build(bp, build_fn, store_root=store)
    return store, out


def test_real_chassis_neutralization_deterministic(real_store):
    # reaching here means the 2nd build did NOT raise BaseArtifactMismatch
    store, d = real_store
    bases = [p for p in store.iterdir() if (p / "chassis.pkl").exists()]
    assert len(bases) == 1
    for n in ("basal", "with_aa"):
        ref = json.loads((d[n] / "base_ref.json").read_text())
        assert ref["base_key"] == bases[0].name
    t = d["with_aa"]
    for f in (schema.DB_FILENAME, "chassis.pkl", "arrays"):
        assert not (t / f).exists(), f
    print(f"\nREAL STORAGE basal_thin={_du(d['basal'])}B with_aa_thin={_du(t)}B "
          f"base={_du(bases[0])}B total={_du(store)}B")


@pytest.mark.xfail(strict=True, reason=(
    "REAL BUG found by Task 4: materialize_param_db never writes cache_version.json, "
    "but reader.thin_raw_loader_kw/resolve_chassis read the condition ONLY from "
    "cache_version.json build_params -> thin dirs built by the real materialize path "
    "lose condition/fixed_media (meta.json['build'] has them). Remove xfail once the "
    "reader falls back to meta.json['build'] or materialize writes the record."))
def test_real_nonbasal_condition_reapply(real_store, real_sim_data):
    from viva_ecoli_core.core import load_param_db_loader
    store, d = real_store
    loader = load_param_db_loader(str(d["with_aa"]))
    assert loader._raw_loader_kw.get("condition") == "with_aa"
    raw = loader._raw_loader("ecoli-mass")    # hydrates the shared base chassis
    assert raw.sim_data.condition == "with_aa"
    exp_nutrients = real_sim_data.conditions["with_aa"]["nutrients"]
    assert raw.media_timeline == ((0, exp_nutrients),)


def test_real_nonbasal_cached_configs_equal_full(real_store, real_sim_data, tmp_path):
    from viva_ecoli_core.paramdb.materialize import materialize_param_db
    store, d = real_store
    full = materialize_param_db(copy.deepcopy(real_sim_data), tmp_path / "full",
                                build_params={**REAL_BP, "condition": "with_aa"})
    fr, tr = ParamDBReader(full), ParamDBReader(d["with_aa"])
    assert sorted(fr.config_names()) == sorted(tr.config_names())
    for c in fr.config_names():
        assert_configs_equal(fr.get_config(c), tr.get_config(c), name=c)
    assert (full / "initial_state.json").read_bytes() == \
        (d["with_aa"] / "initial_state.json").read_bytes()
