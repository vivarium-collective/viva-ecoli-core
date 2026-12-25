"""Task 2: build-time split of a full param-DB dir into shared base + thin overlay.

Synthetic configs go through the REAL writer (write_param_db); no ParCa fit.
"""
from __future__ import annotations

import json
import pickle
import types
from pathlib import Path

import duckdb
import numpy as np
import pyarrow.parquet as pq
import pytest

from viva_ecoli_core.paramdb import overlay as ov
from viva_ecoli_core.paramdb import schema
from viva_ecoli_core.paramdb.resolve import resolve_or_build
from viva_ecoli_core.paramdb.writer import write_param_db

class FakeSimData:
    """Stand-in chassis: differs across 'conditions' ONLY in ``.condition``."""
    def __init__(self, condition="basal"):
        self.condition = condition
        self.table = {"a": [1, 2, 3], "b": (4, 5)}


CHASSIS = pickle.dumps(FakeSimData("basal"), protocol=pickle.HIGHEST_PROTOCOL)


def _basal():
    return {
        "cfg-a": {f"p{i}": float(i) for i in range(100)} | {"lst": [1, 2, 3]},
        "cfg-b": {"x": 1, "y": {"z": 2}},
        "cfg-arr": {"w": np.arange(5, dtype=np.float64), "k": 7},
    }


def _stage(tmp, name, configs, chassis=CHASSIS):
    """A staging dir as materialize now writes it: DB + arrays + meta (with a
    condition-invariant ``source_content_sha256``), and NO pickled object. The
    ``chassis`` bytes only seed the source hash — two 'conditions' of the same
    FakeSimData hash equal (invariant modulo ``.condition``)."""
    from viva_ecoli_core.paramdb.base_fingerprint import neutralized_source_sha256
    d = Path(tmp) / name
    write_param_db(configs, d)
    src = neutralized_source_sha256(pickle.loads(chassis))
    (d / "meta.json").write_text(
        json.dumps({"build": name, "source_content_sha256": src}))
    (d / "initial_state.json").write_text(json.dumps({"s": name}))
    (d / "cache_version.json").write_text(json.dumps({"v": 4}))
    return d


def _overlay_rows(overlay_dir):
    con = duckdb.connect(str(Path(overlay_dir) / ov.OVERLAY_DB_FILENAME), read_only=True)
    try:
        rows = con.execute("SELECT config_name, node_id, key_path, kind, value, array_id "
                           "FROM params").fetchall()
        modes = dict(con.execute("SELECT config_name, mode FROM overlay_meta").fetchall())
    finally:
        con.close()
    return rows, modes


def _split(tmp, store, stage, fit_key, base_key="BASE"):
    out = Path(store) / fit_key
    ov.split_to_base_overlay(stage, store, base_key, fit_key)
    return out


def test_overlay_contains_only_differing_leaves(tmp_path):
    store = tmp_path / "store"
    s0 = _stage(tmp_path, "s0", _basal())
    t0 = _split(tmp_path, store, s0, "fit0")
    rows0, modes0 = _overlay_rows(t0)
    assert rows0 == [] and modes0 == {}          # first build == base

    var = _basal()
    var["cfg-a"]["p42"] = 999.0
    s1 = _stage(tmp_path, "s1", var)
    t1 = _split(tmp_path, store, s1, "fit1")
    rows, modes = _overlay_rows(t1)
    assert modes == {"cfg-a": "row"}
    assert len(rows) == 1
    assert "p42" in rows[0][2] and json.loads(rows[0][4])["v"] == 999.0
    assert not (t1 / ov.OVERLAY_ARRAYS_FILENAME).exists()


def test_thin_dir_layout(tmp_path):
    store = tmp_path / "store"
    _split(tmp_path, store, _stage(tmp_path, "s0", _basal()), "fit0")
    t = _split(tmp_path, store, _stage(tmp_path, "s1", _basal()), "fit1")
    assert sorted(p.name for p in t.iterdir()) == sorted([
        "base_ref.json", "overlay.duckdb", "initial_state.json",
        "cache_version.json", "meta.json"])
    assert json.loads((t / "base_ref.json").read_text())["base_key"] == "BASE"
    assert json.loads((t / "meta.json").read_text())["build"] == "s1"
    base = store / "BASE"
    assert {p.name for p in base.iterdir()} == {
        "parameters.duckdb", "arrays", "meta.json"}


def test_structural_diff_uses_config_mode(tmp_path):
    store = tmp_path / "store"
    _split(tmp_path, store, _stage(tmp_path, "s0", _basal()), "fit0")
    var = _basal()
    var["cfg-a"]["lst"] = [1, 2, 3, 4, 5]          # list grew
    var["cfg-b"]["y"]["new_key"] = 3               # dict gained a key
    t = _split(tmp_path, store, _stage(tmp_path, "s1", var), "fit1")
    rows, modes = _overlay_rows(t)
    assert modes == {"cfg-a": "config", "cfg-b": "config"}
    n_a = len([r for r in rows if r[0] == "cfg-a"])
    # all rows of the config captured (100 scalars + list + 5 elems + root...)
    assert n_a >= 100 + 1 + 5
    assert {r[0] for r in rows} == {"cfg-a", "cfg-b"}


def test_array_valued_diff_goes_to_overlay_arrays(tmp_path):
    store = tmp_path / "store"
    s0 = _stage(tmp_path, "s0", _basal())
    _split(tmp_path, store, s0, "fit0")
    var = _basal()
    var["cfg-arr"]["w"] = np.arange(5, dtype=np.float64) * 3
    t = _split(tmp_path, store, _stage(tmp_path, "s1", var), "fit1")
    rows, modes = _overlay_rows(t)
    assert modes == {"cfg-arr": "row"}
    assert len(rows) == 1 and rows[0][3] == schema.Kind.ARRAY
    tbl = pq.read_table(t / ov.OVERLAY_ARRAYS_FILENAME)
    base_ids = pq.read_table(store / "BASE" / "arrays" / "arrays.parquet")["array_id"].to_pylist()
    assert tbl["array_id"].to_pylist() == [rows[0][5]]
    assert rows[0][5] > max(base_ids)              # disjoint id space
    got = np.frombuffer(tbl["data"].to_pylist()[0], dtype=np.float64)
    assert got.tolist() == (np.arange(5) * 3.0).tolist()


def test_array_shift_does_not_force_config_mode(tmp_path):
    """A new array early in the id space shifts later array ids; content-based
    matching keeps unrelated configs out of the overlay."""
    store = tmp_path / "store"
    _split(tmp_path, store, _stage(tmp_path, "s0", _basal()), "fit0")
    var = _basal()
    var["cfg-a"]["extra"] = np.ones(3)             # adds an array before cfg-arr's
    t = _split(tmp_path, store, _stage(tmp_path, "s1", var), "fit1")
    _, modes = _overlay_rows(t)
    assert modes == {"cfg-a": "config"}


def test_base_promoted_once_and_unchanged(tmp_path):
    store = tmp_path / "store"
    _split(tmp_path, store, _stage(tmp_path, "s0", _basal()), "fit0")
    base_db = store / "BASE" / "parameters.duckdb"
    before = base_db.read_bytes()
    mtime = base_db.stat().st_mtime_ns
    var = _basal()
    var["cfg-b"]["x"] = 5
    _split(tmp_path, store, _stage(tmp_path, "s1", var), "fit1")
    assert base_db.read_bytes() == before and base_db.stat().st_mtime_ns == mtime


def test_mismatched_source_fails_loud(tmp_path):
    store = tmp_path / "store"
    _split(tmp_path, store, _stage(tmp_path, "s0", _basal()), "fit0")
    before = (store / "BASE" / "parameters.duckdb").read_bytes()
    # a genuinely different source object -> different source_content_sha256
    bad = _stage(tmp_path, "s1", _basal(), chassis=pickle.dumps(types.SimpleNamespace(condition="x", d=1)))
    with pytest.raises(ov.BaseArtifactMismatch):
        ov.split_to_base_overlay(bad, store, "BASE", "fit1")
    assert (store / "BASE" / "parameters.duckdb").read_bytes() == before  # base not overwritten


def test_roundtrip_check_catches_bad_overlay(tmp_path):
    store = tmp_path / "store"
    s0 = _stage(tmp_path, "s0", _basal())
    _split(tmp_path, store, s0, "fit0")
    var = _basal()
    var["cfg-a"]["p1"] = -1.0
    s1 = _stage(tmp_path, "s1", var)
    t = _split(tmp_path, store, s1, "fit1")
    con = duckdb.connect(str(t / ov.OVERLAY_DB_FILENAME))
    con.execute("DELETE FROM params")
    con.close()
    with pytest.raises(ov.OverlayRoundTripError):
        ov.verify_round_trip(store / "BASE", s1, t)


def test_dropped_config_marked(tmp_path):
    store = tmp_path / "store"
    _split(tmp_path, store, _stage(tmp_path, "s0", _basal()), "fit0")
    var = _basal()
    del var["cfg-b"]
    t = _split(tmp_path, store, _stage(tmp_path, "s1", var), "fit1")
    rows, modes = _overlay_rows(t)
    assert modes == {"cfg-b": "drop"} and rows == []


def test_resolve_or_build_two_conditions_share_base(tmp_path):
    store = tmp_path / "store"
    calls = []

    def mk(cfgs):
        def build_fn(target):
            calls.append(target)
            d = Path(target)
            write_param_db(cfgs, d)
            # same source object across conditions -> same source hash -> shares
            # the base (configs still differ per condition).
            (d / "meta.json").write_text(
                json.dumps({"source_content_sha256": "SHARED"}))
        return build_fn

    bp = {"mode": "fast", "seed": 0, "condition": None, "fixed_media": None}
    var = _basal()
    var["cfg-b"]["x"] = 9
    d1 = resolve_or_build(bp, mk(_basal()), store_root=store)
    d2 = resolve_or_build({**bp, "condition": "with_aa"}, mk(var), store_root=store)
    assert len(calls) == 2 and d1 != d2
    assert (d1 / "base_ref.json").exists() and (d2 / "base_ref.json").exists()
    assert json.loads((d1 / "base_ref.json").read_text()) == \
        json.loads((d2 / "base_ref.json").read_text())
    assert not (d2 / schema.DB_FILENAME).exists()
    # hit -> no rebuild, and no leftover staging dirs
    assert resolve_or_build({**bp, "condition": "with_aa"}, mk(var), store_root=store) == d2
    assert len(calls) == 2
    assert not [p for p in store.iterdir() if p.name.startswith(".")
                and p.is_dir()]
    _, modes = _overlay_rows(d2)
    assert modes == {"cfg-b": "row"}


def test_same_source_shares_base_across_conditions(tmp_path):
    from viva_ecoli_core.paramdb.base_fingerprint import base_content_fingerprint

    store = tmp_path / "store"
    mk = lambda c: pickle.dumps(FakeSimData(c), protocol=pickle.HIGHEST_PROTOCOL)
    assert mk("basal") != mk("with_aa")            # raw objects differ by condition
    _split(tmp_path, store, _stage(tmp_path, "s0", _basal(), chassis=mk("with_aa")), "fit0")
    # a different condition of the SAME object (invariant modulo .condition) shares
    t = _split(tmp_path, store, _stage(tmp_path, "s1", _basal(), chassis=mk("no_oxygen")), "fit1")
    assert not (store / "BASE" / "chassis.pkl").exists()   # no pickled object persisted
    ref = json.loads((t / "base_ref.json").read_text())
    assert ref["base_key"] == "BASE"
    assert "base_chassis_sha256" not in ref
    assert ref["base_content_sha256"] == base_content_fingerprint(store / "BASE")
    # a genuinely different source object still fails loud
    other = FakeSimData("x"); other.table = {"a": [9]}
    bad = _stage(tmp_path, "s2", _basal(), chassis=pickle.dumps(other))
    with pytest.raises(ov.BaseArtifactMismatch):
        ov.split_to_base_overlay(bad, store, "BASE", "fit2")


def _two_builds(tmp_path):
    store = tmp_path / "store"
    _split(tmp_path, store, _stage(tmp_path, "s0", _basal()), "fit0")
    var = _basal()
    var["cfg-arr"]["w"] = np.arange(5, dtype=np.float64) * 3
    var["cfg-a"]["p1"] = -1.0
    s1 = _stage(tmp_path, "s1", var)
    return store, s1, _split(tmp_path, store, s1, "fit1")


def test_roundtrip_check_catches_corrupt_array_id_and_mode(tmp_path):
    store, s1, t = _two_builds(tmp_path)
    ov.verify_round_trip(store / "BASE", s1, t)    # sanity: passes untouched
    db = str(t / ov.OVERLAY_DB_FILENAME)
    con = duckdb.connect(db)
    con.execute("UPDATE params SET array_id = 0 WHERE array_id IS NOT NULL")
    con.close()
    with pytest.raises(ov.OverlayRoundTripError):
        ov.verify_round_trip(store / "BASE", s1, t)

    store, s1, t = _two_builds(tmp_path / "again")
    con = duckdb.connect(str(t / ov.OVERLAY_DB_FILENAME))
    con.execute("UPDATE overlay_meta SET mode = 'config' WHERE config_name = 'cfg-a'")
    con.close()
    with pytest.raises(ov.OverlayRoundTripError):
        ov.verify_round_trip(store / "BASE", s1, t)
