"""Task 3: ParamDBReader composes base + thin overlay; legacy dirs unchanged."""
from __future__ import annotations

import json
import shutil
from pathlib import Path

import numpy as np
import pytest

from .test_overlay_writer import _basal, _stage
from viva_ecoli_core.paramdb import overlay as ov
from viva_ecoli_core.paramdb.equivalence import assert_configs_equal
from viva_ecoli_core.paramdb.reader import ParamDBReader, resolve_chassis
from viva_ecoli_core.paramdb.resolve import (ParamDBMissingBase, ParamDBStale,
                                              open_and_validate)


def _variant():
    v = _basal()
    v["cfg-a"]["p7"] = 123.5                       # row mode
    v["cfg-arr"]["w"] = np.arange(5, dtype=np.float64) * 2   # array row mode
    v["cfg-b"]["y"]["extra"] = 9                   # config mode
    return v


def _build(tmp_path, variant):
    store = tmp_path / "store"
    s0 = _stage(tmp_path, "s0", _basal())
    ov.split_to_base_overlay(s0, store, "BASE", "fit0")
    s1 = _stage(tmp_path, "s1", variant)
    ov.split_to_base_overlay(s1, store, "BASE", "fit1")
    return store, s1


def test_thin_equals_full_every_config(tmp_path):
    store, full = _build(tmp_path, _variant())
    full_r, thin_r = ParamDBReader(full), ParamDBReader(store / "fit1")
    assert sorted(full_r.config_names()) == sorted(thin_r.config_names())
    for name in full_r.config_names():
        assert_configs_equal(full_r.get_config(name), thin_r.get_config(name), name=name)
    assert thin_r.schema_version == full_r.schema_version


def test_first_build_thin_equals_base(tmp_path):
    store, _ = _build(tmp_path, _variant())
    r0 = ParamDBReader(store / "fit0")
    for n in r0.config_names():
        assert_configs_equal(ParamDBReader(store / "BASE").get_config(n),
                             r0.get_config(n), name=n)


def test_arrays_writeable_and_fresh(tmp_path):
    store, _ = _build(tmp_path, _variant())
    r = ParamDBReader(store / "fit1")
    a = r.get_config("cfg-arr")["w"]
    b = r.get_config("cfg-arr")["w"]
    assert a.flags.writeable and b.flags.writeable
    a[0] = 99.0
    assert b[0] == 0.0 and r.get_config("cfg-arr")["w"][0] == 0.0
    assert r.get_config("cfg-arr")["w"].tolist() == [0, 2, 4, 6, 8]


def test_config_and_drop_modes(tmp_path):
    v = _variant()
    del v["cfg-b"]
    store, full = _build(tmp_path, v)
    thin = ParamDBReader(store / "fit1")
    assert "cfg-b" not in thin.config_names()
    with pytest.raises(KeyError):
        thin.get_config("cfg-b")
    assert thin.get_config("cfg-a")["p7"] == 123.5
    for n in ParamDBReader(full).config_names():
        assert_configs_equal(ParamDBReader(full).get_config(n), thin.get_config(n), name=n)


def test_config_mode_structure(tmp_path):
    store, _ = _build(tmp_path, _variant())
    assert ParamDBReader(store / "fit1").get_config("cfg-b")["y"] == {"z": 2, "extra": 9}


def test_missing_base_raises_typed(tmp_path):
    store, _ = _build(tmp_path, _variant())
    shutil.rmtree(store / "BASE")
    with pytest.raises(ParamDBMissingBase):
        open_and_validate(store / "fit1")
    assert issubclass(ParamDBMissingBase, ParamDBStale)


def test_base_content_mismatch_raises(tmp_path):
    import duckdb
    store, _ = _build(tmp_path, _variant())
    con = duckdb.connect(str(store / "BASE" / "parameters.duckdb"))
    row = con.execute("SELECT config_name, node_id FROM params "
                      "WHERE value IS NOT NULL LIMIT 1").fetchone()
    con.execute("UPDATE params SET value = '\"__tampered__\"' "
                "WHERE config_name = ? AND node_id = ?", [row[0], row[1]])
    con.close()
    with pytest.raises(ParamDBMissingBase, match="base_content_sha256"):
        open_and_validate(store / "fit1")


def test_base_array_tamper_raises(tmp_path):
    # Review-Focus #5 end-to-end: an array-content change in the base (not a
    # param row) must also trip the open-time gate, since arrays.parquet bytes
    # are folded into base_content_fingerprint.
    import json
    store, _ = _build(tmp_path, _variant())
    arr = store / "BASE" / "arrays" / "arrays.parquet"
    raw = bytearray(arr.read_bytes())
    raw[-1] ^= 0x01  # flip one byte of the base array payload
    arr.write_bytes(bytes(raw))
    with pytest.raises(ParamDBMissingBase, match="base_content_sha256"):
        open_and_validate(store / "fit1")


def test_legacy_thin_without_content_sha_fails_loud(tmp_path):
    # A thin dir built BEFORE the chassis-free change recorded only
    # base_chassis_sha256 (no base_content_sha256). It must fail loud on open —
    # not silently skip the tamper gate (R1 loud-fail philosophy) — so a corrupt
    # legacy base can never open unverified.
    import json
    store, _ = _build(tmp_path, _variant())
    ref_path = store / "fit1" / ov.BASE_REF_FILENAME
    ref = json.loads(ref_path.read_text())
    ref.pop("base_content_sha256", None)          # simulate a pre-I2 thin dir
    ref["base_chassis_sha256"] = "legacy-sha"
    ref_path.write_text(json.dumps(ref))
    with pytest.raises(ParamDBMissingBase, match="base_content_sha256"):
        open_and_validate(store / "fit1")


def test_legacy_full_dir_loads_unchanged(tmp_path):
    d = _stage(tmp_path, "legacy", _variant())
    assert not (d / "base_ref.json").exists()
    r = ParamDBReader(d)
    assert r.get_config("cfg-a")["p7"] == 123.5
    assert r.get_config("cfg-arr")["w"].flags.writeable
    # no pickled object is persisted, so no chassis to resolve
    chassis, cond = resolve_chassis(d)
    assert chassis is None and cond is None


def test_resolve_chassis_thin_threads_condition_without_a_pickle(tmp_path):
    store, _ = _build(tmp_path, _variant())
    t = store / "fit1"
    (t / "cache_version.json").write_text(
        json.dumps({"build_params": {"condition": "with_aa"}}))
    chassis, cond = resolve_chassis(t)
    assert chassis is None and cond == "with_aa"
    (t / "cache_version.json").write_text(json.dumps({"build_params": {"condition": None}}))
    assert resolve_chassis(t)[1] is None


def test_is_hit_thin_marker(tmp_path):
    from viva_ecoli_core.paramdb.store import ParamStore
    store, _ = _build(tmp_path, _variant())
    s = ParamStore(store)
    assert s.is_hit("fit1", ov.BASE_REF_FILENAME)
    assert not s.is_hit("fit1")


def test_load_param_db_loader_threads_condition_and_fixed_media(tmp_path, monkeypatch):
    import viva_ecoli_core.paramdb.resolve as rs
    # synthetic DB lacks the required cache configs; the structural gate is
    # covered elsewhere, this test pins only the raw-loader plumbing.
    monkeypatch.setattr(rs, "open_and_validate", lambda d: None)
    from viva_ecoli_core.core import load_param_db_loader
    store, _ = _build(tmp_path, _variant())
    t = store / "fit1"
    (t / "cache_version.json").write_text(json.dumps(
        {"build_params": {"condition": "with_aa", "fixed_media": "M9"}}))
    loader = load_param_db_loader(str(t))
    assert loader._raw_sim_data_path is None   # no pickled object to fall back to
    assert loader._raw_loader_kw["condition"] == "with_aa"
    assert loader._raw_loader_kw["fixed_media"] == "M9"
    (t / "cache_version.json").write_text(json.dumps({"build_params": {}}))
    kw = load_param_db_loader(str(t))._raw_loader_kw
    assert "condition" not in kw and "fixed_media" not in kw




def test_stray_overlay_rows_not_duplicated(tmp_path):
    import duckdb
    store, full = _build(tmp_path, _variant())
    con = duckdb.connect(str(store / "fit1" / "overlay.duckdb"))
    con.execute("DELETE FROM overlay_meta WHERE config_name='cfg-a'")  # rows stay
    con.close()
    got = ParamDBReader(store / "fit1").get_config("cfg-a")
    base = ParamDBReader(store / "BASE").get_config("cfg-a")
    assert_configs_equal(base, got, name="cfg-a")


def test_verify_cache_version_rejects_thin_dir(tmp_path):
    from viva_ecoli_core.library.cache_version import verify_cache_version
    store, _ = _build(tmp_path, _variant())
    with pytest.raises(ValueError):
        verify_cache_version(str(store / "fit1"))
