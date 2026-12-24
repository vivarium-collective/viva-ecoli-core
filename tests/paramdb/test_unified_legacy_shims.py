"""The legacy-shim table covers every migrated config at BOTH load sites
(param-DB loader and legacy cache loader)."""
import pytest

from viva_ecoli_core import core

REF = {"_function": "f", "_data": {"d": 1}}


def _legacy_configs():
    cfgs = {}
    for name, rules in core._LEGACY_SHIMS.items():
        c = {}
        for key, beh in rules:
            if beh == "unwrap":
                c[key] = dict(REF)
            elif beh == "drop_ref":
                c[key] = dict(REF)
            elif beh == "pop":
                c[key] = object()
        c["keep"] = 7
        cfgs[name] = c
    return cfgs


def _assert_clean(cfgs):
    assert set(core._LEGACY_SHIMS) <= set(cfgs)
    for name, rules in core._LEGACY_SHIMS.items():
        c = cfgs[name]
        assert c["keep"] == 7
        for key, beh in rules:
            if beh == "unwrap":
                assert c[key] == {"d": 1}, (name, key)
            elif beh in ("drop_ref", "pop"):
                assert key not in c, (name, key)


def test_table_covers_all_seven_legacy_configs():
    assert set(core._LEGACY_SHIMS) == {
        "ecoli-polypeptide-elongation", "ecoli-tf-binding",
        "ecoli-polypeptide-initiation", "ecoli-chromosome-replication",
        "ecoli-transcript-elongation", "ecoli-transcript-initiation",
        "ecoli-metabolism"}


def test_apply_is_complete_and_idempotent():
    cfgs = _legacy_configs()
    core.apply_legacy_shims(cfgs)
    _assert_clean(cfgs)
    core.apply_legacy_shims(cfgs)
    _assert_clean(cfgs)


def test_site_legacy_cache_loader(monkeypatch):
    cfgs = _legacy_cache = _legacy_configs()
    cfgs["ecoli-polypeptide-elongation"]["translation_supply"] = True
    cfgs["ecoli-polypeptide-elongation"]["trna_charging"] = True
    monkeypatch.setattr(core, "_is_param_db_dir", lambda d: False)
    monkeypatch.setattr(core, "_cache_verify_skipped", lambda: True)
    monkeypatch.setattr(core, "_load_cache_bundle_cached",
                        lambda d: ({}, {"configs": cfgs}))
    core.load_cache_bundle("x")
    _assert_clean(cfgs)
    assert "translation_supply" not in cfgs["ecoli-polypeptide-elongation"]


def test_site_param_db_loader(monkeypatch):
    cfgs = _legacy_configs()

    class FakeLoader:
        _raw_loader_instance = None

        def get_config_by_name(self, n):
            return cfgs.setdefault(n, {})

        def get_unique_names(self):
            return ["u"]

        def get_dry_mass_inc_dict(self):
            return {}

    monkeypatch.setattr(core, "load_param_db_loader", lambda d: FakeLoader())
    core._load_param_db_core.cache_clear()
    try:
        core._load_param_db_core("nonexistent-db-dir")
    finally:
        core._load_param_db_core.cache_clear()
    _assert_clean(cfgs)
