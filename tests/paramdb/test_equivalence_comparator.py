"""Tests for the config-equivalence harness (Phase 2 safety net)."""
import copy

import numpy as np
import pytest

from viva_ecoli_core.paramdb.equivalence import (
    all_cached_config_names, assert_configs_equal, live_loader)
from viva_ecoli_core.types.quantity import ureg


def _make():
    structured = np.array([(1, 2.5), (3, 4.5)], dtype=[("a", "i4"), ("b", "f8")])
    return {
        "arr": np.arange(6, dtype="f8"),
        "nan_arr": np.array([1.0, np.nan]),
        "structured": structured,
        "qty": 3.0 * ureg.second,
        "nested": {1: [1, 2, {"x": np.array([1, 2])}], "s": "txt"},
        "fn_spec": {"_function": "f", "_data": {"k": np.array([1.0, 2.0])}},
        "callable": lambda x: x * 2,
        "scalar": 7,
    }


def test_comparator_passes_identical():
    a, b = _make(), _make()
    b["callable"] = lambda x: x * 2
    assert_configs_equal(a, b, name="demo")
    assert_configs_equal(a, copy.deepcopy({k: v for k, v in a.items() if k != "callable"}) | {"callable": a["callable"]}, name="demo")


def _perturb_cases():
    def arr(c): c["arr"] = c["arr"].copy(); c["arr"][3] += 1
    def dtype(c): c["arr"] = c["arr"].astype("f4")
    def struct(c): c["structured"] = c["structured"].copy(); c["structured"]["b"][1] = 9
    def struct_order(c): c["structured"] = c["structured"][["b", "a"]].copy()
    def qty(c): c["qty"] = 4.0 * ureg.second
    def unit(c): c["qty"] = 3.0 * ureg.minute
    def bare(c): c["qty"] = 3.0
    def nested(c): c["nested"][1][2]["x"] = np.array([1, 3])
    def intkey(c): c["nested"][2] = c["nested"].pop(1)
    def spec_name(c): c["fn_spec"]["_function"] = "g"
    def spec_data(c): c["fn_spec"]["_data"]["k"] = np.array([1.0, 3.0])
    def call(c): c["callable"] = lambda x: x * 3
    def spec_vs_call(c): c["fn_spec"] = lambda x: x
    def scalar(c): c["scalar"] = 8
    def nan(c): c["nan_arr"] = np.array([1.0, 2.0])
    return [
        (arr, "arr"), (dtype, "arr"), (struct, "structured"), (struct_order, "structured"),
        (qty, "qty"), (unit, "qty"), (bare, "qty"), (nested, "nested"), (intkey, "nested"),
        (spec_name, "fn_spec"), (spec_data, "fn_spec"), (call, "callable"),
        (spec_vs_call, "fn_spec"), (scalar, "scalar"), (nan, "nan_arr"),
    ]


@pytest.mark.parametrize("mutate,path", _perturb_cases(), ids=lambda v: getattr(v, "__name__", v))
def test_comparator_flags_known_differences(mutate, path):
    a, b = _make(), _make()
    b["callable"] = lambda x: x * 2
    mutate(b)
    with pytest.raises(AssertionError) as ei:
        assert_configs_equal(a, b, name="demo")
    assert path in str(ei.value) and "demo" in str(ei.value)


def test_keypath_is_specific():
    a, b = _make(), _make()
    b["callable"] = a["callable"]
    b["nested"][1][2]["x"] = np.array([1, 3])
    with pytest.raises(AssertionError, match=r"\['nested'\]\[1\]\[2\]\['x'\]"):
        assert_configs_equal(a, b, name="demo")


def test_cached_names_single_source():
    from viva_ecoli_core import core
    assert all_cached_config_names() == list(core._CACHE_CONFIG_NAMES)
    assert len(all_cached_config_names()) == 27


def test_live_vs_live_cached_configs(legacy_cache_dir, legacy_bundle_verify_bypass):
    loader = live_loader(str(legacy_cache_dir))
    checked = 0
    for name in all_cached_config_names():
        try:
            a = loader.get_config_by_name(name)
            b = loader.get_config_by_name(name)
        except Exception:  # noqa: BLE001 - redux-only configs may not build on legacy bundle
            continue
        assert_configs_equal(a, b, name=name)
        checked += 1
    assert checked > 0
