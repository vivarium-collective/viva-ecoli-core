"""Tests for the config-equivalence harness (Phase 2 safety net)."""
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
    assert f"differs at config[{path!r}]" in str(ei.value) and "'demo'" in str(ei.value)


def test_keypath_is_specific():
    a, b = _make(), _make()
    b["callable"] = a["callable"]
    b["nested"][1][2]["x"] = np.array([1, 3])
    with pytest.raises(AssertionError, match=r"\['nested'\]\[1\]\[2\]\['x'\]"):
        assert_configs_equal(a, b, name="demo")


def test_sparse_cases():
    import scipy.sparse as sp
    m = sp.csr_matrix(np.array([[1.0, np.nan], [0, 2.0]]))
    assert_configs_equal({"m": m}, {"m": m.copy()}, name="sp")  # NaN-safe
    v = m.copy(); v.data[0] = 5.0
    with pytest.raises(AssertionError, match=r"config\['m'\]"):
        assert_configs_equal({"m": m}, {"m": v}, name="sp")
    with pytest.raises(AssertionError, match=r"config\['m'\]"):
        assert_configs_equal({"m": m}, {"m": m.tocsc()}, name="sp")


def test_other_branches():
    from unum import Unum  # noqa: F401
    import vivarium  # noqa: F401
    u = Unum.unit("m", 1)
    assert_configs_equal({"u": 2 * u}, {"u": 2 * u}, name="u")
    for bad in (3 * u, 2.0, 2 * Unum.unit("s", 1)):
        with pytest.raises(AssertionError, match=r"config\['u'\]"):
            assert_configs_equal({"u": 2 * u}, {"u": bad}, name="u")
    with pytest.raises(AssertionError, match=r"config\['t'\]"):
        assert_configs_equal({"t": [1, 2]}, {"t": (1, 2)}, name="t")
    with pytest.raises(AssertionError, match="keys differ"):
        assert_configs_equal({"a": 1}, {"a": 1, "b": 2}, name="k")
    with pytest.raises(AssertionError, match=r"config\['f'\]"):
        assert_configs_equal({"f": int}, {"f": float}, name="f")
    obj = np.empty(2, dtype=object); obj[0] = np.array([1]); obj[1] = np.array([2])
    obj2 = obj.copy(); obj2[1] = np.array([3])
    assert_configs_equal({"o": obj}, {"o": obj.copy()}, name="o")
    with pytest.raises(AssertionError, match=r"config\['o'\]\[1\]"):
        assert_configs_equal({"o": obj}, {"o": obj2}, name="o")


def test_callable_repr_fallback():
    def boom(x):
        raise ValueError
    assert_configs_equal({"f": boom}, {"f": boom}, name="f")
    def boom2(x):
        raise ValueError
    with pytest.raises(AssertionError, match="code differs"):
        assert_configs_equal({"f": boom}, {"f": boom2}, name="f")

    class Opaque:
        def __init__(self, tag):
            self.tag = tag
        __slots__ = ("tag",)
        def __call__(self, x):
            raise ValueError
        def __repr__(self):
            return f"Opaque({self.tag})"
    assert_configs_equal({"f": Opaque(1)}, {"f": Opaque(1)}, name="f")
    with pytest.raises(AssertionError, match="repr differs"):
        assert_configs_equal({"f": Opaque(1)}, {"f": Opaque(2)}, name="f")


def test_callable_structure_sees_constants_and_bound_state():
    # 2-arg callables are not grid-evaluable, so these hit the structural fallback.
    same = lambda t, y: t * 2.0  # noqa: E731
    same2 = lambda t, y: t * 2.0  # noqa: E731
    other = lambda t, y: t * 3.0  # noqa: E731
    assert_configs_equal({"f": same}, {"f": same2}, name="f")
    with pytest.raises(AssertionError, match=r"config\['f'\]"):
        assert_configs_equal({"f": same}, {"f": other}, name="f")

    class Box:
        def __init__(self, k):
            self.k = k

        def m(self, t, y):
            return self.k

    assert_configs_equal({"f": Box(1).m}, {"f": Box(1).m}, name="f")
    with pytest.raises(AssertionError, match=r"config\['f'\]\.__self__"):
        assert_configs_equal({"f": Box(1).m}, {"f": Box(2).m}, name="f")


def test_cached_names_single_source():
    from viva_ecoli_core import core
    assert all_cached_config_names() == list(core._CACHE_CONFIG_NAMES)
    assert len(all_cached_config_names()) == 27


# Known redux-only getters that may legitimately fail on the legacy bundle.
# On the reference bundle all 27 build, so the floor is the full set minus this slack.
MIN_COMPARED = 24


def test_live_vs_live_cached_configs(legacy_cache_dir, legacy_bundle_verify_bypass):
    la, lb = live_loader(str(legacy_cache_dir)), live_loader(str(legacy_cache_dir))
    assert la is not lb
    compared, dropped = [], []
    for name in all_cached_config_names():
        try:
            a = la.get_config_by_name(name)
            b = lb.get_config_by_name(name)
        except Exception:  # noqa: BLE001 - redux-only configs may not build on legacy bundle
            dropped.append(name)
            continue
        assert a is not b
        assert_configs_equal(a, b, name=name)
        compared.append(name)
    assert len(compared) >= MIN_COMPARED, f"only {len(compared)} compared; dropped={dropped}"
