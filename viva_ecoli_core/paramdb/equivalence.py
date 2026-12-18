"""Config-equivalence harness: deep-compare two ``get_*_config`` outputs.

Raises ``AssertionError`` naming the first differing key-path.
"""
from __future__ import annotations

import os

import numpy as np

_SAMPLE_GRID = (0.0, 0.5, 1.0, 2.0, 10.0, 100.0)


def all_cached_config_names() -> list[str]:
    from viva_ecoli_core import core
    return list(core._CACHE_CONFIG_NAMES)


def live_loader(bundle_dir):
    from viva_ecoli_core.library.sim_data import LoadSimData
    return LoadSimData(sim_data_path=os.path.join(bundle_dir, "simData.cPickle"), seed=0)


class _Diff(AssertionError):
    pass


def _fail(path, msg):
    raise _Diff(f"{path}: {msg}")


def _is_unum(x):
    t = type(x)
    return t.__name__ == "Unum" and t.__module__.startswith("unum")


def _is_pint(x):
    return type(x).__module__.startswith("pint") and hasattr(x, "magnitude") and hasattr(x, "units")


def _is_sparse(x):
    return type(x).__module__.startswith("scipy.sparse")


def _is_spec(x):
    return isinstance(x, dict) and "_function" in x and "_data" in x


def _eval_callable(fn):
    out = []
    for v in _SAMPLE_GRID:
        try:
            out.append(("ok", fn(v)))
        except Exception:  # noqa: BLE001 - defensive; comparator must not crash
            return None
    return out


def _cmp_array(a, b, path):
    if a.dtype != b.dtype:
        _fail(path, f"dtype differs: {a.dtype} != {b.dtype}")
    if a.shape != b.shape:
        _fail(path, f"shape differs: {a.shape} != {b.shape}")
    if a.dtype.names:
        for f in a.dtype.names:
            _cmp_array(np.asarray(a[f]), np.asarray(b[f]), f"{path}[{f!r}]")
        return
    try:
        eq = np.array_equal(a, b, equal_nan=True)
    except TypeError:
        eq = np.array_equal(a, b)
    if not eq:
        idx = np.argwhere(~((a == b) | (_isnan(a) & _isnan(b))))
        where = f" first at index {tuple(int(i) for i in idx[0])}" if len(idx) else ""
        _fail(path, f"array values differ{where}")


def _isnan(a):
    try:
        return np.isnan(a)
    except TypeError:
        return np.zeros(a.shape, dtype=bool)


def _cmp(a, b, path):
    if _is_pint(a) or _is_pint(b):
        if not (_is_pint(a) and _is_pint(b)):
            _fail(path, f"unit-carrying vs bare: {type(a).__name__} vs {type(b).__name__}")
        if a.units != b.units:
            _fail(path, f"units differ: {a.units} != {b.units}")
        return _cmp(a.magnitude, b.magnitude, f"{path}.magnitude")
    if _is_unum(a) or _is_unum(b):
        if not (_is_unum(a) and _is_unum(b)):
            _fail(path, f"unit-carrying vs bare: {type(a).__name__} vs {type(b).__name__}")
        if a.strUnit() != b.strUnit():
            _fail(path, f"units differ: {a.strUnit()} != {b.strUnit()}")
        return _cmp(a.asNumber(), b.asNumber(), f"{path}.magnitude")
    if _is_spec(a) or _is_spec(b):
        if not (_is_spec(a) and _is_spec(b)):
            _fail(path, "function spec vs non-spec")
        if a["_function"] != b["_function"]:
            _fail(path, f"_function differs: {a['_function']!r} != {b['_function']!r}")
        return _cmp(a["_data"], b["_data"], f"{path}['_data']")
    if _is_sparse(a) or _is_sparse(b):
        if not (_is_sparse(a) and _is_sparse(b)):
            _fail(path, f"sparse vs {type(b if _is_sparse(a) else a).__name__}")
        if a.shape != b.shape or a.dtype != b.dtype or a.format != b.format:
            _fail(path, "sparse shape/dtype/format differs")
        if (a != b).nnz:
            _fail(path, "sparse values differ")
        return None
    if isinstance(a, np.ndarray) or isinstance(b, np.ndarray):
        if not (isinstance(a, np.ndarray) and isinstance(b, np.ndarray)):
            _fail(path, f"ndarray vs {type(b if isinstance(a, np.ndarray) else a).__name__}")
        return _cmp_array(a, b, path)
    if isinstance(a, dict) or isinstance(b, dict):
        if not (isinstance(a, dict) and isinstance(b, dict)):
            _fail(path, f"type differs: {type(a).__name__} vs {type(b).__name__}")
        if set(a) != set(b):
            _fail(path, f"keys differ: only-expected={sorted(map(repr, set(a) - set(b)))} "
                        f"only-actual={sorted(map(repr, set(b) - set(a)))}")
        for k in a:
            _cmp(a[k], b[k], f"{path}[{k!r}]")
        return None
    if isinstance(a, (list, tuple)) or isinstance(b, (list, tuple)):
        if type(a) is not type(b):
            _fail(path, f"type differs: {type(a).__name__} vs {type(b).__name__}")
        if len(a) != len(b):
            _fail(path, f"length differs: {len(a)} != {len(b)}")
        for i, (x, y) in enumerate(zip(a, b)):
            _cmp(x, y, f"{path}[{i}]")
        return None
    if callable(a) or callable(b):
        if not (callable(a) and callable(b)):
            _fail(path, "callable vs non-callable")
        if a is b:
            return None
        ra, rb = _eval_callable(a), _eval_callable(b)
        if ra is None or rb is None:
            # Not evaluable on the grid: fall back to repr comparison.
            if repr(a) != repr(b):
                _fail(path, "callables not evaluable on sample grid and repr differs")
            return None
        for v, (_, x), (_, y) in zip(_SAMPLE_GRID, ra, rb):
            try:
                _cmp(x, y, f"{path}({v})")
            except _Diff as e:
                _fail(path, f"callables differ on sample grid: {e}")
        return None
    if type(a) is not type(b) and not (isinstance(a, (int, float, np.number)) and
                                       isinstance(b, (int, float, np.number)) and
                                       not isinstance(a, bool) and not isinstance(b, bool)):
        _fail(path, f"type differs: {type(a).__name__} vs {type(b).__name__}")
    try:
        same = bool(a == b) or (a != a and b != b)
    except Exception:  # noqa: BLE001
        same = repr(a) == repr(b)
    if not same:
        _fail(path, f"{a!r} != {b!r}")
    return None


def assert_configs_equal(expected: dict, actual: dict, *, name: str) -> None:
    """Deep-compare two config dicts; ``AssertionError`` names the first differing key-path."""
    try:
        _cmp(expected, actual, "config")
    except _Diff as e:
        raise AssertionError(f"config {name!r} differs at {e}") from None
