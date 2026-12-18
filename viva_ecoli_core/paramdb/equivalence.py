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
    if a.dtype == object:
        for i, (x, y) in enumerate(zip(a.ravel(), b.ravel())):
            _cmp(x, y, f"{path}[{i}]")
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


def _code_key(c):
    consts = tuple(_code_key(k) if hasattr(k, "co_code") else k for k in c.co_consts)
    return (c.co_code, consts, c.co_names, c.co_varnames, c.co_freevars, c.co_cellvars,
            c.co_argcount, c.co_posonlyargcount, c.co_kwonlyargcount, c.co_flags)


def _cmp_callable_structure(a, b, path):
    import functools
    if isinstance(a, functools.partial):
        _cmp(a.func, b.func, f"{path}.func")
        _cmp(a.args, b.args, f"{path}.args")
        _cmp(a.keywords, b.keywords, f"{path}.keywords")
        return None
    import types
    if isinstance(a, types.MethodType):
        _cmp(a.__self__, b.__self__, f"{path}.__self__")
        return _cmp_callable_structure(a.__func__, b.__func__, f"{path}.__func__")
    if hasattr(a, "__code__"):
        # Code identity: bytecode, consts, names, arity. (code.__eq__ also compares
        # line/column tables, so identical lambdas on different lines would differ.)
        if (a.__module__, a.__qualname__) != (b.__module__, b.__qualname__) or \
                _code_key(a.__code__) != _code_key(b.__code__):
            _fail(path, "callables not evaluable on sample grid and code differs")
        _cmp(a.__defaults__ or (), b.__defaults__ or (), f"{path}.__defaults__")
        ca = [c.cell_contents for c in (a.__closure__ or ())]
        cb = [c.cell_contents for c in (b.__closure__ or ())]
        _cmp(ca, cb, f"{path}.__closure__")
        return None
    if repr(a) != repr(b):
        _fail(path, "callables not evaluable on sample grid and repr differs")
    return None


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
        ca, cb = a.tocoo(), b.tocoo()
        ca.sum_duplicates(); cb.sum_duplicates()
        da = {(int(r), int(c)): v for r, c, v in zip(ca.row, ca.col, ca.data)}
        db = {(int(r), int(c)): v for r, c, v in zip(cb.row, cb.col, cb.data)}
        if set(da) != set(db):
            _fail(path, "sparse sparsity pattern differs")
        for k, v in da.items():
            w = db[k]
            if not (v == w or (v != v and w != w)):  # NaN == NaN here
                _fail(path, f"sparse values differ at {k}")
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
        if type(a) is not type(b):
            _fail(path, f"type differs: {type(a).__name__} vs {type(b).__name__}")
        if a is b:
            return None
        ra, rb = _eval_callable(a), _eval_callable(b)
        if ra is None or rb is None:
            # Not evaluable on the grid: structural fallback (code + closure/defaults/partial
            # state), else repr. Addresses in repr make separate instances differ, so
            # prefer structure where available.
            return _cmp_callable_structure(a, b, path)
        for v, (_, x), (_, y) in zip(_SAMPLE_GRID, ra, rb):
            try:
                _cmp(x, y, f"{path}({v})")
            except _Diff as e:
                _fail(path, f"callables differ on sample grid: {e}")
        return None
    if hasattr(a, "__dict__") and hasattr(b, "__dict__") and not isinstance(a, type):
        # Plain objects (e.g. ExternalState): same type, then compare attributes.
        if type(a) is not type(b):
            _fail(path, f"type differs: {type(a).__name__} vs {type(b).__name__}")
        return _cmp(vars(a), vars(b), f"{path}.__dict__")
    # Cross-type numerics (int vs float, numpy vs python scalar) of equal value are
    # accepted deliberately: DB round-trips legitimately change the scalar type;
    # array dtypes (where parity matters) are still compared strictly above.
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
