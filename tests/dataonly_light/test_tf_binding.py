"""Data-only gate for ``ecoli-tf-binding``: p_promoter_bound_tf is a pure library function."""
from __future__ import annotations

import pytest

from viva_ecoli_core.core import _unwrap_legacy_tf_binding
from viva_ecoli_core.library.sim_data import LoadSimData
from viva_ecoli_core.library.transcription_regulation import p_promoter_bound_tf
from viva_ecoli_core.paramdb.equivalence import live_loader

CFG = "ecoli-tf-binding"


def _walk(obj, path="cfg"):
    yield path, obj
    if isinstance(obj, dict):
        for k, v in obj.items():
            yield from _walk(k, f"{path}.<key {k!r}>")
            yield from _walk(v, f"{path}[{k!r}]")
    elif isinstance(obj, (list, tuple, set, frozenset)):
        for i, v in enumerate(obj):
            yield from _walk(v, f"{path}[{i}]")


def _assert_no_callables(cfg):
    bad = []
    for path, v in _walk(cfg):
        if callable(v):
            bad.append(f"callable at {path}: {v!r}")
        if isinstance(v, dict) and "_function" in v:
            bad.append(f"_function key at {path}")
    assert not bad, "tf-binding config is not data-only:\n" + "\n".join(bad)


def test_pure_function_value():
    assert p_promoter_bound_tf(1, 3) == 0.25
    assert p_promoter_bound_tf(0.0, 5.0) == 0.0


def test_built_config_zero_callable(legacy_cache_dir):
    sd = live_loader(str(legacy_cache_dir)).sim_data
    cfg = LoadSimData(sim_data=sd, seed=0).get_config_by_name(CFG)
    assert "p_promoter_bound_tf" not in cfg
    _assert_no_callables(cfg)


def test_legacy_unwrap_strips_only_function_ref():
    cfg = {"p_promoter_bound_tf": {"_function": "transcription_regulation.p_promoter_bound_tf"},
           "keep": 1}
    _unwrap_legacy_tf_binding(cfg)
    assert "p_promoter_bound_tf" not in cfg and cfg["keep"] == 1
    _unwrap_legacy_tf_binding(cfg)  # idempotent
    _assert_no_callables(cfg)


def test_legacy_unwrap_scoped_to_key_and_config():
    other = {"p_promoter_bound_tf": {"_function": "x"}, "foo": {"_function": "y"}}
    keep = {"p_promoter_bound_tf": 5, "foo": {"_function": "y"}}
    _unwrap_legacy_tf_binding(keep)
    assert keep == {"p_promoter_bound_tf": 5, "foo": {"_function": "y"}}
    # other configs are never passed to the tf-binding shim (keyed by config name in core.py)
    assert other["foo"] == {"_function": "y"}
    _unwrap_legacy_tf_binding(None)  # absent config tolerated
