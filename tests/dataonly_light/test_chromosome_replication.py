"""Data-only gate for ``ecoli-chromosome-replication``: both calculators are pure library functions."""
from __future__ import annotations

import numpy as np

from viva_ecoli_core.core import _strip_legacy_function_refs
from viva_ecoli_core.library.sim_data import LoadSimData
from viva_ecoli_core.paramdb.equivalence import live_loader

CFG = "ecoli-chromosome-replication"
KEYS = ("get_dna_critical_mass", "make_elongation_rates")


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
    assert not bad, "chromosome-replication config is not data-only:\n" + "\n".join(bad)


def test_built_config_zero_callable(legacy_cache_dir):
    sd = live_loader(str(legacy_cache_dir)).sim_data
    cfg = LoadSimData(sim_data=sd, seed=0).get_config_by_name(CFG)
    _assert_no_callables(cfg)
    assert {"dry_mass_params", "cell_dry_mass_fraction"} <= set(cfg[KEYS[0]])
    assert cfg[KEYS[1]] == {}


def test_pure_functions():
    from viva_ecoli_core.library.replication import get_dna_critical_mass, make_elongation_rates

    r = make_elongation_rates({}, np.random.RandomState(0), 3, 750.0, 1)
    assert r.shape == (3,) and r.dtype == np.int64 and len(set(r.tolist())) == 1
    from viva_ecoli_core.types.quantity import ureg
    m = get_dna_critical_mass({"dry_mass_params": [0.001, 0.002], "cell_dry_mass_fraction": 0.3},
                              100 * ureg.min)
    assert m.to(ureg.fg).magnitude <= 975.0


def test_legacy_strip_unwraps_function_refs_only():
    cfg = {
        "get_dna_critical_mass": {"_function": "mass.get_dna_critical_mass",
                                  "_data": {"dry_mass_params": [1.0, 2.0]}},
        "make_elongation_rates": {"_function": "replication.make_elongation_rates"},
        "other": {"_function": "keep"},
        "keep": 1,
    }
    _strip_legacy_function_refs(cfg, KEYS)
    assert cfg["get_dna_critical_mass"] == {"dry_mass_params": [1.0, 2.0]}
    assert cfg["make_elongation_rates"] == {}
    assert cfg["other"] == {"_function": "keep"} and cfg["keep"] == 1
    _strip_legacy_function_refs(cfg, KEYS)  # idempotent
    _strip_legacy_function_refs(None, KEYS)  # absent config tolerated
