"""Data-only gate for ``ecoli-polypeptide-initiation``: both calculators are pure library functions."""
from __future__ import annotations

import numpy as np

from viva_ecoli_core.core import _strip_legacy_function_refs
from viva_ecoli_core.library.sim_data import LoadSimData
from viva_ecoli_core.paramdb.equivalence import live_loader

CFG = "ecoli-polypeptide-initiation"
KEYS = ("make_elongation_rates", "rna_id_to_cistron_indexes")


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
    assert not bad, "polypeptide-initiation config is not data-only:\n" + "\n".join(bad)


def test_built_config_zero_callable(legacy_cache_dir):
    sd = live_loader(str(legacy_cache_dir)).sim_data
    cfg = LoadSimData(sim_data=sd, seed=0).get_config_by_name(CFG)
    _assert_no_callables(cfg)
    assert {"n_monomers", "ribosomal_protein_indexes", "max_elongation_rate"} <= set(cfg[KEYS[0]])
    assert "mapping" in cfg[KEYS[1]]


def test_pure_cistron_lookup():
    from viva_ecoli_core.library.transcription import rna_id_to_cistron_indexes

    r = rna_id_to_cistron_indexes({"mapping": {"a": [1, 3]}}, "a")
    assert isinstance(r, np.ndarray) and r.tolist() == [1, 3]


def test_legacy_strip_unwraps_function_refs_only():
    cfg = {
        "make_elongation_rates": {"_function": "translation.make_elongation_rates",
                                  "_data": {"n_monomers": 3}},
        "rna_id_to_cistron_indexes": {"_function": "x", "_data": {"mapping": {}}},
        "other": {"_function": "keep"},
        "keep": 1,
    }
    _strip_legacy_function_refs(cfg, KEYS)
    assert cfg["make_elongation_rates"] == {"n_monomers": 3}
    assert cfg["rna_id_to_cistron_indexes"] == {"mapping": {}}
    assert cfg["other"] == {"_function": "keep"} and cfg["keep"] == 1
    _strip_legacy_function_refs(cfg, KEYS)  # idempotent
    _strip_legacy_function_refs(None, KEYS)  # absent config tolerated
