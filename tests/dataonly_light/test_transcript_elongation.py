"""Data-only gate for ``ecoli-transcript-elongation``: both calculators are pure library functions.

``get_attenuation_stop_probabilities`` never fires in the baseline (trna_attenuation off), so
parity cannot validate it; ``test_attenuation_differential_oracle`` pins it against the original
registry factory on a committed fixture.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from viva_ecoli_core.core import _strip_legacy_function_refs
from viva_ecoli_core.library.sim_data import LoadSimData
from viva_ecoli_core.paramdb.equivalence import live_loader

CFG = "ecoli-transcript-elongation"
KEYS = ("make_elongation_rates", "get_attenuation_stop_probabilities")
FIXTURE = Path(__file__).parent / "fixtures" / "tx_elong_attenuation_oracle.json"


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
    assert not bad, "transcript-elongation config is not data-only:\n" + "\n".join(bad)


def test_built_config_zero_callable(legacy_cache_dir):
    sd = live_loader(str(legacy_cache_dir)).sim_data
    cfg = LoadSimData(sim_data=sd, seed=0).get_config_by_name(CFG)
    _assert_no_callables(cfg)
    assert {"n_TUs", "rRNA_indexes", "stable_RNA_elongation_rate"} <= set(cfg[KEYS[0]])
    assert {"aa_from_trna", "attenuation_k"} <= set(cfg[KEYS[1]])


def test_make_elongation_rates_pure():
    from viva_ecoli_core.library.transcription import make_elongation_rates

    data = {"n_TUs": 5, "rRNA_indexes": [0, 1], "stable_RNA_elongation_rate": 85}
    r = make_elongation_rates(data, np.random.RandomState(0), 50.0, 1, False)
    assert r.shape == (5,) and r.dtype == np.int64 and set(r.tolist()) == {50}
    r = make_elongation_rates(data, np.random.RandomState(0), 50.0, 1, True)
    assert r.tolist() == [85, 85, 50, 50, 50]


def test_attenuation_differential_oracle():
    from viva_ecoli_core.library.function_registry import get_function
    from viva_ecoli_core.library.transcription import get_attenuation_stop_probabilities
    from viva_ecoli_core.types.quantity import ureg

    fx = json.loads(FIXTURE.read_text())
    data = fx["data"]
    trna = [ureg.Quantity(x, ureg.umol / ureg.L) for x in fx["trna_conc_umol_per_L"]]
    orig = get_function("transcription.get_attenuation_stop_probabilities")(**data)(trna)
    new = get_attenuation_stop_probabilities(data, trna)
    np.testing.assert_array_equal(new, orig)
    np.testing.assert_array_equal(new, np.array(fx["expected"]))
    assert new.shape == (len(data["attenuation_k"][0]),)


def test_legacy_strip_unwraps_function_refs_only():
    cfg = {
        "make_elongation_rates": {"_function": "transcription.make_elongation_rates",
                                  "_data": {"n_TUs": 3}},
        "get_attenuation_stop_probabilities": {
            "_function": "transcription.get_attenuation_stop_probabilities",
            "_data": {"aa_from_trna": [[1]], "attenuation_k": []}},
        "other": {"_function": "keep"},
        "keep": 1,
    }
    _strip_legacy_function_refs(cfg, KEYS)
    assert cfg["make_elongation_rates"] == {"n_TUs": 3}
    assert cfg["get_attenuation_stop_probabilities"] == {"aa_from_trna": [[1]], "attenuation_k": []}
    assert cfg["other"] == {"_function": "keep"} and cfg["keep"] == 1
    _strip_legacy_function_refs(cfg, KEYS)  # idempotent
    _strip_legacy_function_refs(None, KEYS)  # absent config tolerated
