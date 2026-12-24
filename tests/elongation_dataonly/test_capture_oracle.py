"""Task 1 -- differential-test ORACLE for the seven polypeptide-elongation calculators.

Captures the input -> output behaviour of the ORIGINAL calculators (before they are
extracted into process-owned pure kernels) in an amino-acid-RICH regime where
``amino_acid_import`` / ``amino_acid_export`` are non-zero. Later tasks load
``oracle/<name>.npz`` and assert their extracted kernels reproduce it.

Two tests:

* ``test_committed_oracle_is_complete_and_nonzero`` -- needs no ParCa bundle; checks
  the COMMITTED fixtures (all seven present, import/export genuinely non-zero).
* ``test_oracle_captures_all_seven_in_aa_rich_regime`` -- needs the ParCa bundle
  (``VIVA_ECOLI_SIMDATA_CACHE``); does a real build + one step, captures all seven
  calculators live, writes the fixtures if absent (or ``ELONGATION_ORACLE_REGEN=1``)
  and asserts the live capture reproduces the committed fixtures.
"""
import numpy as np
import pytest

from .conftest import (
    CALCULATOR_INPUTS,
    CALCULATORS,
    ORACLE_DIR,
    capture_all_seven,
    PURE_FUNCTION_REFS,
    load_oracle,
    write_oracle,
)


def test_calculator_inputs_documents_all_seven():
    assert set(CALCULATOR_INPUTS) == set(CALCULATORS)
    for name, spec in CALCULATOR_INPUTS.items():
        assert spec["reads"], name


def test_committed_oracle_is_complete_and_nonzero():
    for name in CALCULATORS:
        assert (ORACLE_DIR / f"{name}.npz").exists(), f"missing oracle fixture {name}.npz"
    imp = load_oracle("amino_acid_import")
    exp = load_oracle("amino_acid_export")
    assert imp["in__aa_in_media"].any(), "regime is not AA-rich"
    assert np.abs(imp["out__import_rates"]).sum() > 0
    assert np.abs(exp["out__export_rates"]).sum() > 0
    assert bool(exp["in__mechanistic_uptake"]) is True
    for name in CALCULATORS:
        o = load_oracle(name)
        outs = [v for k, v in o.items() if k.startswith("out__")]
        assert outs and any(np.abs(np.asarray(v, dtype=float)).sum() > 0 for v in outs), name


def test_oracle_captures_all_seven_in_aa_rich_regime(aa_rich_bundle, tmp_path, monkeypatch):
    import os

    captured = capture_all_seven(aa_rich_bundle)
    live_names = [n for n in CALCULATORS
                  if n != "aa_supply_scaling" and n not in PURE_FUNCTION_REFS]  # retired T2 / pure T3
    assert set(captured) == set(live_names)
    regen = os.environ.get("ELONGATION_ORACLE_REGEN") == "1"
    missing = [n for n in live_names if not (ORACLE_DIR / f"{n}.npz").exists()]
    if regen or missing:
        write_oracle(captured, aa_rich_bundle)
    # live capture must reproduce the committed fixtures (determinism check)
    for name in live_names:
        committed = load_oracle(name)
        live = captured[name]
        assert set(live) == {k for k in committed if k != "meta_json"}, name
        for k, v in live.items():
            v = np.asarray(v)
            if v.dtype.kind in "US":  # unit strings
                assert str(committed[k]) == str(v), f"{name}.{k}"
            else:
                np.testing.assert_allclose(
                    np.asarray(committed[k], dtype=float), v.astype(float),
                    rtol=1e-12, atol=0, err_msg=f"{name}.{k}",
                )
