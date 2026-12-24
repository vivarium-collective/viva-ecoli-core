"""Capture harness for the elongation data-only differential oracle (Task 1).

``capture_calculator`` wraps one calculator on a live ``SteadyStatePolypeptideElongation``
instance and records ``(inputs, outputs)`` of its FIRST call as plain numpy arrays.
``capture_all_seven`` does a real single-cell baseline build in an amino-acid-rich
medium and runs one step so the calculators fire with non-zero import/export.

How each oracle is produced (nothing is hand-written; every number is a value the ORIGINAL
calculator received/returned during a real build + one tick):

* Build A (AA-rich): ``build_composite("ecoli_baseline", media="minimal_plus_amino_acids")``
  (mechanistic AA transport is hardcoded on),
  ppGpp regulation always on (no switch). Run ONE step. First call of
  ``elong_rate_by_ppgpp``, ``make_elongation_rates``, ``get_pathway_enzyme_counts_per_aa``,
  ``amino_acid_synthesis``, ``amino_acid_import``, ``amino_acid_export`` is recorded (these
  fire from ``calculate_request`` -> ``_amino_acid_supply``). ``aa_in_media`` is all-True
  here because the medium really contains amino acids, so import/export are non-zero.
* [RETIRED in Task 2 -- the else-path and ``aa_supply_scaling`` were deleted; the committed
  fixture remains but is not re-captured] Build B (``aa_supply_scaling`` only): the shipped baseline config runs with
  ``aa_supply_in_charging=True`` AND ``mechanistic_translation_supply=True``, which never
  reaches the ``aa_supply_scaling`` else-branch (``_select_aa_supply``) nor the supply
  closure's scaling branch. To observe the ORIGINAL calculator we rebuild the SAME AA-rich
  composite with those two flags overridden to False (config_overrides) and record the
  first ``aa_supply_scaling`` call. Its inputs are the real model state of that tick.
"""
from __future__ import annotations

import copy
import hashlib
import json
import os
import warnings
from pathlib import Path

import numpy as np
import pytest

ORACLE_DIR = Path(__file__).parent / "oracle"
SIMDATA_CACHE_ENV = "VIVA_ECOLI_SIMDATA_CACHE"
PROC = "ecoli-polypeptide-elongation"
MEDIA = "minimal_plus_amino_acids"

CALCULATORS = [
    "aa_supply_scaling",
    "amino_acid_synthesis",
    "amino_acid_import",
    "amino_acid_export",
    "get_pathway_enzyme_counts_per_aa",
    "make_elongation_rates",
    "elong_rate_by_ppgpp",
]

# Extracted to pure library functions in Task 3: no longer process attributes, so they are
# not live-recaptured; their committed oracle is verified by test_extract_function_refs.py.
# Task 4 extracted the AA synthesis/import/export trio likewise (test_extract_aa_supply_trio.py).
PURE_FUNCTION_REFS = ("make_elongation_rates", "elong_rate_by_ppgpp",
                      "get_pathway_enzyme_counts_per_aa",
                      "amino_acid_synthesis", "amino_acid_import", "amino_acid_export")

# Positional argument names (for the oracle keys) and output names, per calculator.
_SIGNATURES = {
    "aa_supply_scaling": (["aa_conc_molar", "aa_in_media"], ["scaling"]),
    "amino_acid_synthesis": (
        ["counts_per_aa_fwd", "counts_per_aa_rev", "aa_conc_molar"],
        ["synthesis", "forward_fraction", "loss_fraction"],
    ),
    "amino_acid_import": (
        ["aa_in_media", "dry_mass", "aa_conc_molar", "importer_counts", "mechanistic_uptake"],
        ["import_rates"],
    ),
    "amino_acid_export": (
        ["exporter_counts", "aa_conc_molar", "mechanistic_uptake"],
        ["export_rates"],
    ),
    "get_pathway_enzyme_counts_per_aa": (
        ["enzyme_counts"], ["counts_per_aa_fwd", "counts_per_aa_rev"]),
    "make_elongation_rates": (
        ["random_state", "base", "time_step", "variable_elongation"], ["rates"]),
    "elong_rate_by_ppgpp": (["ppgpp_conc", "base_rate"], ["rate"]),
}

# calculator -> the Metabolism-instance attributes / config fields it reads (the DB fields
# Tasks 3-5 must surface). "reads" are the numeric fields; "state_args" are per-tick args.
CALCULATOR_INPUTS = {
    "aa_supply_scaling": {
        "source": "Metabolism.aa_supply_scaling (bound method)",
        "reads": ["fraction_supply_rate", "fraction_import_rate", "KI_aa_synthesis", "KM_aa_export"],
        "state_args": ["aa_conc (mol/L magnitude = charging_params['unit_conversion'] * uM conc)",
                       "aa_in_media (bool[21])"],
        "formula": "fraction_supply_rate + aa_in_media*fraction_import_rate "
                   "+ 1/(1+c/KI_aa_synthesis) - c/(KM_aa_export+c)",
    },
    "amino_acid_synthesis": {
        "source": "Metabolism.amino_acid_synthesis (bound method) -> amino_acid_synthesis_jit",
        "reads": ["aa_upstream_kms", "aa_kis", "aa_reverse_kms", "aa_degradation_kms",
                  "aa_forward_stoich", "aa_kcats_fwd", "aa_reverse_stoich", "aa_kcats_rev"],
        "state_args": ["counts_per_aa_fwd", "counts_per_aa_rev", "aa_conc (mol/L magnitude)"],
        "unit_note": "wrapper strips Unum aa_conc via asNumber(METABOLITE_CONCENTRATION_UNITS = mol/L)",
    },
    "amino_acid_import": {
        "source": "Metabolism.amino_acid_import (bound method) -> amino_acid_import_jit",
        "reads": ["aa_import_kis", "aa_to_importers_matrix", "import_kcats_per_aa",
                  "max_specific_import_rates"],
        "state_args": ["aa_in_media", "dry_mass (Unum; wrapper does asNumber(DRY_MASS_UNITS = fg))",
                       "aa_conc (mol/L magnitude)", "importer_counts", "mechanistic_uptake"],
        "unit_note": "dry_mass reaches the wrapper as Unum (pint_to_unum of the fg pint Quantity)",
    },
    "amino_acid_export": {
        "source": "Metabolism.amino_acid_export (bound method) -> amino_acid_export_jit",
        "reads": ["aa_to_exporters_matrix", "export_kcats_per_aa", "aa_export_kms"],
        "state_args": ["exporter_counts", "aa_conc (mol/L magnitude)", "mechanistic_uptake"],
    },
    "get_pathway_enzyme_counts_per_aa": {
        "source": "_function metabolism.get_pathway_enzyme_counts_per_aa "
                  "(config _data already plain)",
        "reads": ["enzyme_to_amino_acid_fwd", "enzyme_to_amino_acid_rev"],
        "state_args": ["enzyme_counts"],
        "formula": "(enzyme_counts @ fwd, enzyme_counts @ rev)",
    },
    "make_elongation_rates": {
        "source": "_function translation.make_elongation_rates (config _data already plain)",
        "reads": ["n_monomers", "ribosomal_protein_indexes", "max_elongation_rate"],
        "state_args": ["random_state (np.random.RandomState)", "base (aa/s)", "time_step",
                       "variable_elongation"],
        "unit_note": "random state captured as pre-call get_state(); output is stochastically rounded",
    },
    "elong_rate_by_ppgpp": {
        "source": "_function growth_rate.get_ribosome_elongation_rate_by_ppgpp "
                  "(config _data already plain)",
        "reads": ["fit_vmax", "KI", "H", "charging_fraction_of_max_elong_rate",
                  "ppgpp_units_str ('umol/L')", "rate_units_str ('aa/s')"],
        "state_args": ["ppgpp_conc (pint Quantity, mol/L)", "base_rate (aa/s, int)"],
        "unit_note": "wrapper takes/returns pint Quantities; oracle stores magnitude + unit string",
    },
}


# ------------------------------------------------------------------ serialisation
def _to_arrays(prefix: str, obj, out: dict) -> None:
    """Flatten one calculator input/output into plain numpy entries of ``out``."""
    if isinstance(obj, np.random.RandomState):
        key, pos, has_gauss, cached = obj.get_state()[1:]
        out[f"{prefix}__mt_key"] = np.array(key)
        out[f"{prefix}__mt_pos"] = np.array(pos)
        out[f"{prefix}__mt_has_gauss"] = np.array(has_gauss)
        out[f"{prefix}__mt_cached_gaussian"] = np.array(cached)
        return
    if type(obj).__name__ == "Unum":  # legacy unit class
        from viva_ecoli_core.processes.parca.wholecell.utils import units as u

        unit = u.getUnit(obj)
        out[prefix] = np.array(float(obj.asNumber(unit)))
        out[f"{prefix}__unit"] = np.array(str(unit))
        return
    if hasattr(obj, "magnitude") and hasattr(obj, "units"):  # pint Quantity
        out[prefix] = np.array(np.asarray(obj.magnitude), copy=True)
        out[f"{prefix}__unit"] = np.array(str(obj.units))
        return
    out[prefix] = np.array(copy.deepcopy(obj))


class _Recorder:
    def __init__(self, name):
        self.name = name
        self.data: dict | None = None  # first call only

    def wrap(self, fn):
        arg_names, out_names = _SIGNATURES[self.name]

        def wrapper(*args, **kwargs):
            first = self.data is None
            snap = {}
            if first:  # snapshot inputs BEFORE the call (RandomState advances)
                for n, a in zip(arg_names, args):
                    _to_arrays(f"in__{n}", a, snap)
                for n, a in kwargs.items():
                    _to_arrays(f"in__{n}", a, snap)
            result = fn(*args, **kwargs)
            if first:
                outs = result if isinstance(result, tuple) else (result,)
                for n, r in zip(out_names, outs):
                    _to_arrays(f"out__{n}", r, snap)
                self.data = snap
            return result

        return wrapper


def capture_calculator(rec: dict, name: str, fn):
    """Return ``fn`` wrapped to record its first call's (inputs, outputs) into ``rec[name]``."""
    r = _Recorder(name)
    rec[name] = r
    return r.wrap(fn)


# ------------------------------------------------------------------ build + run
def _bundle_dir() -> Path | None:
    raw = os.environ.get(SIMDATA_CACHE_ENV)
    p = Path(raw) if raw else None
    return p if p and (p / "simData.cPickle").exists() else None


def build_aa_rich_elongation(cache_dir, extra_overrides=None):
    """Single-cell baseline in AA-rich media; returns ``(composite, elongation_process)``."""
    os.environ.setdefault("VIVA_ECOLI_CORE_SKIP_CACHE_VERIFY", "1")  # legacy bundle seam
    from viva_ecoli_core import build_composite

    # mechanistic AA transport is hardcoded ON in the process (no config key), so the
    # AA-rich regime needs no override here.
    overrides: dict = {}
    overrides.update(extra_overrides or {})
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        comp = build_composite(
            "ecoli_baseline", cache_dir=str(cache_dir), media=MEDIA,
            config_overrides=overrides, emitter="null",
        )
    proc = comp.state["agents"]["0"][f"{PROC}_requester"]["instance"].parameters["process"]
    return comp, proc


def _run_capture(cache_dir, names, extra_overrides=None, steps=1):
    comp, proc = build_aa_rich_elongation(cache_dir, extra_overrides)
    rec: dict = {}
    for n in names:
        setattr(proc, n, capture_calculator(rec, n, getattr(proc, n)))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        comp.run(steps)
    missing = [n for n in names if rec[n].data is None]
    assert not missing, f"calculators never fired: {missing}"
    return {n: rec[n].data for n in names}, proc


def capture_all_seven(cache_dir) -> dict:
    """Live capture of the six calculators the baseline still has.

    ``aa_supply_scaling`` was deleted from the process in Task 2 (dead in the shipped
    baseline); its committed fixture is the retired original and is no longer re-captured.
    """
    six = [n for n in CALCULATORS if n != "aa_supply_scaling" and n not in PURE_FUNCTION_REFS]
    cap, proc = _run_capture(cache_dir, six)
    assert not hasattr(proc, "ppgpp_regulation")
    return cap


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 22), b""):
            h.update(chunk)
    return h.hexdigest()


def write_oracle(captured: dict, cache_dir) -> None:
    ORACLE_DIR.mkdir(exist_ok=True)
    meta = {
        "regime": "AA-rich single-cell baseline, first call, 1 step",
        "media": MEDIA,
        "mechanistic_aa_transport": True,
        "ppgpp_regulation": True,  # baseline fact recorded in oracle meta (no longer a process switch)
        "simData_cPickle_sha256": _sha256(Path(cache_dir) / "simData.cPickle"),
        "note": ("aa_supply_scaling captured with aa_supply_in_charging=False and "
                 "mechanistic_translation_supply=False (the shipped baseline never reaches it)"),
    }
    for name, data in captured.items():
        m = dict(meta, calculator=name, reads=CALCULATOR_INPUTS[name]["reads"])
        np.savez(ORACLE_DIR / f"{name}.npz", meta_json=np.array(json.dumps(m)), **data)


def load_oracle(name: str) -> dict:
    with np.load(ORACLE_DIR / f"{name}.npz", allow_pickle=False) as z:
        return {k: z[k] for k in z.files}


@pytest.fixture(scope="session")
def aa_rich_bundle():
    p = _bundle_dir()
    if p is None:
        pytest.skip(f"no ParCa bundle: set {SIMDATA_CACHE_ENV} to a dir containing simData.cPickle")
    return p
