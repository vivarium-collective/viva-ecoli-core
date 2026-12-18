"""Task-7 FINALE parity gate: a simulation driven by the NATIVE parameter DB
reproduces the Phase-1 golden signatures bit-for-bit.

This is the culminating correctness proof for Phase 2. Everything the online sim
consumes — the cached configs (Metabolism + bound methods, ExternalState,
UnitStructArray, ConcentrationUpdates/Media, structured arrays) — is reconstructed
from the DuckDB parameter DB (+ the ``chassis.pkl`` exported beside it for the
few live-object parameters the DB does not store), then run and compared EXACTLY
to the goldens captured against the reference engine at commit de5147b.

The reference ``SimulationDataEcoli`` comes from the legacy bundle
(``VIVA_ECOLI_SIMDATA_CACHE``) — this is NOT a fit. It is materialized into a
native DB dir under a tmp path and the composites are built from THAT dir.

Local-only: the whole module skips (via ``legacy_cache_dir``) when the bundle is
unset, so this never becomes a blocking CI job (deferred to Phase 3).
"""
from pathlib import Path

import pytest

from viva_ecoli_core.library.sim_data import LoadSimData
from viva_ecoli_core.paramdb.equivalence import (
    all_cached_config_names,
    assert_configs_equal,
    live_loader,
)
from viva_ecoli_core.paramdb.materialize import materialize_param_db

from viva_ecoli_core._compare.parity import (
    diff_signatures,
    load_golden,
    run_signature,
)

GOLD = Path(__file__).resolve().parents[1] / "goldens"
BASELINE = GOLD / "ecoli_baseline.signature.json"
COLONY = GOLD / "ecoli_colony.signature.json"

# Same build params the materialize round-trip test uses; wild-type, seed 0.
BP = {"mode": "fast", "rnaseq_source": "reference", "rnaseq_cross_fill": True,
      "operons_on": True, "condition": None, "fixed_media": None, "seed": 0}

pytestmark = pytest.mark.filterwarnings("ignore:baking from a DIRTY tree")


@pytest.fixture(scope="module")
def reference_sim_data(legacy_cache_dir):
    """The reference SimulationDataEcoli from the legacy bundle (NOT a fit)."""
    return live_loader(str(legacy_cache_dir)).sim_data


@pytest.fixture(scope="module")
def native_db_dir(reference_sim_data, legacy_cache_dir, tmp_path_factory):
    """Materialize a native parameter DB (+ chassis.pkl + initial_state.json)
    from the reference object into a tmp dir — the thing under test.

    THE GATE ISOLATES CONFIG RECONSTRUCTION. The golden was captured against the
    legacy reference bundle, whose stored founder (``initial_state.json``) is a
    frozen Nov-2026 artifact. ``generate_initial_state()`` under current code
    draws a DIFFERENT (but internally consistent) founder, so a gate run from the
    regenerated founder diverges ~0.2% for a reason UNRELATED to what Phase 2
    changed — the parameter DB. To test the DB reconstruction (Metabolism +
    bound methods, ExternalState, UnitStructArray, ConcentrationUpdates/Media,
    structured arrays) against the golden, we hold the founder fixed to the SAME
    one the golden (and the live parity gate) used, by copying the reference
    bundle's ``initial_state.json`` over the materialized one. Any residual diff
    is then PURELY a config-reconstruction divergence — which must be zero.
    (Founder-regeneration parity vs. a freshly-fit chassis is a Phase-3 concern;
    the materialize step still writes a self-contained regenerated founder for a
    real production build — see ``materialize_param_db``.)
    """
    import shutil

    out = tmp_path_factory.mktemp("native_db")
    db = materialize_param_db(reference_sim_data, out, build_params=BP)
    # Prereq wiring must have produced all three the composite build needs.
    assert (db / "parameters.duckdb").exists()
    assert (db / "chassis.pkl").exists()
    assert (db / "initial_state.json").exists()  # regenerated (production path)
    # Hold the founder to the golden's provenance (see docstring).
    shutil.copy(str(legacy_cache_dir / "initial_state.json"),
                str(db / "initial_state.json"))
    return db


def _meta(path):
    _, m = load_golden(path)
    return m["seconds"], m["chunk"]


def test_parity_on_native_db_baseline(native_db_dir):
    """ecoli_baseline built+run from the NATIVE DB == Phase-1 golden (de5147b)."""
    golden, _ = load_golden(BASELINE)
    seconds, chunk = _meta(BASELINE)
    sig = run_signature("ecoli_baseline", seconds, chunk, cache_dir=str(native_db_dir))
    diffs = diff_signatures(golden, sig)
    assert not diffs, (
        "native-DB baseline signatures diverge from the de5147b golden — do NOT "
        "re-baseline; this is a DB-reconstruction regression:\n" + "\n".join(diffs))


def test_parity_on_native_db_colony(native_db_dir, monkeypatch):
    """ecoli_colony built+run from the NATIVE DB == Phase-1 golden (de5147b)."""
    # The colony document names its cache dir; trust it (test-scoped), as the
    # legacy colony parity test does.
    monkeypatch.setenv("VIVA_ECOLI_CORE_TRUST_DOCUMENT_FILES", "1")
    golden, _ = load_golden(COLONY)
    seconds, chunk = _meta(COLONY)
    sig = run_signature("ecoli_colony", seconds, chunk, cache_dir=str(native_db_dir))
    diffs = diff_signatures(golden, sig)
    assert not diffs, (
        "native-DB colony signatures diverge from the de5147b golden — do NOT "
        "re-baseline; this is a DB-reconstruction regression:\n" + "\n".join(diffs))


def test_non_unit_time_step_substitution_from_db(native_db_dir, reference_sim_data):
    """Task-2 ``_apply_time_step`` is EXERCISED, not just present.

    Read a cached config that embeds a ``time_step`` key from the native DB at a
    NON-1 time_step and assert (a) the substitution actually flipped the stored
    1 -> N, and (b) the whole DB-served config equals the live getter at that
    same non-1 time_step. Without this the Task-2 substitution is unverified.
    """
    db = LoadSimData.from_param_db(
        str(native_db_dir), raw_sim_data_path=str(native_db_dir / "chassis.pkl"))
    live = LoadSimData(sim_data=reference_sim_data, seed=0)

    N = 3
    assert N != 1
    exercised = []
    for name in all_cached_config_names():
        cfg1 = db.get_config_by_name(name, time_step=1)
        if not (isinstance(cfg1, dict) and cfg1.get("time_step") == 1):
            continue  # this config does not carry a time_step knob
        cfgN = db.get_config_by_name(name, time_step=N)
        assert cfgN["time_step"] == N, (
            f"{name}: DB time_step not substituted (got {cfgN['time_step']!r})")
        # And it must equal the live getter driven at the same non-1 step.
        assert_configs_equal(
            live.get_config_by_name(name, time_step=N), cfgN, name=f"{name}@ts{N}")
        exercised.append(name)

    assert exercised, "no cached config exposed a time_step key to exercise"
