"""I2 capstone: the chassis-free parameter DB drives a simulation bit-identical
to the legacy chassis-fallback path.

I2 removed ``chassis.pkl``. The runtime now reads the two live-object parameters
the DB does not otherwise store — ``unique_names`` and ``dry_mass_inc_dict`` —
from the DB's ``__sim_data_extras__`` instead of from a pickled
``SimulationDataEcoli``. This proves that substitution is behavior-neutral: a
baseline simulation run from a chassis-free bundle (the new DB-extras path) is
byte-identical to the SAME bundle with the extras stripped and a ``chassis.pkl``
restored beside it (the legacy R1 fallback path, core._load_param_db_core).

Why this is the right capstone: core._load_param_db_core always reads the cached
configs from the DB (identical for both bundles — same DB); the ONLY thing the
chassis fallback supplies is unique_names / dry_mass_inc_dict, computed with the
exact expression materialize uses to fill the extras. So any divergence between
the two sim signatures would be a real behavior change introduced by dropping the
pickle — which is precisely what I2 must not do.

Independent of the de5147b goldens: it compares the two reconstruction paths to
each other, so it holds even while the pre-existing native<->golden divergence
(test_native_db_parity) is unresolved.

Local-only: skips (via ``legacy_cache_dir``) when VIVA_ECOLI_SIMDATA_CACHE is
unset, like the other real-bundle parity modules.
"""
import pickle
import shutil
from pathlib import Path

import duckdb
import pytest

from viva_ecoli_core.paramdb import schema
from viva_ecoli_core.paramdb.equivalence import live_loader
from viva_ecoli_core.paramdb.materialize import materialize_param_db
from viva_ecoli_core._compare.parity import (
    diff_signatures,
    load_golden,
    run_signature,
)

GOLD = Path(__file__).resolve().parents[1] / "goldens"
BASELINE = GOLD / "ecoli_baseline.signature.json"
BP = {"mode": "fast", "rnaseq_source": "reference", "rnaseq_cross_fill": True,
      "operons_on": True, "condition": None, "fixed_media": None, "seed": 0}

pytestmark = pytest.mark.filterwarnings("ignore:baking from a DIRTY tree")


@pytest.fixture(scope="module")
def reference_sim_data(legacy_cache_dir):
    return live_loader(str(legacy_cache_dir)).sim_data


def _materialize(reference_sim_data, legacy_cache_dir, out):
    db = materialize_param_db(reference_sim_data, out, build_params=BP)
    # The baseline parity run needs the golden's founder provenance; the native
    # parity module copies the legacy initial_state for the same reason.
    shutil.copy(str(Path(legacy_cache_dir) / "initial_state.json"),
                str(db / "initial_state.json"))
    return db


def test_chassis_free_sim_equals_legacy_chassis_fallback(
        reference_sim_data, legacy_cache_dir, tmp_path):
    _, meta = load_golden(BASELINE)
    seconds, chunk = meta["seconds"], meta["chunk"]

    # New path: a chassis-free bundle serves unique_names/dry_mass from the DB.
    free_db = _materialize(reference_sim_data, legacy_cache_dir, tmp_path / "free")
    assert not (free_db / "chassis.pkl").exists()
    sig_free = run_signature(
        "ecoli_baseline", seconds, chunk, cache_dir=str(free_db))

    # Legacy path: the SAME bundle with __sim_data_extras__ stripped and a
    # chassis.pkl restored -> core._load_param_db_core falls back to the pickled
    # object for unique_names/dry_mass (the R1 back-compat branch).
    legacy_db = _materialize(
        reference_sim_data, legacy_cache_dir, tmp_path / "legacy")
    with open(legacy_db / "chassis.pkl", "wb") as fh:
        pickle.dump(reference_sim_data, fh, protocol=pickle.HIGHEST_PROTOCOL)
    con = duckdb.connect(str(legacy_db / schema.DB_FILENAME))
    con.execute("DELETE FROM params WHERE config_name = ?",
                [schema.SIM_DATA_EXTRAS_NAME])
    con.close()
    sig_legacy = run_signature(
        "ecoli_baseline", seconds, chunk, cache_dir=str(legacy_db))

    diffs = diff_signatures(sig_free, sig_legacy)
    assert not diffs, (
        "the chassis-free DB-extras path diverges from the legacy chassis "
        "fallback path — dropping the pickle changed simulation behavior:\n"
        + "\n".join(diffs))
