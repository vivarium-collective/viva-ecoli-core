"""Materialize the parameter DB from a fitted ``SimulationDataEcoli``.

Fit-time forward path (replaces the dill/cPickle bundle dump for new fits): run
the cached getters against the live fitted object, write the DB (Task 2 writer),
export the raw chassis (``chassis.pkl``, pickled under native ``viva_ecoli_core``
module paths, for the live-object consumers) and a ``meta.json`` provenance
record. Layout::

    <out_dir>/{parameters.duckdb, arrays/, chassis.pkl, meta.json}
"""
from __future__ import annotations

import json
import os
import pickle
from pathlib import Path

CHASSIS_FILENAME = "chassis.pkl"
META_FILENAME = "meta.json"


def materialize_param_db(sim_data_obj, out_dir, *, build_params: dict) -> Path:
    """Write DB + raw chassis + meta for ``sim_data_obj`` into ``out_dir``."""
    from viva_ecoli_core.library.run_provenance import chassis_provenance
    from viva_ecoli_core.library.sim_data import LoadSimData
    from viva_ecoli_core.paramdb.equivalence import all_cached_config_names
    from viva_ecoli_core.paramdb.writer import write_param_db

    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    bp = dict(build_params or {})

    kwargs = {"sim_data": sim_data_obj, "seed": int(bp.get("seed") or 0)}
    if bp.get("condition") is not None:
        kwargs["condition"] = bp["condition"]
    if bp.get("fixed_media") is not None:
        kwargs["fixed_media"] = bp["fixed_media"]
    loader = LoadSimData(**kwargs)

    # ``initial_state.json``: generated here, before the config getters run, so
    # it mirrors the live build-cache path (``core._write_sim_input_bundle``
    # calls ``generate_initial_state()`` first, then the getters) bit-for-bit.
    # The composite build reads it back off the bundle (``ecoli_baseline.py``);
    # the DB stores fitted parameters, not the drawn founder state.
    from viva_ecoli_core.cache import save_initial_state

    initial_state = loader.generate_initial_state()
    save_initial_state(initial_state, str(out / "initial_state.json"))

    configs = {n: loader.get_config_by_name(n) for n in all_cached_config_names()}
    extras = {
        "unique_names": list(
            sim_data_obj.internal_state.unique_molecule
            .unique_molecule_definitions.keys()),
        "dry_mass_inc_dict": getattr(
            sim_data_obj, "expectedDryMassIncreaseDict", {}),
    }
    write_param_db(configs, out, sim_data_extras=extras)

    chassis = out / CHASSIS_FILENAME
    with open(chassis, "wb") as fh:
        pickle.dump(sim_data_obj, fh, protocol=pickle.HIGHEST_PROTOCOL)

    from viva_ecoli_core.paramdb.base_fingerprint import neutralized_source_sha256

    meta = chassis_provenance(chassis, build=bp)
    meta["configs"] = sorted(configs)
    # Condition-invariant source hash: proves two conditions off the same fit
    # share a base, WITHOUT persisting the object. Computed from the transient
    # object here (the one place it is in hand); the chassis pickle itself goes
    # away in a later increment.
    meta["source_content_sha256"] = neutralized_source_sha256(sim_data_obj)
    tmp = out / (META_FILENAME + ".tmp")
    with open(tmp, "w", encoding="utf-8") as fh:
        json.dump(meta, fh, indent=2, default=str)
    os.replace(tmp, out / META_FILENAME)
    return out
