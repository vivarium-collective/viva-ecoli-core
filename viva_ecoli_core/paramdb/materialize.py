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

    configs = {n: loader.get_config_by_name(n) for n in all_cached_config_names()}
    write_param_db(configs, out)

    chassis = out / CHASSIS_FILENAME
    with open(chassis, "wb") as fh:
        pickle.dump(sim_data_obj, fh, protocol=pickle.HIGHEST_PROTOCOL)

    meta = chassis_provenance(chassis, build=bp)
    meta["configs"] = sorted(configs)
    tmp = out / (META_FILENAME + ".tmp")
    with open(tmp, "w", encoding="utf-8") as fh:
        json.dump(meta, fh, indent=2, default=str)
    os.replace(tmp, out / META_FILENAME)
    return out
