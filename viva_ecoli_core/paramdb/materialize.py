"""Materialize the parameter DB from a fitted ``SimulationDataEcoli``.

Fit-time forward path (replaces the dill/cPickle bundle dump for new fits): run
the cached getters against the live fitted object and write the DB (Task 2
writer) plus a ``meta.json`` provenance record. No pickled object is persisted:
the DB (+ ``arrays/`` + ``__sim_data_extras__``) is the sole data authority, and
``meta.json`` carries a condition-invariant ``source_content_sha256`` computed
from the transient object so compaction can still prove base-sharing. Layout::

    <out_dir>/{parameters.duckdb, arrays/, meta.json}
"""
from __future__ import annotations

import json
import os
from pathlib import Path

from viva_ecoli_core.paramdb import schema

META_FILENAME = "meta.json"


def materialize_param_db(sim_data_obj, out_dir, *, build_params: dict,
                         perturbations: dict | None = None) -> Path:
    """Write DB + meta for ``sim_data_obj`` into ``out_dir`` (no pickled object).

    ``perturbations`` (``{transcription-unit id: total synthesis probability}``)
    are applied to the TRANSIENT fitted object before the config getters run —
    exactly as the legacy ``build_cache`` set ``sim_data.genetic_perturbations``
    before ``save_sim_input`` — so the perturbed ``ecoli-transcript-initiation``
    config and ``initial_state`` are baked into this DB with no raw-object
    re-pickle. An id the fit does not have raises ``ValueError``. The caller keys
    the perturbation into ``build_params`` so a perturbed DB is content-addressed
    distinctly from wild type.
    """
    from viva_ecoli_core.library.run_provenance import chassis_provenance
    from viva_ecoli_core.library.sim_data import LoadSimData
    from viva_ecoli_core.paramdb.equivalence import all_cached_config_names
    from viva_ecoli_core.paramdb.writer import write_param_db

    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    bp = dict(build_params or {})

    if perturbations:
        known = {str(i) for i in sim_data_obj.process.transcription.rna_data["id"]}
        unknown = sorted(set(perturbations) - known)
        if unknown:
            raise ValueError(
                f"perturbations name transcription units the ParCa fit does not "
                f"have: {unknown}")
        sim_data_obj.genetic_perturbations = dict(perturbations)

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

    from viva_ecoli_core.paramdb.base_fingerprint import neutralized_source_sha256

    # No pickled object is persisted. meta.json provenance now describes the DB
    # (the authoritative artifact); the condition-invariant source hash, computed
    # from the transient object before it is discarded, carries the base-sharing
    # guarantee the chassis byte-compare used to.
    meta = chassis_provenance(out / schema.DB_FILENAME, build=bp)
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
