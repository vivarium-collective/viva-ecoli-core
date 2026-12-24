"""Pure, data-fed external-state (media / exchange) calculators.

Lifted verbatim from the ``external_state.get_import_constraints`` and
``external_state.exchange_data_from_media`` function-registry factories; the closure data is now an
explicit plain ``data`` dict (the config block).
"""
import numpy as np

from viva_ecoli_core.library.unit_bridge import unum_to_pint
from viva_ecoli_core.types.quantity import ureg as _pint_units


def get_import_constraints(data, unconstrained, constrained, constraint_units):
    """Import constraints from media composition.

    ``data``: ``all_external_exchange_molecules`` (list of molecule ids).
    """
    all_external_exchange_molecules = data["all_external_exchange_molecules"]
    unconstrained_molecules = [
        mol_id in unconstrained
        for mol_id in all_external_exchange_molecules
    ]
    constrained_molecules = [
        mol_id in constrained
        for mol_id in all_external_exchange_molecules
    ]
    target = unum_to_pint(constraint_units).units
    constraints = [
        unum_to_pint(constrained.get(mol_id, np.nan * constraint_units))
        .to(target).magnitude
        for mol_id in all_external_exchange_molecules
    ]
    return unconstrained_molecules, constrained_molecules, constraints


def exchange_data_from_concentrations(data, molecules):
    """Exchange data from a ``{env molecule: concentration}`` mapping.

    ``data``: ``env_to_exchange_map``, ``secretion_exchange_molecules``,
    ``import_constraint_threshold``, ``carbon_sources`` (``saved_media`` unused here).
    """
    units = _pint_units
    env_to_exchange_map = data["env_to_exchange_map"]
    import_constraint_threshold = data["import_constraint_threshold"]
    carbon_sources = data["carbon_sources"]
    secretion_set = set(data["secretion_exchange_molecules"])

    exchange_molecules = {
        env_to_exchange_map[mol]: conc for mol, conc in molecules.items()
    }
    importUnconstrainedExchangeMolecules = {
        mol_id for mol_id, conc in exchange_molecules.items()
        if conc >= import_constraint_threshold
    }
    externalExchangeMolecules = set(importUnconstrainedExchangeMolecules)
    importExchangeMolecules = set(importUnconstrainedExchangeMolecules)

    importConstrainedExchangeMolecules = {}
    oxygen_id = "OXYGEN-MOLECULE[p]"
    for cs_id in carbon_sources:
        if cs_id in importUnconstrainedExchangeMolecules:
            if oxygen_id in importUnconstrainedExchangeMolecules:
                importConstrainedExchangeMolecules[cs_id] = 20.0 * (
                    units.mmol / units.g / units.h)
            else:
                importConstrainedExchangeMolecules[cs_id] = 100.0 * (
                    units.mmol / units.g / units.h)
            importUnconstrainedExchangeMolecules.remove(cs_id)

    externalExchangeMolecules.update(secretion_set)
    return {
        "externalExchangeMolecules": externalExchangeMolecules,
        "importExchangeMolecules": importExchangeMolecules,
        "importConstrainedExchangeMolecules": importConstrainedExchangeMolecules,
        "importUnconstrainedExchangeMolecules": importUnconstrainedExchangeMolecules,
        "secretionExchangeMolecules": secretion_set,
    }


def exchange_data_from_media(data, media_label):
    """Exchange data for a saved-media label (``data["saved_media"][media_label]``)."""
    return exchange_data_from_concentrations(data, data["saved_media"][media_label])
