"""Loader for the Millard 2017 -> viva_ecoli_core FBA reaction map.

The YAML at ``viva_ecoli_core/data/millard_viva_ecoli_core_reaction_map.yaml`` maps each
Millard reaction id (SBML reaction NAME from
``millard2017_central_metabolism.xml``) onto one or more viva_ecoli_core FBA *base*
reaction ids, with a stoichiometric ``scale`` factor. Reactions with no clean
viva_ecoli_core counterpart live under ``millard_only`` and are excluded here.
"""

from __future__ import annotations

from pathlib import Path

import yaml


def load_reaction_map(path: str) -> dict[str, list[tuple[str, float]]]:
    """millard_rxn -> [(fba_rxn_id, scale), ...]. Excludes millard_only."""
    data = yaml.safe_load(Path(path).read_text())
    out: dict[str, list[tuple[str, float]]] = {}
    for millard_rxn, targets in (data.get("pins") or {}).items():
        pins = [(t["fba"], float(t.get("scale", 1.0))) for t in targets]
        if pins:
            out[millard_rxn] = pins
    return out
