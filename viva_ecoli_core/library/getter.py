"""Pure, data-fed molecular-mass lookup.

Lifted verbatim from the ``getter.get_masses`` function-registry factory; the closure data is now an
explicit plain ``data`` dict (the config block).
"""
import re

import numpy as np

from viva_ecoli_core.types.quantity import ureg as _pint_units

_compartment_tag = re.compile(r'\[.*\]')


def get_masses(data, mol_ids):
    """Molecular masses (g/mol, pint) for ``mol_ids``.

    ``data``: ``all_total_masses`` (id -> float), ``mass_units_value`` (float).
    """
    units = _pint_units
    all_total_masses = data["all_total_masses"]
    _mass_units = data["mass_units_value"] * units.g / units.mol

    masses = [
        all_total_masses[_compartment_tag.sub("", mol_id)]
        for mol_id in mol_ids
    ]
    return _mass_units * np.array(masses)
