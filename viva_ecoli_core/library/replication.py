"""Pure, data-fed chromosome-replication calculators.

Lifted verbatim from the ``mass.get_dna_critical_mass`` and ``replication.make_elongation_rates``
and ``replication.get_average_copy_number`` function-registry entries; the closure data is now an explicit plain ``data`` dict (the config block).
"""
import numpy as np

from viva_ecoli_core.library.random import stochasticRound
from viva_ecoli_core.library.unit_bridge import unum_to_pint
from viva_ecoli_core.types.quantity import ureg as _pint_units


def get_dna_critical_mass(data, doubling_time):
    """Critical initiation mass for DNA replication at ``doubling_time``.

    ``data``: ``dry_mass_params`` (slope, intercept for 1/dryMass vs tau),
    ``cell_dry_mass_fraction``, optional ``critical_mass_scale`` (default 1.0).
    """
    units = _pint_units
    NORMAL_CRITICAL_MASS = 975 * units.fg
    SLOW_GROWTH_FACTOR = 1.2

    dry_mass_params = np.asarray(data["dry_mass_params"])
    cell_dry_mass_fraction = data["cell_dry_mass_fraction"]
    critical_mass_scale = data.get("critical_mass_scale", 1.0)

    q = unum_to_pint(doubling_time)
    tau = q.to(units.min).magnitude if hasattr(q, "magnitude") else float(q)
    inverse_mass = dry_mass_params[0] * tau + dry_mass_params[1]
    if inverse_mass < 0:
        raise ValueError(f"Negative inverse mass at tau={tau}")
    avg_dry_mass = units.fg / inverse_mass
    mass = avg_dry_mass / cell_dry_mass_fraction
    capped = min(mass * SLOW_GROWTH_FACTOR, NORMAL_CRITICAL_MASS)
    return capped * critical_mass_scale


def make_elongation_rates(data, random, replisomes, base, time_step):
    """Replication fork elongation rates (``data`` unused: no closure data)."""
    return np.full(replisomes, stochasticRound(random, base * time_step),
                   dtype=np.int64)


def get_average_copy_number(data, tau, coords):
    """Gene copy number based on replication fork position.

    ``data``: ``replichore_lengths`` (forward, reverse), ``c_period_in_mins``, ``d_period_in_mins``.
    """
    replichore_lengths = np.asarray(data["replichore_lengths"])
    c_period_in_mins = data["c_period_in_mins"]
    d_period_in_mins = data["d_period_in_mins"]

    right_replichore_length = replichore_lengths[0]
    left_replichore_length = replichore_lengths[1]
    relative_pos = np.array(coords, float)
    relative_pos[coords > 0] = relative_pos[coords > 0] / right_replichore_length
    relative_pos[coords < 0] = -relative_pos[coords < 0] / left_replichore_length
    return 2 ** (
        ((1 - relative_pos) * c_period_in_mins + d_period_in_mins) / tau
    )
