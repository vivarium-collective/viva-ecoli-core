"""Pure, data-fed biomass-concentration calculator.

Lifted verbatim from the ``mass.get_biomass_as_concentrations`` function-registry factory; the closure
data is the explicit plain ``data`` dict produced by ``build_biomass_concentrations_data``.
"""
import numpy as np

from viva_ecoli_core.library.function_registry import (
    _BIOMASS_FRACTION_LISTS,
    _BIOMASS_MASS_FRACTION_FITS,
    _data_to_tck,
)


def get_biomass_as_concentrations(data, doubling_time, rp_ratio=None):
    """Biomass metabolite concentrations from doubling time (+ rp_ratio).

    Rebuilds a data-only ``Mass`` shim from ``data`` and runs the canonical
    ``Mass.getBiomassAsConcentrations`` on it.
    """
    from viva_ecoli_core.processes.parca.reconstruction.ecoli.dataclasses.growth_rate_dependent_parameters import (
        Mass,
    )
    from viva_ecoli_core.processes.parca.wholecell.utils import units as _u

    shim = Mass.__new__(Mass)
    shim._dryMassParams = list(data["dry_mass_params"])
    shim._cellDensity = (_u.g / _u.L) * data["cell_density_g_per_L"]
    shim.avg_cell_to_initial_cell_conversion_factor = data[
        "avg_cell_to_initial_cell_conversion_factor"
    ]
    shim.cell_dry_mass_fraction = data["cell_dry_mass_fraction"]
    shim.cell_water_mass_fraction = data["cell_water_mass_fraction"]
    shim._c_period = _u.s * data["c_period_s"]
    shim._d_period = _u.s * data["d_period_s"]
    shim.chromosome_sequence_mass = _u.g * data["chromosome_sequence_mass_g"]
    shim._doubling_time_vector = _u.min * np.asarray(
        data["doubling_time_vector_min"], dtype=float
    )
    shim._metTargetIds = list(data["met_target_ids"])
    shim._mws = {k: (_u.g / _u.mol) * v for k, v in data["mws_g_per_mol"].items()}
    for name, attr in _BIOMASS_FRACTION_LISTS:
        setattr(shim, attr, data[f"{name}_fractions"])
    for name in _BIOMASS_MASS_FRACTION_FITS:
        dt_data, rp_data = data[f"{name}_fit"]
        setattr(
            shim,
            f"_{name}MassFractionParams",
            (_data_to_tck(dt_data), _data_to_tck(rp_data)),
        )

    return shim.getBiomassAsConcentrations(doubling_time, rp_ratio=rp_ratio)
