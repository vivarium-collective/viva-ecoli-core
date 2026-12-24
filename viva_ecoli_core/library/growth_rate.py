"""Pure, data-fed growth-rate-dependent calculators.

Lifted verbatim from the ``growth_rate.get_ppGpp_conc`` function-registry factory.
"""
from viva_ecoli_core.library.fitting import interpolate_linearized_fit
from viva_ecoli_core.library.unit_bridge import unum_to_pint
from viva_ecoli_core.types.quantity import ureg as _pint_units


def get_ppGpp_conc(data, doubling_time):
    """ppGpp concentration (pmol/L, pint) from doubling time.

    ``data``: ``x_units_str``, ``y_units_str``, ``fit_params`` (linearized-fit parameters).
    """
    units = _pint_units
    fit_params = data["fit_params"]

    x_units = units.min
    y_units = units.pmol / units.L

    q = unum_to_pint(doubling_time)
    x = q.to(x_units).magnitude if hasattr(q, "magnitude") else float(q)
    return y_units * interpolate_linearized_fit(x, *fit_params)
