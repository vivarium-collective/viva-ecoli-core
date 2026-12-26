"""Pure, data-fed ribosome elongation-rate calculators.

Lifted verbatim from the ``translation.make_elongation_rates`` and
``growth_rate.get_ribosome_elongation_rate_by_ppgpp`` function-registry factories;
the closure data is now an explicit plain ``data`` dict (the config block).
"""
import numpy as np

from viva_ecoli_core.library.random import stochasticRound
from viva_ecoli_core.library.unit_bridge import unum_to_pint
from viva_ecoli_core.types.quantity import ureg as _pint_units


def make_elongation_rates_core(size, amplified_indexes, base, ceiling, time_step,
                               random, variable_elongation):
    """Per-sequence elongation lengths for one timestep, stochastically rounded.

    Shared core of the ribosome (translation) and RNA (transcription) elongation
    calculators, which differ only in which data-dict keys feed ``size`` /
    ``amplified_indexes`` / ``ceiling``:

    - fill ``base * time_step`` for every sequence;
    - amplify ``amplified_indexes`` to ``ceiling * time_step`` when
      ``variable_elongation`` is enabled and there are any such indexes;
    - stochastically round to ``int64`` (consuming ``size`` draws from ``random``
      in order).
    """
    amplified_indexes = np.asarray(amplified_indexes)
    rates = np.full(size, base * time_step)
    if variable_elongation and len(amplified_indexes) > 0:
        rates[amplified_indexes] = ceiling * time_step
    return stochasticRound(random, rates).astype(np.int64)


def make_elongation_rates(data, random, base, time_step, variable_elongation=False):
    """Per-monomer ribosome elongation lengths for one timestep.

    ``data``: ``n_monomers``, ``ribosomal_protein_indexes``, ``max_elongation_rate``.
    ``random``: a ``np.random.RandomState`` (consumed exactly as the original did).
    Delegates to :func:`make_elongation_rates_core`.
    """
    return make_elongation_rates_core(
        data["n_monomers"], data["ribosomal_protein_indexes"],
        base, data["max_elongation_rate"], time_step, random, variable_elongation)


def elong_rate_by_ppgpp(data, ppgpp, max_rate=None):
    """Ribosome elongation rate (pint, aa/s) as a Hill function of ppGpp.

    ``data``: ``fit_vmax``, ``KI``, ``H``, ``charging_fraction_of_max_elong_rate``.
    """
    units = _pint_units
    ppgpp_units = units.umol / units.L
    rate_units = units.aa / units.s

    vmax = data["fit_vmax"] if max_rate is None else max_rate
    q = unum_to_pint(ppgpp)
    ppgpp_val = q.to(ppgpp_units).magnitude if hasattr(q, "magnitude") else float(q)
    return (
        rate_units * vmax
        / (1 + (ppgpp_val / data["KI"]) ** data["H"])
        / data["charging_fraction_of_max_elong_rate"]
    )
