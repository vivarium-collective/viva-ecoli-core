"""Pure, data-fed transcription lookups and calculators.

Lifted verbatim from the ``transcription.rna_id_to_cistron_indexes``,
``transcription.make_elongation_rates``, ``transcription.get_attenuation_stop_probabilities``,
``transcription.synth_prob_from_ppgpp`` and ``transcription.get_rnap_active_fraction_from_ppGpp``
function-registry factories; the closure data is now an explicit plain ``data`` dict (the config block).
"""
import numpy as np

from viva_ecoli_core.library.fitting import interpolate_linearized_fit
from viva_ecoli_core.library.function_registry import emergent_growth_rate, growth_law_mode
from viva_ecoli_core.library.random import stochasticRound
from viva_ecoli_core.library.unit_bridge import unum_to_pint
from viva_ecoli_core.types.quantity import ureg as _pint_units


def rna_id_to_cistron_indexes(data, rna_id):
    """Static TU-id -> cistron-index lookup (nonzero rows of that TU's column in the
    cistron<->TU mapping matrix).

    ``data``: ``mapping``: dict rna_id (str) -> list[int] of cistron indexes (order-preserving).
    """
    return np.asarray(data["mapping"][rna_id], dtype=int)


def make_elongation_rates(data, random, base, time_step, variable_elongation=False):
    """Per-TU elongation lengths for one timestep, stochastically rounded.

    ``data``: ``n_TUs``, ``rRNA_indexes``, ``stable_RNA_elongation_rate``.
    ``random``: a ``np.random.RandomState`` (consumed exactly as the original did).
    """
    size = data["n_TUs"]
    amplified_indexes = np.asarray(data["rRNA_indexes"])
    ceiling = data["stable_RNA_elongation_rate"]

    rates = np.full(size, base * time_step)

    # Only amplify rRNA indexes when variable_elongation is enabled.
    if variable_elongation and len(amplified_indexes) > 0:
        rates[amplified_indexes] = ceiling * time_step

    # Always stochastically round when a random state is provided
    rates = stochasticRound(random, rates).astype(np.int64)

    return rates


def get_attenuation_stop_probabilities(data, trna_conc):
    """tRNA-attenuation stop probability per attenuated gene.

    ``data``: ``aa_from_trna`` (n_amino_acids x n_trnas binary mapping),
    ``attenuation_k`` (n_amino_acids x n_attenuated_genes, L/umol).
    """
    units = _pint_units
    aa_from_trna = np.asarray(data["aa_from_trna"])
    _attenuation_k = np.asarray(data["attenuation_k"])

    target = units.umol / units.L

    def _strip(x):
        q = unum_to_pint(x)
        return float(q.to(target).magnitude) if hasattr(q, "magnitude") else float(q)
    trna_vals = np.array([_strip(x) for x in trna_conc])
    trna_by_aa = aa_from_trna @ trna_vals
    exponent = trna_by_aa @ _attenuation_k
    return 1 - np.exp(exponent)


def get_rnap_active_fraction_from_ppGpp(data, ppgpp):
    """RNAP active fraction as a function of ppGpp concentration (Hill, exponent 2).

    ``data``: ``fraction_active_rnap_bound``, ``fraction_active_rnap_free``,
    ``ppgpp_km_squared`` (float, squared KM for ppGpp binding).
    """
    fraction_active_rnap_bound = data["fraction_active_rnap_bound"]
    fraction_active_rnap_free = data["fraction_active_rnap_free"]
    ppgpp_km_squared = data["ppgpp_km_squared"]
    PPGPP_CONC_UNITS = _pint_units.umol / _pint_units.L

    def fraction_rnap_bound_ppgpp(ppgpp):
        q = unum_to_pint(ppgpp)
        ppgpp_val = q.to(PPGPP_CONC_UNITS).magnitude if hasattr(q, "magnitude") else float(q)
        return ppgpp_val ** 2 / (ppgpp_km_squared + ppgpp_val ** 2)

    f_ppgpp = fraction_rnap_bound_ppgpp(ppgpp)
    return (
        fraction_active_rnap_bound * f_ppgpp
        + fraction_active_rnap_free * (1 - f_ppgpp)
    )


def synth_prob_from_ppgpp(data, ppgpp, copy_number, balanced_rRNA_prob=True):
    """Per-TU basal synthesis probability as a function of ppGpp concentration.

    ``data``: ``exp_free``, ``exp_ppgpp`` (n_TUs), ``ppgpp_growth_parameters``
    (x_transform, y_transform, slope, intercept), ``rna_deg_rates`` (n_TUs, 1/s),
    ``wt_replication_coordinates`` (n_TUs), ``is_rRNA`` (bool, n_TUs), ``ppgpp_km_squared``.
    ``copy_number``: callable ``(tau, coords) -> array`` (``replication.get_average_copy_number``
    bound to its data by the caller).
    """
    units = _pint_units

    exp_free = np.asarray(data["exp_free"], dtype=float)
    exp_ppgpp = np.asarray(data["exp_ppgpp"], dtype=float)
    rna_deg_rates = np.asarray(data["rna_deg_rates"], dtype=float)
    wt_replication_coordinates = np.asarray(data["wt_replication_coordinates"])
    is_rRNA = np.asarray(data["is_rRNA"], dtype=bool)
    x_transform, y_transform, slope, intercept = data["ppgpp_growth_parameters"]
    ppgpp_km_squared = data["ppgpp_km_squared"]

    def fraction_rnap_bound_ppgpp(ppgpp_val):
        return ppgpp_val ** 2 / (ppgpp_km_squared + ppgpp_val ** 2)

    def normalize(x):
        total = x.sum()
        if total > 0:
            return x / total
        return x

    PPGPP_CONC_UNITS = units.umol / units.L

    q = unum_to_pint(ppgpp)
    ppgpp_val = q.to(PPGPP_CONC_UNITS).magnitude if hasattr(q, "magnitude") else float(q)

    f_ppgpp = fraction_rnap_bound_ppgpp(ppgpp_val)

    # Emergent growth law (default): use the cell's real growth rate from the
    # mass trajectory; fall back to the fitted ppGpp->growth curve during init
    # (before any real growth) or when VIVA_ECOLI_CORE_GROWTH_LAW=fitted.
    g_emergent = emergent_growth_rate() if growth_law_mode() != "fitted" else None
    if g_emergent is not None and g_emergent > 0:
        growth = float(g_emergent)
    else:
        y = interpolate_linearized_fit(
            ppgpp_val, x_transform, y_transform, slope, intercept)
        growth = max(float(y), 0.0)
    tau = np.log(2) / growth / 60 if growth > 0 else 1e12

    loss = growth + rna_deg_rates
    n_avg_copy = copy_number(tau, wt_replication_coordinates)

    factor = loss / n_avg_copy
    prob = normalize(
        (exp_free * (1 - f_ppgpp) + exp_ppgpp * f_ppgpp) * factor
    )

    if balanced_rRNA_prob:
        prob[is_rRNA] = prob[is_rRNA].mean()

    return prob, factor
