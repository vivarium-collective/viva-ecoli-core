"""Pure, data-fed transcription lookups and calculators.

Lifted verbatim from the ``transcription.rna_id_to_cistron_indexes``,
``transcription.make_elongation_rates`` and ``transcription.get_attenuation_stop_probabilities``
function-registry factories; the closure data is now an explicit plain ``data`` dict (the config block).
"""
import numpy as np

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
