"""Pure, data-fed transcription lookups.

Lifted verbatim from the ``transcription.rna_id_to_cistron_indexes`` function-registry
factory; the closure data is now an explicit plain ``data`` dict (the config block).
"""
import numpy as np


def rna_id_to_cistron_indexes(data, rna_id):
    """Static TU-id -> cistron-index lookup (nonzero rows of that TU's column in the
    cistron<->TU mapping matrix).

    ``data``: ``mapping``: dict rna_id (str) -> list[int] of cistron indexes (order-preserving).
    """
    return np.asarray(data["mapping"][rna_id], dtype=int)
