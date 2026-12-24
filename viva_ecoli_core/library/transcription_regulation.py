"""Pure transcription-regulation calculators (no closure data, no registry)."""
from __future__ import annotations


def p_promoter_bound_tf(tf_active, tf_inactive):
    """Single-promoter TF binding probability (pure function; no closure data).

    Replaces the sim_data bound method
    ``process.transcription_regulation.p_promoter_bound_tf(tfActive, tfInactive)``
    = tfActive / (tfActive + tfInactive).
    """
    return float(tf_active) / (float(tf_active) + float(tf_inactive))
