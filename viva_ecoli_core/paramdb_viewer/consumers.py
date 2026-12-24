"""Static map: parameter-DB config bundle -> the process/module that consumes it.

Derived from a grep audit of ``viva_ecoli_core/processes`` + ``composites`` (the
27 cached configs). Informational only (shown in the audit landing); a value is
the primary consumer when several read the same config. Listener configs are
wired in the composite, so they map to ``ecoli_baseline.py`` / ``_helpers.py``.
"""
from __future__ import annotations

CONFIG_CONSUMER: dict[str, str] = {
    "ecoli-metabolism": "metabolism.py",
    "ecoli-polypeptide-elongation": "polypeptide_elongation.py",
    "ecoli-polypeptide-initiation": "polypeptide_initiation.py",
    "ecoli-equilibrium": "equilibrium.py",
    "ecoli-transcript-initiation": "transcript_initiation.py",
    "ecoli-transcript-elongation": "transcript_elongation.py",
    "ecoli-rna-degradation": "rna_degradation.py",
    "ecoli-rna-maturation": "rna_maturation.py",
    "ecoli-complexation": "complexation.py",
    "ecoli-two-component-system": "two_component_system.py",
    "ecoli-chromosome-replication": "chromosome_replication.py",
    "ecoli-chromosome-structure": "chromosome_structure.py",
    "ecoli-tf-binding": "tf_binding.py",
    "ecoli-tf-unbinding": "tf_unbinding.py",
    "ecoli-protein-degradation": "protein_degradation.py",
    "ecoli-mass-listener": "_helpers.py",
    "post-division-mass-listener": "_helpers.py",
    "exchange_data": "metabolism.py",
    "allocator": "equilibrium.py",
    "ribosome_data_listener": "polypeptide_elongation.py",
    "media_update": "ecoli_baseline.py",
    "monomer_counts_listener": "ecoli_baseline.py",
    "RNA_counts_listener": "ecoli_baseline.py",
    "rna_synth_prob_listener": "ecoli_baseline.py",
    "rnap_data_listener": "ecoli_baseline.py",
    "dna_supercoiling_listener": "ecoli_baseline.py",
    "unique_molecule_counts": "ecoli_baseline.py",
}
