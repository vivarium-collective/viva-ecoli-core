"""Pure amino-acid supply helpers (data in, data out)."""
import numpy as np


def get_pathway_enzyme_counts_per_aa(enzyme_counts, enzyme_to_amino_acid_fwd,
                                     enzyme_to_amino_acid_rev):
    """Forward / reverse pathway enzyme counts per amino acid.

    Lifted from the ``metabolism.get_pathway_enzyme_counts_per_aa`` registry factory.
    """
    fwd = np.asarray(enzyme_to_amino_acid_fwd)
    rev = np.asarray(enzyme_to_amino_acid_rev)
    return enzyme_counts @ fwd, enzyme_counts @ rev
