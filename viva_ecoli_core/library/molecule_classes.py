"""Biological class + compartment labels for bulk molecules.

The class is derived from which submass columns are nonzero in
``sim_data.internal_state.bulk_molecules.bulk_data``.
"""

import numpy as np

CLASSES = ("metabolite", "protein", "rna", "dna", "complex")

_SUBMASS_TO_CLASS = {
    "rRNA": "rna",
    "tRNA": "rna",
    "mRNA": "rna",
    "miRNA": "rna",
    "nonspecific_RNA": "rna",
    "protein": "protein",
    "metabolite": "metabolite",
    "water": "metabolite",
    "DNA": "dna",
}

_COMPARTMENTS = {"c": "cytoplasm", "p": "periplasm", "m": "membrane"}


def classify_by_submass(ids, submasses, submass_names):
    """Return a class label per id from its (n_ids, n_submass) mass matrix.

    One nonzero submass names the class; more than one is ``complex``;
    none is ``metabolite``.
    """
    ids = np.asarray(ids)
    submasses = np.asarray(submasses)
    col_class = [_SUBMASS_TO_CLASS.get(str(n), "metabolite") for n in submass_names]
    out = np.empty(len(ids), dtype=object)
    for i, row in enumerate(submasses):
        nz = np.flatnonzero(row)
        if len(nz) == 0:
            out[i] = "metabolite"
        elif len(nz) == 1:
            out[i] = col_class[nz[0]]
        else:
            out[i] = "complex"
    return out.astype(str)


def compartment_of(bulk_id):
    """Map the ``[x]`` suffix of a bulk id to a compartment name."""
    s = str(bulk_id)
    if s.endswith("]") and "[" in s:
        return _COMPARTMENTS.get(s[s.rindex("[") + 1:-1], "cytoplasm")
    return "cytoplasm"


def classify_bulk_molecules(sim_data):
    """Map each bulk id to ``(compartment, class)`` using sim_data submasses."""
    bulk_data = sim_data.internal_state.bulk_molecules.bulk_data
    ids = bulk_data.struct_array["id"]
    mass = bulk_data["mass"]
    mass = np.asarray(mass.asNumber() if hasattr(mass, "asNumber")
                      else getattr(mass, "magnitude", mass), dtype=float)
    name_to_idx = sim_data.submass_name_to_index
    names = sorted(name_to_idx, key=name_to_idx.get)
    cols = [name_to_idx[n] for n in names]
    labels = classify_by_submass(ids, mass[:, cols], names)
    return {str(i): (compartment_of(i), str(c)) for i, c in zip(ids, labels)}
