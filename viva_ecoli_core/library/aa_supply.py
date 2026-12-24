"""Pure amino-acid supply helpers (data in, data out)."""
import numpy as np

# Config-data field names each pure wrapper reads (the former ``Metabolism`` instance
# attributes). All are plain numeric ndarrays already in the kernels' units (concentration
# params in mol/L magnitude, rates per second); none is ragged/object-dtype.
SYNTHESIS_FIELDS = (
    "aa_upstream_kms", "aa_kis", "aa_reverse_kms", "aa_degradation_kms",
    "aa_forward_stoich", "aa_kcats_fwd", "aa_reverse_stoich", "aa_kcats_rev",
)
IMPORT_FIELDS = (
    "aa_import_kis", "aa_to_importers_matrix", "import_kcats_per_aa",
    "max_specific_import_rates",
)
EXPORT_FIELDS = ("aa_to_exporters_matrix", "export_kcats_per_aa", "aa_export_kms")
AA_SUPPLY_DATA_FIELDS = {
    "amino_acid_synthesis": SYNTHESIS_FIELDS,
    "amino_acid_import": IMPORT_FIELDS,
    "amino_acid_export": EXPORT_FIELDS,
}


def aa_supply_data_from_metabolism(metabolism, key):
    """Plain-data block for ``key`` (one of ``AA_SUPPLY_DATA_FIELDS``) from a ``Metabolism``."""
    return {f: np.asarray(getattr(metabolism, f)) for f in AA_SUPPLY_DATA_FIELDS[key]}


def _jit():
    from viva_ecoli_core.processes.parca.reconstruction.ecoli.dataclasses.process import (
        metabolism as m,
    )
    return m


def get_pathway_enzyme_counts_per_aa(enzyme_counts, enzyme_to_amino_acid_fwd,
                                     enzyme_to_amino_acid_rev):
    """Forward / reverse pathway enzyme counts per amino acid.

    Lifted from the ``metabolism.get_pathway_enzyme_counts_per_aa`` registry factory.
    """
    fwd = np.asarray(enzyme_to_amino_acid_fwd)
    rev = np.asarray(enzyme_to_amino_acid_rev)
    return enzyme_counts @ fwd, enzyme_counts @ rev


def dry_mass_to_fg(dry_mass):
    """Bare fg magnitude of a pint dry-mass Quantity (the import kernel's DRY_MASS_UNITS).

    Verbatim of the former bound-method boundary: ``pint_to_unum(dm).asNumber(fg)``.
    """
    from viva_ecoli_core.library.unit_bridge import pint_to_unum

    return pint_to_unum(dry_mass).asNumber(_jit().DRY_MASS_UNITS)


def amino_acid_synthesis(data, counts_per_aa_fwd, counts_per_aa_rev, aa_conc):
    """Net AA pathway synthesis rates. ``aa_conc`` is a bare mol/L magnitude array.

    Returns ``(synthesis, forward_fraction, loss_fraction)``. Wraps
    ``amino_acid_synthesis_jit`` verbatim.
    """
    return _jit().amino_acid_synthesis_jit(
        counts_per_aa_fwd, counts_per_aa_rev, aa_conc,
        data["aa_upstream_kms"], data["aa_kis"], data["aa_reverse_kms"],
        data["aa_degradation_kms"], data["aa_forward_stoich"], data["aa_kcats_fwd"],
        data["aa_reverse_stoich"], data["aa_kcats_rev"])


def amino_acid_import(data, aa_in_media, dry_mass, internal_aa_conc,
                      aa_transporters_counts, mechanistic_uptake):
    """AA import rates. ``dry_mass`` is a bare float in fg (DRY_MASS_UNITS);
    ``internal_aa_conc`` a bare mol/L magnitude array."""
    return _jit().amino_acid_import_jit(
        aa_in_media, dry_mass, internal_aa_conc, aa_transporters_counts, mechanistic_uptake,
        data["aa_import_kis"], data["aa_to_importers_matrix"],
        data["import_kcats_per_aa"], data["max_specific_import_rates"])


def amino_acid_export(data, aa_transporters_counts, aa_conc, mechanistic_uptake):
    """AA export rates. ``aa_conc`` is a bare mol/L magnitude array."""
    return _jit().amino_acid_export_jit(
        aa_transporters_counts, aa_conc, mechanistic_uptake,
        data["aa_to_exporters_matrix"], data["export_kcats_per_aa"], data["aa_export_kms"])
