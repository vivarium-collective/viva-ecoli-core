# CALCULATOR_INPUTS

Per calculator: the `Metabolism`-instance attributes / config `_data` fields it reads (the DB fields Tasks 3-5 surface). Generated from `CALCULATOR_INPUTS` in `conftest.py` (source of truth).

## aa_supply_scaling

- source: Metabolism.aa_supply_scaling (bound method)
- reads: `fraction_supply_rate`, `fraction_import_rate`, `KI_aa_synthesis`, `KM_aa_export`
- per-call args: aa_conc (mol/L magnitude = charging_params['unit_conversion'] * uM conc); aa_in_media (bool[21])
- formula: fraction_supply_rate + aa_in_media*fraction_import_rate + 1/(1+c/KI_aa_synthesis) - c/(KM_aa_export+c)

## amino_acid_synthesis

- source: Metabolism.amino_acid_synthesis (bound method) -> amino_acid_synthesis_jit
- reads: `aa_upstream_kms`, `aa_kis`, `aa_reverse_kms`, `aa_degradation_kms`, `aa_forward_stoich`, `aa_kcats_fwd`, `aa_reverse_stoich`, `aa_kcats_rev`
- per-call args: counts_per_aa_fwd; counts_per_aa_rev; aa_conc (mol/L magnitude)
- unit_note: wrapper strips Unum aa_conc via asNumber(METABOLITE_CONCENTRATION_UNITS = mol/L)

## amino_acid_import

- source: Metabolism.amino_acid_import (bound method) -> amino_acid_import_jit
- reads: `aa_import_kis`, `aa_to_importers_matrix`, `import_kcats_per_aa`, `max_specific_import_rates`
- per-call args: aa_in_media; dry_mass (Unum; wrapper does asNumber(DRY_MASS_UNITS = fg)); aa_conc (mol/L magnitude); importer_counts; mechanistic_uptake
- unit_note: dry_mass reaches the wrapper as Unum (pint_to_unum of the fg pint Quantity)

## amino_acid_export

- source: Metabolism.amino_acid_export (bound method) -> amino_acid_export_jit
- reads: `aa_to_exporters_matrix`, `export_kcats_per_aa`, `aa_export_kms`
- per-call args: exporter_counts; aa_conc (mol/L magnitude); mechanistic_uptake

## get_pathway_enzyme_counts_per_aa

- source: _function metabolism.get_pathway_enzyme_counts_per_aa (config _data already plain)
- reads: `enzyme_to_amino_acid_fwd`, `enzyme_to_amino_acid_rev`
- per-call args: enzyme_counts
- formula: (enzyme_counts @ fwd, enzyme_counts @ rev)

## make_elongation_rates

- source: _function translation.make_elongation_rates (config _data already plain)
- reads: `n_monomers`, `ribosomal_protein_indexes`, `max_elongation_rate`
- per-call args: random_state (np.random.RandomState); base (aa/s); time_step; variable_elongation
- unit_note: random state captured as pre-call get_state(); output is stochastically rounded

## elong_rate_by_ppgpp

- source: _function growth_rate.get_ribosome_elongation_rate_by_ppgpp (config _data already plain)
- reads: `fit_vmax`, `KI`, `H`, `charging_fraction_of_max_elong_rate`, `ppgpp_units_str ('umol/L')`, `rate_units_str ('aa/s')`
- per-call args: ppgpp_conc (pint Quantity, mol/L); base_rate (aa/s, int)
- unit_note: wrapper takes/returns pint Quantities; oracle stores magnitude + unit string
