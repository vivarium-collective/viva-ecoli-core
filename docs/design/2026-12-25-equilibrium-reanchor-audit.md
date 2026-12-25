# Equilibrium re-anchor audit (declarative model file, authoritative)

**Date:** 2026-12-25 · **Scope:** make `equilibrium.yaml` the authoritative source of
the equilibrium rate law, flowing ParCa → materialize → param DB → sim.

## Principle

> Model logic must flow **ParCa → parameters DB → simulation**, with no hardcoded
> assumptions that are hard to identify later.

The param-DB seam already realizes this: `materialize_param_db` calls
`get_config_by_name("ecoli-equilibrium")` and writes the result into the param DB;
`LoadSimData.from_param_db` serves it to the simulation, which never recomputes it.
So a model file read inside `get_equilibrium_config` is a declarative ParCa-side
*definition* that flows down through the DB — it does **not** bypass the seam.

## What changed

`get_equilibrium_config` now sources the equilibrium `_data` block (stoichiometry,
`kf`/`kr` constants, `symbolic_rates`/Jacobian) from `models/equilibrium.yaml` via
`equilibrium_ode_data`, instead of rebuilding it from imperative reconstruction code.
The derived solver bookkeeping (`Rp`/`Pp`/`mets_to_rxn_fluxes`/`integrate_dt_mask`)
is spliced through from the reconstruction unchanged.

This surfaces the equilibrium rate law into an identifiable, engine-portable file.

## Equivalence (re-anchor delta = 0)

- **srepr byte-exact.** The compiler mirrors the reconstruction's `_make_rates`
  exactly, including **float stoichiometry exponents** (`y**2.0`), so
  `symbolic_rates_srepr` and `symbolic_rates_jacobian_srepr` are byte-identical to
  the engine's. Pinned bundle-free in `test_equilibrium_equivalence.py`.
- **Stoichiometry exact** (float64, matching `_stoichMatrix`); `rates_fwd`/`rates_rev`
  equal.
- **`_data` byte-equal.** Bundle-gated `test_equilibrium_param_db_equivalence.py`
  rebuilds `_data` from the live reconstruction and from `get_equilibrium_config`,
  and asserts every field matches. Verified against the native `95b0b45` build
  (110 species, 40 reactions): **0 mismatched fields**. The materialized param DB —
  and thus the simulation — is unchanged.

## The tetracycline `marR-tet` feature (buried assumption, now surfaced)

`sim_data.py` conditionally augments the equilibrium network behind
`mar_regulon`/`_have_gene_fc` (a `data/marA_binding/gene_fc.csv` presence check):
the `marR-tet` binding reaction with a **hand-tuned reverse rate `1e-6`** ("full MarR
inactivation at 1.5 mg/L tetracycline"). It is one slice of a larger cross-subsystem
tetracycline patch (promoter definitions, 24 Viveiros-2007 transcription
fold-changes, mass/bulk data).

- The reference build has this feature **OFF** — the 40-reaction network is the clean
  base, and `equilibrium.yaml` is byte-exact authoritative for it.
- The `marR-tet` reaction's definition (stoichiometry + the `1e-6` constant) is
  **surfaced** into the model file's `features:` block — identifiable, not buried —
  and pinned by `test_tetracycline_feature_constants_are_surfaced`. Its species are
  absent from the base network, so the base compiles unchanged.
- **Feature fallback:** when the reconstruction's network has grown beyond the base
  (a feature is active), `get_equilibrium_config` falls back to the
  reconstruction-direct build — no regression for tetracycline runs.

## Remaining (tracked follow-up)

Fully flowing the tetracycline feature through the declarative layer (compiling the
`features` reactions into the authoritative path, and surfacing the promoter/
transcription/mass/bulk patches) needs a tetracycline-ON build to byte-verify, and
spans several subsystems. Out of scope here; the equilibrium reaction's constants
are surfaced so the assumption is identifiable now.
