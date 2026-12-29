# Network-reduction plan — shrinking the metabolism FBA LP

**Status:** proposed (follow-up to PR #27 — the statistical-equivalence gate).
**Owner:** TBD. **Gate:** `viva_ecoli_core._compare.equivalence` (not bit-for-bit parity).

## Why

Profiling the baseline engine (`ecoli_baseline`, warm, null emitter) puts the
metabolism step at ~38% of a ~58 ms/sim-second whole-cell step. Within it, the
single dominant cost is the warm-started LP re-optimization:

| metabolism cost | per step | nature |
|---|---|---|
| `glp_simplex` (LP re-opt) | **~10.5 ms (44% of metabolism)** | real work |
| `set_reaction_targets` (kinetic ODE + `setKineticTarget`×414) | ~6.2 ms | real state |
| homeostatic / internal / external set + flux extract | ~7 ms | real state |

The cheap levers are already spent (see PR #27): the LP is **persistent** (not
rebuilt), **warm-started** (presolve off → basis reused; re-solving an *unchanged*
LP costs 0 ms), and the redundant per-step bound dispatch is already eliminated
(`_prev_no_rxn_mask` diff; `setFlowBounds` is no longer a profile hotspot). A
GLPK→HiGHS swap is 44% *slower* for these small repeated solves.

What remains is structural: the LP has **9,460 reaction columns**, and
`glp_simplex` re-optimizes all of them every step. The only way to make that
cheaper is to make the LP smaller.

## The opportunity: a 9,460-variable LP with a ~430-quantity interface

The whole-cell model reads back from the FBA only:

- **172 internal metabolite pools** — `fba.getInternalMoleculeIDs()` / the
  homeostatic targets that feed back to bulk counts.
- **87 external exchanges** — `fba.getExternalMoleculeIDs()`.
- **414 kinetic-constrained reactions** — `fba.getKineticTargetFluxNames()`.
- Plus biomass/NGAM/polypeptide-elongation-energy pseudo-reactions.

So ~430 interface quantities out of 9,460 reactions. The other ~9,000 reactions
are internal plumbing: their *individual* fluxes never couple back to the rest of
the cell — only their *net* effect on the interface molecules does. That is the
textbook precondition for **network reduction / compression**: replace the full
network with a smaller one that reproduces the achievable flux space on the
interface.

**Not** subsystem block-decomposition (Dantzig-Wolfe/Benders). Metabolism is
densely coupled through the energy/redox currency (ATP, NADH, NADPH, Pi…), which
touches most of the 9,460 reactions; the "complicating" variables are pervasive,
so block methods won't pay. Reduction attacks the dimension, not the coupling.

## Approach

Offline, precompute a reduced stoichiometric model `S_red` (hundreds of columns
instead of ~9,460) that preserves the interface flux space, then solve the per-step
FBA on `S_red`. This cuts both cost components: a smaller `glp_simplex` **and**
less Python/GLPK per-step setup.

### Interface contract to preserve (the reduction's correctness spec)
For every medium/condition the cell visits, the reduced model must reproduce, to a
tolerance the gate accepts:
1. the feasible/optimal **exchange fluxes** (87 external),
2. the achievable **internal pool change** directions/magnitudes (172 homeostatic),
3. the **kinetic-constrained** reaction fluxes (414) — these carry enzyme-capacity
   bounds set each step, so they must survive reduction as named reactions, not be
   lumped away,
4. **biomass**, **NGAM**, and **polypeptide-elongation-energy** pseudo-reactions.

### Candidate reduction methods (evaluate, don't presume)
- **Flux-coupling / lumping** (lumpGEM-style): collapse linear chains and fully-
  coupled reaction sets into lumped reactions. Cheapest; preserves interpretability.
- **NetworkReducer** (protected-reactions + protected-metabolites): keep the
  interface + kinetic reactions as *protected*, compress the rest while preserving
  a sampled set of flux states. Most directly matches our interface contract.
- **EFM / minimal-network basis**: express the solution space in a lower-dimensional
  basis spanning the interface's degrees of freedom. Most aggressive; highest risk
  of condition-dependence.

The homeostatic+kinetic FBA here is a weighted-deviation LP (not plain FBA-max), so
the reduction must preserve the *objective geometry* on the interface, not just the
feasible cone — favoring NetworkReducer with the deviation weights represented.

## Phasing

- **P0 — headroom check (cheap, do first). ✅ EXECUTED — PASS.** Offline: build
  `S_red` with the simplest lumping, solve the per-step LP on it for a canned
  trajectory, and measure `glp_simplex` time vs the full LP. If a 10–20× column
  reduction doesn't cut solve time materially (simplex can be insensitive to column
  count when the active set is small), stop — the headroom isn't there. **Result
  below (P0 results): the cut is 3.4×, PASS.**
- **P1 — offline reduction + interface validation.** Generate `S_red`; verify it
  reproduces the interface contract across the media/conditions in the study suite
  (sample the conditions the baseline + variant runs actually visit — reduction
  validity is condition-dependent, this is the main risk). Ship `S_red` as a data
  artifact (LFS), regenerable from the param DB.
- **P2 — wire as an opt-in backend.** Add a `MetabolismReduced` process (subclass of
  `Metabolism`, same pattern as `MetabolismHighs`) selected via an env toggle +
  `STANDALONE_STEP_OVERRIDES` resolver (the `_resolve_step_overrides()` seam
  prototyped and reverted in this investigation is the intended hook). Default stays
  the full GLPK LP → parity gate unaffected.
- **P3 — gate + tune.** Run the equivalence gate: reference (full LP) ensemble vs
  candidate (reduced LP) ensemble, full `DEFAULT_SEEDS`/`DEFAULT_SECONDS`. Must be
  EQUIVALENT on all primary observables. Tune the reduction (less aggressive) until
  it passes; if it can't pass at a reduction that's still faster, that's an honest
  negative.

## P0 results (executed)

The simplest interface-exact "reduction" — drop reactions that carry zero flux
across a trajectory — was applied as a direct GLPK column cut on a copy of the live
LP, and timed against the full LP on identical bases.

- The full FBA LP is **12,484 columns × 7,250 rows** (9,460 reactions + exchange/
  pseudo-reaction/kinetic machinery).
- Over a 40-step single-condition window, **8,763 of 9,460 reaction columns
  (92.6%) are always-zero** — only ~698 reactions ever carry flux, ~606 active per
  step.
- The warm-started simplex does only **~30 iterations/step** (min 0, max 126) — low,
  which is why P0 existed: a warm solve doing little work might not care about column
  count.
- It does. Cutting to **3,721 columns** sped the solve **3.4× cold (1379→407 ms)**
  and **3.45× warm (4.78→1.38 ms)**. Column pricing over ~12k columns dominates the
  per-solve cost even at 30 iterations.

**Verdict: PASS.** Projected onto the real ~10.5 ms/step metabolism solve, a
reduction of this magnitude saves ~7 ms/step — ~13% of the whole step from the
simplex alone, before the Python-setup savings on the smaller column set. Proceed
to P1.

**What P0 did NOT establish (now the gating risk for P1):** the 92.6% figure is
from one medium over 40 steps — an *optimistic upper bound* on prunability. Dormant
reactions can fire in other media, under stress, or across division. P1's first job
is the **condition-robust** prunable set: the ever-active union across every
medium/condition the study suite visits and across full multi-generation runs (not
a 40-step window). The shippable reduction keeps that union; the achievable overall
win is bounded by how much smaller the *robust* set is than 3,721 columns.

## P1 results so far (executed): within-condition robustness ✅

Tracked the ever-active **union** over a 700-step single-condition run (baseline
glucose-minimal), checkpointing union size:

| step | ever-active | prunable | |
|---|---|---|---|
| 25–100 | ~690–700 | 92.6% | early plateau |
| 200–500 | ~718–724 | 92.3% | stable across the plateau |
| **600** | **859 (+135)** | 90.9% | **chromosome-replication onset** — a discrete block activates |
| 700 | 869 | 90.8% | |

The union **plateaus, then steps up at cell-cycle regime changes** (the +135 jump at
replication onset) — it does *not* creep toward using the whole network. Even
through replication onset, prunability holds at **~91%**. This is the key structural
result: the ever-active set is a **union of discrete metabolic programs**, so a
condition-robust reduction is enumerable (keep the union over media × cell-cycle
phases) rather than open-ended.

## P1 results so far (executed): cross-media union ✅ (partial) + a bundle gap

The study suite's media, by usage (grep over `~/code/viva-ecoli-studies*`): `minimal`
(basal), `minimal_plus_amino_acids` (with_aa), `minimal_minus_oxygen` (anaerobic),
`minimal_succinate`, `minimal_acetate`. Media is a runtime kwarg (`baseline(media=...)`,
applied via `resolve_media`); the regulatory `condition` is NOT (it's baked into the
sim_data bundle, so switching it needs a per-condition ParCa bundle).

Ran the ever-active union across media (200 steps each, from the basal cache):

| media | active | vs minimal |
|---|---|---|
| minimal | 718 (7.6%) | — |
| minimal_plus_amino_acids | 980 (10.4%) | +349 new, −87 dropped |
| minimal_acetate | 681 (7.2%) | +76 new, −113 dropped |
| **union (3 media)** | **1,093 (11.6%)** | **88.4% prunable** |

Each medium adds a **bounded** block (+349 AAs, +76 acetate) — the discrete-program
structure holds across media, not just across the cell cycle. The win ceiling softens
from the single-condition 92.6% to **~88% prunable across media** — a pruned LP of
~4,100 columns vs 12,484, still a ~3× cut.

**The bundle gap (now the explicit precondition for P1-proper):** `minimal_minus_oxygen`
and `minimal_succinate` **cannot be run from the basal cache** — they need exchange
molecules the basal FBA never registered (`FBAError: … 4FE-4S[c] is an unrecognized
molecule`; `SUC[p] …`). So the basal bundle can only measure media whose molecule set
is a subset of basal's. Anaerobic (fermentation — a large distinct program) and
succinate are unmeasured here and would grow the union further. **The shippable
reduction's correctness basis must be built from a bundle (or union of bundles) that
registers every target medium's exchange molecules** — otherwise the reduced model is
unsound for those media. Extrapolating from the bounded per-medium blocks, even adding
the anaerobic program the union likely stays well under ~2,000 reactions (≥80%
prunable, ≳2.5× LP cut) — but that must be *measured* on a proper bundle, not assumed.

### Remaining P1 → P2 work
1. Build/obtain a multi-media bundle registering all target media's molecules (or run
   each medium's own ParCa bundle), and measure the full cross-media × cell-cycle
   union over multi-generation runs — the reduction's correctness basis.
2. Build `S_red` keeping that union (+ protected interface + kinetic reactions).
3. Wire `MetabolismReduced` as an opt-in backend (the `MetabolismHighs` /
   `_resolve_step_overrides()` seam).
4. Validate against the equivalence gate (reference full-LP vs candidate reduced-LP
   ensembles) on every target medium; tune until primary observables pass.

## Risks / honest caveats
- **Condition-dependence.** A reduction valid for one medium can be invalid for
  another. P1's cross-condition validation is the gate on this; the reduced model may
  need to be condition-parameterized, which erodes the win.
- **Alternate optima.** Reduction can shift which vertex the LP picks → interface
  fluxes drift. This is exactly what the equivalence gate bounds (P3).
- **Simplex insensitivity to column count.** If the warm-started active set is already
  small, fewer columns may not speed the solve much — P0 fails fast on this.
- **Maintenance of a second network.** `S_red` must track param-DB changes; stale
  reductions silently drift. Regenerate from the param DB, don't hand-edit.

## Not in scope
Making each solve faster by other means (solver, tolerances, warm-start) — all
investigated and exhausted in PR #27. This plan is specifically about LP *size*.
