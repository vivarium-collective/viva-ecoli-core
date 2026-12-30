# Network-reduction plan — shrinking the metabolism FBA LP

**Status:** proposed (follow-up to PR #27 — the statistical-equivalence gate).
**Owner:** TBD. **Gate:** bit-for-bit parity (exact column-generation mode) or
`viva_ecoli_core._compare.equivalence` (sampled/lazy mode).

> **Architecture note (read first):** the design is a **dynamic, adaptive
> working-set LP (column generation)**, NOT a static offline-reduced network. A
> baked `S_red` would lock reactions out of ever re-entering, which the requirement
> forbids. The "Approach / Phasing" sections below describe the original static
> framing and are kept for the P0/P1 headroom evidence they motivated; the binding
> design is **"Architecture revision: DYNAMIC working-set"** further down.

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

## Architecture revision: DYNAMIC working-set, not a baked `S_red`

**Requirement (Eran):** the pruning must adapt on the fly as media, gene/catalyst
coverage, and data availability change — **no reaction may be permanently locked out
of re-entering.** A static offline `S_red` (a fixed cross-media union, shipped as an
artifact) is exactly that lock-out and is therefore rejected. The sections above
(P0/P1) stand as *motivation and headroom evidence*; the design below replaces the
"build a fixed reduced network" approach.

**Design: an adaptive working-set FBA (column generation).** The LP carries only the
reactions that can *currently* carry flux (the working set `W`); `W` expands and
contracts each step, driven by signals the model already computes:
- media → exchange bounds (reachable uptake/catabolism),
- catalyst coverage → `catalysis_matrix · catalyst_counts` → `no_rxn_mask` (the model
  already diffs this per tick),
- kinetic-data availability → which reactions carry targets,
- and the solver's own **duals** — a reaction re-enters the moment its reduced cost
  says it would improve the objective.

Nothing is cut permanently: an excluded reaction is simply out of `W` this step and
re-enters automatically when any of those signals favor it.

**Two correctness tiers (measured):**
- **Tier 1 — forced-zero exclusion (EXACT, free): only ~1.2% (110 rxns).** Reactions
  fixed at `[0,0]` (catalyst-absent + irreversible) cannot carry flux, so dropping
  them never changes the optimum. Small — not the win on its own, but a free,
  always-parity-safe floor.
- **Tier 2 — column generation (the ~91% win; EXACT if verified, gated if sampled).**
  The ~8,648 zero-at-optimum-but-feasible reactions are excluded from the inner solve
  and **priced** after it: reduced cost `r_j = c_j − yᵀA_j` over the excluded columns
  is one sparse mat-vec against the solved duals `y`; any `r_j` that would improve the
  objective is added to `W` and the LP re-solved; iterate until none remain. At that
  point `W`'s optimum **equals the full-LP optimum** — standard column generation,
  **bit-for-bit exact**. If verification is sampled/lazy for more speed, the residual
  drift is bounded by the equivalence gate.

**Why it pays (same mechanism P0 proved).** Inner solves run on ~1,100 columns, not
12,484 (P0: 3.4× faster). Full pricing is **one mat-vec per round**, not per simplex
iteration — so the ~30 iters/step price ~1,100 columns in the inner loop plus ~12k
once to verify, vs ~30×12k for the full LP (~8× fewer column-prices). The working set
is small and slow-changing (P1: ~600 active/step, union grows in bounded blocks), so
few columns price in per step and re-solves are rare.

**Why it beats the baked reduction on Eran's requirement.** It is inherently dynamic
— `W` tracks whatever medium/condition/expression the run is in — so it needs **no
offline cross-media bundle** and has **no lock-out**. It also dissolves the P1 bundle
gap: anaerobic/succinate reactions enter `W` whenever their exchange molecules and
catalysts are present, with no precomputed union required.

## Prototype results (executed): viable + fast, but blocked on alternate optima

Built a column-generation prototype (GLPK copy + `del_cols` to a working set `W`
seeded from a 30-step history; priced excluded columns against the restricted duals;
tested on a step that did NOT build `W`). Findings:

- **Speed ✅ ~2×.** Restricted solve 0.52 ms vs full 1.07 ms (**2.04×**); vectorized
  pricing (precomputed sparse `Aᵀ·y` SpMV over 8,768 excluded cols) is **0.026 ms** —
  negligible. Net **1.95× faster**. The economics hold; pricing is not a bottleneck
  once vectorized (a naive per-column Python pass was 14 ms — 540× slower — and is the
  wrong way to do it).
- **Objective-exact, flux NOT exact ❌ (the blocker).** `|z_full − z_work| = 1.4e-7`
  — the restricted LP reaches the full optimum *value*. But 159 internal reactions and
  **33 of 414 kinetic-INTERFACE fluxes differ by >1%** (one by 9×). FBA **alternate
  optima**: the full LP is parity-green only because GLPK deterministically returns the
  same vertex for the same LP; a restricted LP is a *different* LP and lands on a
  different optimal vertex, shifting fluxes the cell reads back.
- **Classical pricing certificate is degeneracy-unreliable:** it flagged 1,211
  "entering" columns though the objective already matched — spurious, from non-unique
  duals. Pricing-based *exact* column generation is the wrong tool on this degenerate LP.

**Verdict:** the dynamic working-set idea is fast and mechanically sound, but it is
**blocked on alternate optima**, not on speed or pricing. Naive restriction silently
re-routes interface fluxes.

**Attempted fix — L1 pFBA — DOES NOT WORK (executed).** Hypothesis: add a
parsimonious-FBA secondary objective (pin the primary deviation optimum, then minimize
total flux; all 9,460 reactions are irreversible so |v|=v, no splitting) to make the
optimum unique and basis-independent. Implemented and tested (`pfba_proto.py`): pin the
primary via a `≤ z*+tol` constraint row, re-objective to Σvⱼ, solve both the full LP and
one restricted to the full-pFBA's **own support** (452 active reactions). Result:
**restricted-pFBA still differs from full-pFBA — 51 kinetic-interface fluxes shift**
(vs 35 with no pFBA at all). **The L1 min-total-flux objective is itself degenerate** (an
optimal L1 *face*, not a point), so it does not pin a unique flux distribution. L1 pFBA
is not the fix.

**The two real paths forward (L1 ruled out):**
- **(a) L2 / QP tie-break (exact, heavier).** Minimize Σvⱼ² subject to the primary
  optimum — strictly convex, so the optimum is **unique** and restriction becomes
  interface-exact (plausibly bit-exact). But it is a quadratic program the GLPK backend
  cannot solve; needs a QP solver (CPLEX — `nf_cplex` exists but CPLEX isn't installed —
  or OSQP/quadprog wired as a new backend). Bigger lift.
- **(b) Gate the restricted solver directly (pragmatic, cheaper — RECOMMENDED FIRST).**
  Skip unique-optimum entirely: build the dynamic working-set solver, accept that it
  picks a different optimal *vertex* (objective-exact, ~35 interface fluxes reroute), and
  run it through the **equivalence gate** over an ensemble. The gate (already built, PR
  #27) exists for exactly this question: do the internal reroutings move the *phenotype*
  (dry mass, growth, fractions) beyond ~3%? They may wash out. If the gate passes, ship it
  gated; if it fails, fall back to (a).

## Path (b) VALIDATED (executed): the working-set engine is phenotype-equivalent

Wrapped the metabolism's `fba.solve` with a dynamic working-set restriction
(`ws_gate.py`): between periodic FULL refreshes (every 10 steps, which rebuild `W`
from the full solve's active support), reactions not in `W` are fixed to `[0,0]` so the
solve routes only through `W` — the restricted vertex. (Fixing produces the same
*solution* as deletion, so the phenotype transfers to the fast deletion-based version;
fixing is just the easy way to test correctness.) Ran a 4-seed × 150 s working-set
ensemble vs the reference engine through the equivalence gate:

| observable | role | ref | working-set | rel% | ok |
|---|---|---|---|---|---|
| dry_mass | primary | 390.85 | 390.36 | **−0.13%** | ✓ |
| protein_frac | primary | 0.4865 | 0.4861 | −0.07% | ✓ |
| rna_frac | primary | 0.1290 | 0.1288 | −0.18% | ✓ |
| growth_rate | advisory | — | — | −7.2% (tol 25%) | ✓ |
| ppgpp | advisory | — | — | +11.0% (tol 25%) | ✓ |

**→ EQUIVALENT.** While fixing ~8,751 of 9,460 reactions to zero each step (solving on
~700; final |W|~568; ~15 refreshes/seed), the phenotype stays within **0.13% on dry
mass** — far inside the 3% bar. The alternate-optima reroutings that blocked the exact
path (§ "L1 pFBA") **wash out at the phenotype level**. So the **L2/QP unique-optimum
machinery is NOT needed** — path (b) is the answer. (dry_mass is 8.6σ from the ref mean:
a real but biologically negligible deviation — detectable, not meaningful, which is
exactly what the discovery-loop bar intends.)

## Backend v1 was BUILT, measured as a pessimization, and REVERTED

`MetabolismWorkingSet(Metabolism)` (fix-in-place working set, opt-in via
`VIVA_ECOLI_CORE_FBA_WORKINGSET`, the `MetabolismHighs` seam) was built and
phenotype-validated, then the end-to-end timing (below) showed it is a *speed
pessimization* — the per-step Python fixing loop costs more than the solve it saves. It
was **reverted** (module `metabolism_workingset.py`, its tests, and the
`_resolve_step_overrides()` wiring removed) so PR #27 ships only the positive wins
(memoization + equivalence gate). The validation results are kept here as the record.
It wrapped `fba.solve`: fix reactions outside `W` to `[0,0]` between full refreshes; on
any restricted-solve infeasibility it fell back to a full solve and relearned `W` (the
"nothing locked out" guarantee).

Validated (`ws_backend_test.py`, `tests/test_metabolism_workingset.py`):
- **Parity gate: 4 passed** with the toggle off — default full-LP path is bit-exact.
- **Equivalence gate: PASS** with the toggle on (5 seeds × 200 s): dry_mass −0.18%,
  protein_frac −0.08%, rna_frac −0.22% — all inside 3%. Two `GLP_NOFEAS` events during
  the run were caught by the fallback; phenotype held.
- Unit + integration tests green (toggle wiring, explicit-override precedence, W
  actually restricts).

**Speed of v1 is modest** — fixing gives ~1.33× on the solve (§ fix-vs-deletion), ~4-5%
end-to-end. v1's value is the validated, robust, dynamic *mechanism*; the speed prize is
the deletion-based v2.

## v2 measurement (executed): the Python/swiglpk restriction overhead cancels the win

Before building v2, timed the actual per-step `fba.solve` end-to-end (`bench_ws.py`,
`bench_del2.py`), which overturned the v2 premise:

| mode | median solve/step | verdict |
|---|---|---|
| default full-LP | **6.3–6.7 ms** | baseline (the earlier ~1 ms warm-perturb microbench under-counted — real steps change many bounds → more iterations) |
| v1 working-set (fixing) | **7.5 ms** | **NET SLOWER** — the per-step Python loop over 9,460 cols (~17k swiglpk fix+restore calls) costs ~1–5 ms, exceeding the solve saving |
| deletion, copy+`glp_std_basis`+solve | **423 ms** | dead — `std_basis` forces a COLD solve |
| deletion, copy+del+warm (keep basis) | 0.05 ms | the excluded cols are nonbasic so the basis survives — but it returns the *full* solution unchanged (re-solves nothing) and needed the full solve to seed → **no critical-path win** |

**The wall:** any per-step per-column Python manipulation — fixing (~17k calls) OR
syncing a separate LP's bounds (~14k calls) — costs the same order (~1–5 ms) as the
~3 ms solve saving from fewer columns, so it cancels. v1 measuring *slower* confirms it.
**The planned "deletion for 1.92×" does not survive this architecture.** The P0 1.9×
was a warm-perturb-one-column microbench; a real per-step restriction pays the Python
overhead the microbench omitted.

**v1 as committed is a correctness-valid mechanism but a speed pessimization** (off by
default, so harmless; but not a speedup). It should be kept only as the validated seam
for a faster restriction mechanism, or reverted.

### The two architectures that could still win (neither is "delete columns in Python")
- **(A) Redirect the existing setters to a persistent smaller LP.** The metabolism's
  per-tick setters already call `glp_set_col_bnds` etc. on the full LP in Python. Point
  the solver's `_lp`/`_flows` at a persistent restricted LP during restricted steps so
  those *same* setters write to the smaller LP (excluded reactions become no-ops) and the
  warm solve runs on fewer columns — **no extra per-step manipulation**, so it dodges the
  wall. Swap back to the full LP on refresh. Real engineering (mid-run `_lp` swap, flux
  read-back remap, structural rebuild on refresh, retry/relaxation path), ceiling ~9%
  overall (FBA ≈ 18% of the step, ~2× on it).
- **(B) Parallelism — hide the 6.3 ms solve, don't shrink it.** Pipeline the metabolism
  FBA: compute step *t*'s solve on another core concurrently with step *t*'s other
  processes, applying fluxes with a 1-step lag. Removes the whole solve from the critical
  path (bigger potential than ~9%), at the cost of a 1-step lag whose phenotype effect the
  equivalence gate must clear. This is the real home for "use vivarium's parallelization."

## Prototype (B) result (executed): DEAD — the 1-step lag breaks the phenotype

(B) pipelines the FBA off the critical path by applying step *t*'s solve at step *t+1*
(a 1-step lag). Two sub-results:
- **The concurrency IS achievable.** `swiglpk`'s `glp_simplex` holds the GIL
  (`gil_test.py`: overlap ~0), BUT calling `glp_simplex` via **ctypes** on the same LP
  pointer releases the GIL (`ctypes_gil_test.py`: ctypes obj == swiglpk obj; concurrent
  1.18 ms < sequential 1.94 ms). So a background thread CAN overlap the solve — no
  multiprocessing needed. Elegant, and it works.
- **But the lag is biologically fatal.** Measured the 1-step lag's phenotype FIRST,
  synchronously (`lag_gate.py`, 5 seeds × 200 s), before building any threading:
  dry_mass **+12.7% (622σ)**, protein_frac −14.2%, rna_frac −9.1%, growth_rate +1557% —
  all FAIL, with a flood of "negative amino acid target" warnings. The metabolism FBA is
  too tightly coupled to AA supply/demand and the rest of the cell; lagging its fluxes by
  even 1 s diverges. **(B) is dead** regardless of the (working) concurrency unlock.

## Prototype (A) result (executed): real 2.29× on the solve, but gated behind persistent-R surgery

`persist_R_proto.py` first gave a bogus 128× — R was solving a STALE problem because
`update_homeostatic_targets` runs every step and calls `setFlowMaterialCoeff` →
`glp_set_mat_row`, mutating MATRIX coefficients (not just bounds), which the bound-only
sync missed; R's old basis stayed optimal → 0 iterations. Caught it (kinetic Δ=0.325 +
0.05 ms were the tells).

`persist_R_proto2.py` (faithful: R gets the current matrix+bounds, warm-starts from
**R's own persistent basis**, so it re-optimizes for real):

| | median solve | |
|---|---|---|
| full warm | 6.49 ms | baseline |
| R warm re-solve | **2.83 ms** | **2.29×**, real work, obj Δ vs full = 7e-4 (same optimum) |

**(A) is real: 2.29× on the solve** (~6–7% overall — solve is ~15% of the step, run on
9/10 steps). **But the easy implementation is a wash:** rebuilding R each step via
copy+delete costs ~3.5 ms, and 3.5 + 2.83 ≈ 6.3 ms ≈ full 6.49 ms. The win needs a
**truly persistent R** with the metabolism's per-tick setters redirected to write deltas
(bounds, objective, AND the `setFlowMaterialCoeff` matrix updates) into R's own remapped
column layout — NetworkFlowGLPK surgery: mid-run solver swap, R-layout
`_flow_locations`/`_coeff_arrays`, excluded-reaction skip (the setter currently *raises*),
flux read-back remap, refresh rebuild, retry/relaxation path. Real, risky engineering for
~6–7% overall.

## BOTTOM LINE — all FBA-speedup avenues measured

| avenue | result |
|---|---|
| Tier-A memoization | **+4.5%, parity-safe — BANKED** (PR #27) |
| statistical-equivalence gate | **BANKED** infrastructure (made all the above measurable) |
| column reduction (fixing / per-step deletion) | **DEAD** — Python/swiglpk per-step manipulation (~14–17k calls) cancels the fewer-column solve saving; v1 measured *slower* than default |
| (A) persistent-R + setter redirect | **VIABLE but marginal** — real 2.29× on the solve (~6–7% overall), gated behind risky NetworkFlowGLPK surgery; the easy copy-rebuild is a wash |
| (B) pipelined FBA (1-step lag) | **DEAD** — concurrency works (ctypes GIL release) but the lag breaks the phenotype (dry_mass 622σ) |

The metabolism FBA is a **tightly-coupled, critical-path solve** that resists both
reduction (Python overhead) and parallelization (lag breaks biology) in this
architecture. The only remaining positive-EV lever is **(A)**, for ~6–7% at real
engineering cost/risk. Banked wins stand at **~4.5%** (memoization) plus the
equivalence-gate infrastructure. Further speed would come from a different layer
(native/C restriction, or a non-FBA metabolism), not from these levers.

### (superseded) deletion v2 + parallel-refresh idea
1. **Deletion-based restricted LP for the real speedup (1.92× solve).** Keep a
   solver-owned restricted LP (full LP minus excluded columns); same solution as fixing,
   so v1's phenotype validation carries over. The obstacle is that the metabolism's
   per-tick setters address reactions by column, so deletion needs a separate LP whose
   W-columns' bounds/targets are synced from the full LP each step (~700 columns), with
   the full LP kept as the refresh oracle.
2. **Parallel refresh (vivarium step parallelism).** The full-LP refresh oracle is the
   expensive periodic cost. Run it as a *separate vivarium process/step* on another core,
   asynchronously feeding `W` to the fast restricted solve — so the main loop never pays
   the full solve inline. This is where "break the problem into separate small steps"
   fits: not splitting the LP (dense coupling defeats that), but decoupling the *refresh*
   from the *hot solve* across steps. Design: refresh step writes `W` to a shared store;
   restricted solver reads the latest `W`; staleness bounded by the refresh period.
3. **Policy tuning:** refresh period (10 worked; longer = faster, more drift — sweep
   against the gate), eviction, warm `W` seeding from catalyst/kinetic signals.
4. **Full gate before shipping v2:** 8 seeds × 350 s across every target medium
   (minimal/with_aa/acetate; add anaerobic/succinate once their bundles exist) + an
   end-to-end speed benchmark.
1. **Prototype the column-generation loop (the P0-equivalent for this design):** on a
   live step, solve on `W` = recently-active reactions, price the excluded columns
   against the duals, add improving ones, re-solve. Verify (a) the restricted+priced
   optimum MATCHES the full-LP objective/fluxes (exactness), and (b) restricted-solve
   + pricing wall-time beats the full solve. This is the gate on the whole approach —
   measure before building, exactly as P0/P1 did. Main unknown: the reduced-cost
   computation on this homeostatic/kinetic-deviation objective (pseudo-reactions,
   deviation vars) — get the objective/constraint bookkeeping right.
2. **Working-set policy:** seed `W` (initial active set + catalyst-present + kinetic),
   admission (forced-zero drop = tier 1 always; tier-2 via pricing), and eviction
   (drop reactions nonbasic with unfavorable reduced cost for > K steps, bounded size).
3. **Wire `MetabolismWorkingSet`** as an opt-in backend (the `MetabolismHighs` /
   `_resolve_step_overrides()` seam). Default stays the full GLPK LP → parity
   untouched.
4. **Validate:** exact mode → the bit-for-bit parity gate (should stay green by
   construction); sampled/lazy mode → the equivalence gate per medium.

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
