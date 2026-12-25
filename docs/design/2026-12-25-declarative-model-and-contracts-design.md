# Declarative mathematical modeling + method-true contracts — design

**Status:** proposed (awaiting approval) · **Author:** Eran · **Date:** 2026-12-25
**Repo:** viva-ecoli-core · **Pilot branch:** `declarative-tcs`

## Intent & why

Move viva-ecoli-core's processes from imperative, hand-coded update loops toward a
**declarative** form in which each process is stated as its *true mathematical
method* — stoichiometry plus a symbolic rate law, not a bespoke Python kernel —
leaning on standard modules that sit close to the math. Each process carries a
**contract that pins the method** (the equations, symbols, assumptions,
pre/post-conditions), not the implementation.

The payoff, and the reason this is worth doing: a single **model file** that reads
as the mathematics, is portable across simulation engines, and **compiles** down to
a process-bigraph composite with named modules. The driver is **reproducibility** —
a model whose definition is the math, auditable and re-runnable, rather than a
pile of imperative code whose behavior only emerges at runtime.

## Decisions already taken (this conversation)

1. **Re-anchor, don't preserve bit-for-bit parity (option B).** The declarative
   form is a *mathematically faithful* model and becomes a **new reference**; it is
   not required to reproduce vEcoli's exact arithmetic. Bit-for-bit portability
   across engines is impossible anyway (different solvers, different roundoff), so
   insisting on it would defeat the portability goal. The vEcoli delta becomes a
   *measured* quantity (exactly as the 3-way comparison card already treats it).
2. **pbg-native declarative format.** The model file is a math-first typed
   process-bigraph spec (symbols + reactions + symbolic rate laws + stoichiometry +
   a contract), portable across pbg runtimes/module sets. Export to foreign standard
   formats (SBML/MathML via the already-present `libsbml`) is a **later** portability
   proof, out of scope for the pilot.
3. **Symbolic rate-law expressions** are the chosen representation (see Approaches),
   with a recognized-family tag (`mass_action`, `michaelis_menten`, `hill`) as an
   *optimization* hint, not the primary form.
4. **Pilot on the two-component system (TCS)** process, then generalize.

## Goals

- A **declarative model-file schema** for a reaction-ODE process: symbols (with
  units), species, reactions (stoichiometry + symbolic rate-law expression),
  parameters, and the method contract. Pure data + math expressions; **no process
  code** in the file.
- A **compiler** `model-file → pbg Step` that: parses the symbolic rate laws into a
  numeric RHS, **auto-derives the Jacobian** (replacing the hand-written
  `rates_jac_fn`), binds a standard `scipy.solve_ivp` reaction-ODE solver module, and
  emits a Step whose config references that module by name.
- A **method-true contract** per process, built on the existing
  `bigraph_schema.ProcessContract` (`math`, `symbols`, `assumptions`, `references`,
  `predicates`/`conditions`), **checkable** at run boundaries: requires y₀ ≥ 0 and S
  well-formed; ensures per-moiety mass conservation and y ≥ 0.
- **TCS re-expressed** as a model file that round-trips through the compiler and runs
  in the baseline composite, producing the same *qualitative* phenotype (phosphotransfer
  signaling), with the vEcoli/old-TCS delta measured, not asserted zero.
- A **re-anchoring protocol**: regenerate the affected goldens from the declarative
  model and record the delta vs the previous (vEcoli-parity) TCS as an audit artifact.

## Non-goals (pilot)

- Converting all ~55 processes (pilot proves the pattern on one).
- Foreign-format export (SBML/Tellurium) — the format is pbg-native; libsbml export
  is a later milestone.
- Replacing the metabolism/FBA path (that reuses cobra/viva_cobra under a separate
  effort).
- Taking a dependency on `viva-reaction-transport` (see Reuse).

## Anti-goals (would make this a failure even if it "works")

- A model file that still needs viva-ecoli-core code to interpret its rate laws (then
  it is not engine-portable — the whole point).
- A contract that restates the implementation rather than the method (prose copied
  from the code, not the equations).
- Silent numeric re-anchoring: changing the goldens without recording and surfacing
  the delta.
- Inventing a reaction-ODE kernel or a contract mechanism that already exists in the
  ecosystem (sympy, scipy, `bigraph_schema.ProcessContract`).

## Constraints (binding)

- **Cache-version discipline.** `library/cache_version.py::INPUT_FILES` are hashed
  into `inputs_hash`. TCS is *not* currently an INPUT_FILE; adding a declarative
  model file + compiler must not silently fold new source into `inputs_hash` without
  intent. If the compiled TCS config changes the sim_data→config path, that is a
  deliberate re-anchor, recorded.
- **No AI attribution** in commits/PRs. Author as Eran.
- **Worktree discipline.** All work in `viva-ecoli-core--declarative-tcs`; canonical
  checkout stays read-only.
- **Re-anchoring is explicit.** Any golden regenerated from the declarative model
  ships with an audit note (old vs new, per-axis delta).

## Approaches considered

**1. Data-parameterized reactions.** Model file = reactions as stoichiometry rows +
rate-law *family* tag + constants. Pure data. *Rejected as primary:* only supported
families expressible; rate laws outside a family (common across the 55 processes)
cannot be written — fails the "full model as math" goal.

**2. Symbolic rate-law expressions (CHOSEN).** Each reaction carries its rate law as
a symbolic expression over named symbols (sympy/MathML-style) + stoichiometry. A
standard symbolic module parses it into the ODE RHS and **auto-derives the
Jacobian**. The expression *is* the math; engine-neutral; reads as pure math; needs
no viva code to interpret. Family tag kept as an optimization. *Cost:* sympy
dependency (already installed) and expression evaluation (`lambdify`, cached).

**3. Keep callable rate laws, formalize only the contract.** Least change; but the
rate law stays an opaque callable resolved via `function_registry`, so the model file
is not self-describing — contradicts option B and the portability goal. Rejected.

## Architecture

```
model/tcs.yaml                         bigraph_schema
┌───────────────────────────┐          ┌──────────────────────┐
│ symbols:  {name,unit,desc}│          │ ProcessContract      │
│ species:  [...]           │  compile │   math, symbols,     │
│ reactions:                │ ───────▶ │   assumptions,       │
│   - stoich: {sp: coeff}   │          │   predicates (req/ens)│
│     rate:  "k_f*HK*ATP-…" │          └──────────┬───────────┘
│ parameters: {k_f: …}      │                     │ attached to
│ contract:  {req, ens, …}  │          ┌──────────▼───────────┐
└───────────────────────────┘          │ pbg Step (TCS)       │
         │ sympy.lambdify + jacobian    │  config:             │
         ▼                              │   stoich_matrix_full │
  numeric RHS f(t,y), J(t,y)  ───────▶  │   solver: "<module>" │
                                        │   contract: <dict>   │
                                        └──────────────────────┘
```

- **Model file** (`model/tcs.yaml`, or `.json`): symbols (with units), species,
  reactions (stoichiometry + symbolic rate string), parameters, contract. The single
  source of truth; readable as the math.
- **Compiler** (`viva_ecoli_core/declarative/compile.py`): loads the file, assembles
  the stoichiometry matrix S (arbitrary integer entries — *not* reaction-transport's
  {-1,0,+1} limit), `sympy.sympify` + `lambdify` each rate law into `rates_fn(y,t)`,
  `sympy`-differentiate for `rates_jac_fn(y,t)`, and emit a pbg Step config
  (`stoich_matrix_full`, a named solver module, the contract dict). This replaces the
  opaque `rates_fn`/`rates_jac_fn` callables and drops `moleculesToNextTimeStep`.
- **Solver module**: a standard reaction-ODE integrator (`scipy.solve_ivp` with the
  existing stiff cascade + negative-halving), registered under a name the config
  references (the module is the only code the engine runs; the file stays data).
- **Contract**: a `bigraph_schema.ProcessContract` instance — `math` states
  `dy/dt = S·r(y)`; `symbols` the legend (lifted from TCS's existing prose);
  `predicates` the checkable requires/ensures. Validated at the process boundary.

## TCS pilot — concrete scope

TCS today (`processes/two_component_system.py`, 302 lines): a `Step` whose
`_solve_ode` integrates `deriv(t,y) = stoich_full @ rates_fn(y,t)` with a
`solve_ivp` method cascade, converts counts↔concentrations (`y = counts/(V·N_A)`),
maps back to integer count changes, and checks mass availability (no allocator).
`rates_fn`/`rates_jac_fn` are opaque callables from sim_data; `moleculesToNextTimeStep`
is the legacy fallback.

Pilot deliverables:
1. `model/tcs.yaml` expressing the phosphotransfer reactions as symbolic rate laws +
   stoichiometry + parameters + contract.
2. The compiler emitting a TCS Step config from it.
3. The TCS `Step` reading its `rates_fn`/`rates_jac_fn`/`stoich_full` from the
   compiled artifact instead of sim_data callables; `moleculesToNextTimeStep` removed.
4. A `ProcessContract` attached and checked.
5. Re-anchoring audit: run the baseline composite with the declarative TCS, record
   the per-axis delta vs the prior TCS, regenerate the affected goldens, ship the
   audit note.

## Reuse inventory

| Need | Reuse | Note |
|---|---|---|
| Symbolic rate law + Jacobian | **sympy 1.14** (installed) | `sympify`/`lambdify`/`diff` |
| ODE integration | **scipy.solve_ivp** (in use) | keep the stiff cascade |
| Method contract | **bigraph_schema.ProcessContract** | `math`/`symbols`/`predicates` |
| Foreign-format export (later) | **libsbml 5.22** (installed) | MathML round-trip proof |
| FBA/metabolism (later) | **cobra / viva_cobra** | separate effort |
| Reaction-ODE engine shape | **viva-reaction-transport** `ModelSpec` | *align* to its `dy/dt=S@v` + pbg packaging; do **not** depend (0.0.1 scaffold, {-1,0,+1} stoichiometry, kernel-not-symbolic). Converge later. |

## Open questions for the plan (not blockers)

- **Model-file format**: YAML vs JSON. (Lean YAML for human authoring; the compiled
  pbg config is JSON regardless.)
- **Where compiled TCS params come from**: today sim_data supplies the rate
  callables. Does the model file *replace* that sim_data path for TCS, or sit beside
  it? (Replace, under option B — the file is the source of truth. Confirm.)
- **Contract enforcement level**: validate always, or behind the existing
  `VIVARIUM_WORKBENCH_CONTRACTS` env gate the ecosystem uses?

## Verification plan

- Compiler unit tests: a known reaction set → correct S, RHS, and Jacobian
  (Jacobian checked against sympy and against finite-difference).
- Round-trip: model file → config → run a few steps → emits the expected observables.
- Re-anchoring audit: declarative-TCS baseline run vs prior-TCS, per-axis delta
  recorded; goldens regenerated with the audit note; the full suite green
  (parity-gate tests that depend on the old TCS numbers are re-anchored, not deleted).
- `inputs_hash` change (if any) is intended and documented.
