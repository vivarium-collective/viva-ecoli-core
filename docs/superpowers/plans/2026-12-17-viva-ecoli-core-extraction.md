# viva-ecoli-core Phase 1 (Extraction + Parity Gate) Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Carve the pure simulator (processes, steps, engine composites incl. colony/population, library, types, ParCa) out of `source-engine` into a new private `viva-ecoli-core` repo with zero numeric change, gated by a self-referential parity signature.

**Architecture:** Approach B — a fresh repo populated by one copy-forward import commit, import path `source-engine` → `viva_ecoli_core`. Engine code imports no research content; the few guarded cross-cut hooks become either internalized structural modules or registration seams filled downstream. A deterministic deep-state **signature** of `ecoli_baseline`/`ecoli_colony` is frozen as a committed golden and checked as a blocking CI gate. `viva-ecoli-studies` repoints its engine extra at the new core.

**Tech Stack:** Python, process-bigraph / bigraph-schema, numpy>=2 + cython build (setuptools>=68), pytest, GitHub Actions. ParCa reads `ecoli-sources`.

**Spec:** `docs/superpowers/specs/2026-12-17-viva-ecoli-core-extraction-design.md`

## Global Constraints

- Package import path is `viva_ecoli_core`. **No `source-engine` import survives in engine code** (enforced by a test).
- `ecoli-sources` pinned at `rev 86607c4dff73f56a33844bf4941804827d14a190`.
- `scipy>=1.14,<1.17` — the authoritative pin copied verbatim from `source-engine/pyproject.toml` (ParCa interpolate/pickle portability; `scipy.interpolate` refactors and `array_api_compat` removal break ParCa pickles above the cap). The frozen golden must be captured in an env honoring this pin and record the exact scipy version in its metadata.
- `numpy>=2,<2.5` (runtime; the parity goldens are bit-sensitive to numpy — captured on 2.4.6), build backend `setuptools>=68` + `cython`.
- Public API mirrors `source-engine/__init__.py`: `build_composite`, `build_core`, `register_types`.
- Parity = **gate, not cage**: the committed golden changes only via a deliberate, explained commit; the gate never auto-updates.
- **No co-installation** of `source-engine` and `viva_ecoli_core` in one interpreter (global-registry name collision). The golden is a *captured artifact*, generated from `source-engine` in a separate environment.
- Repo is **private** for now.
- Working discipline: never commit in a canonical `~/code/<repo>` checkout — use a dedicated worktree; copy source from a pinned `source-engine` commit, not the live working tree. **No AI attribution** in commits/PRs. Squash-merge. Never auto-merge.

## Review Focus

- **Clean-engine invariant:** `build_composite("ecoli_baseline")` must construct and run with **no research content installed** — Task 3 test.
- **No silent `source-engine`/`scripts.*` import:** any engine module still importing `source-engine`, `scripts.run_comparison_ensemble`, or `source-engine.perturbations` must fail an explicit guard — Task 3 test.
- **Opt-in hooks off the gated path:** with `match_simdata`/`perturbations` unset (the default), baseline numerics are identical to `source-engine` — Task 4 golden captures the default path; Task 3 test asserts the hooks are unset in the gated config.
- **Missing/mismatched ParCa bundle at gate time:** the gate must error clearly (not silently pass with an empty/degraded state) — Task 4 test.
- **Co-installation collision:** importing both packages raises "ambiguous architecture name" rather than silently shadowing — Task 5 test (guard/doc), since the gate env must never install both.

---

### Task 1: Scaffold the private `viva-ecoli-core` repo

**Files:**
- Create: `viva-ecoli-core/pyproject.toml`
- Create: `viva-ecoli-core/viva_ecoli_core/__init__.py` (placeholder)
- Create: `viva-ecoli-core/README.md`, `viva-ecoli-core/AGENTS.md` (pointer), `viva-ecoli-core/LICENSE`
- Create: `viva-ecoli-core/.github/workflows/ci.yml` (skeleton: install + import smoke)
- Test: `viva-ecoli-core/tests/test_scaffold.py`

**Interfaces:**
- Produces: an installable package `viva_ecoli_core` importable as an empty shell; `pyproject.toml` with name `viva-ecoli-core`, the Global-Constraints deps/pins, and `[project.scripts]` `viva-ecoli-core-parca = "viva_ecoli_core.cli.parca:main"`, `viva-ecoli-core-colony = "viva_ecoli_core.cli.colony:main"` (targets land in Task 2).

- [ ] **Step 1: (done by controller at setup) local repo exists.** `~/code/viva-ecoli-core` is a fresh local git repo (not a worktree of `source-engine`) with the spec + plan committed under `docs/superpowers/`. The GitHub org remote + first push are **deferred to Task 5** (the first outward action, confirmed then). Implementer: do Steps 2–6 only.
- [ ] **Step 2: Write `pyproject.toml`.** Copy `source-engine`'s `[build-system]`, engine `dependencies` (drop research-only ones), engine `[project.optional-dependencies]` (`dev`, `ray`, `perf`, `structural`; drop `report`), the `ecoli-sources` pin and `scipy<1.18` cap verbatim, set `name = "viva-ecoli-core"`, `[tool.setuptools.packages.find]` include `viva_ecoli_core*`, and the two console scripts above.
- [ ] **Step 3: Write placeholder `viva_ecoli_core/__init__.py`** exposing `__all__ = ["build_composite", "build_core", "register_types"]` with `NotImplementedError` stubs (real bodies arrive by copy in Task 2).
- [ ] **Step 4: Write the failing test** `tests/test_scaffold.py::test_package_imports` asserting `import viva_ecoli_core` succeeds and `viva_ecoli_core.__all__ == ["build_composite", "build_core", "register_types"]`.
- [ ] **Step 5: Run** `pip install -e .` then `pytest tests/test_scaffold.py -v`. Expected: PASS.
- [ ] **Step 6: Commit** (`chore: scaffold viva-ecoli-core package`).

---

### Task 2: Copy-forward the engine source + rename import path (the import commit)

**Files (copied from a pinned `source-engine` commit, then renamed into `viva_ecoli_core/`):**
- Copy IN: `processes/` (incl. `processes/parca/`), `steps/`, `types/`, `library/`, `core.py`, `__init__.py` (real bodies), `cache.py`, `cell_shape.py`, `bridge.py`, `colony.py`, `pbg_source-engine/`, the engine subset of `cli/` (`parca.py`, `colony.py`), and the engine composites in `composites/`: `ecoli_baseline.py`, `_helpers.py`, `ecoli_colony.py`, `ecoli_population.py`, `parca.py`, `parca_prep.py`, `store_groups.py`, `vecoli.py`, `__init__.py`.
- **Not copied (fold out with studies):** `composites/ecoli_millard*`, `ecoli_distilled*`, `_distilled_state.py`, `_millard_helpers.py`, `ecoli_structural.py`, reactor/pdmp/lineage variants; `comparison/`, `validation/`, `visualizations/`, `perturbations/`, `inference/`, `structural/`, `dashboard_sources.py`, `workbench_viewers.py`, `workflow/`.
- Test: `viva-ecoli-core/tests/test_build_engine.py`

**Interfaces:**
- Consumes: Task 1's package shell.
- Produces: real `viva_ecoli_core.build_composite(name, config=None, core=None)`, `build_core()`, `register_types()`; constructible generators `"ecoli_baseline"`, `"ecoli_colony"`, `"ecoli_population"`, `"parca"`.

- [ ] **Step 1: Pin the source.** Record the `source-engine` commit to copy from: `git -C ~/code/source-engine rev-parse origin/main`. Copy the IN paths into `~/code/viva-ecoli-core/viva_ecoli_core/`.
- [ ] **Step 2: Rename the import path.** Rewrite `source-engine` → `viva_ecoli_core` and `pbg_source-engine` → `viva_ecoli_core._pbg` across copied files (imports, string module paths, `TOPOLOGY`/`NAME` registrations unaffected). Leave the `scripts.*`/`perturbations` cross-cut imports for Task 3.
- [ ] **Step 3: Write the failing test** `tests/test_build_engine.py::test_build_baseline_and_colony`:
```python
import viva_ecoli_core as vec
def test_build_baseline_and_colony():
    for name in ("ecoli_baseline", "ecoli_colony", "ecoli_population"):
        doc = vec.build_composite(name)
        assert doc  # constructs without error
```
- [ ] **Step 4: Run** `pytest tests/test_build_engine.py -v`. Expected: initially FAIL on residual `source-engine`/`scripts` imports.
- [ ] **Step 5: Fix import/packaging fallout** (package-data globs for ParCa overrides, cython `build_ext`, any missed rename) until the composites construct. Do **not** silence a missing research import by stubbing numerics — those are Task 3.
- [ ] **Step 6: Run** `pytest tests/test_build_engine.py -v`. Expected: PASS.
- [ ] **Step 7: Commit** (`feat: import source-engine engine as viva_ecoli_core`).

---

### Task 3: Clean the engine — reclassify forced deps, sever genuine research imports, prune the cache fingerprint

> **Reshaped after Task 2's review.** Task 2 proved the module-level imports I had mislabelled "research" (`workflow/`, `_distilled_state.py`, `colony_emitter.py`, `colony_field_exchange.py`, `visualizations/colony_growth_gif.py`, `trust.py`, `cli/build_cache.py`) are genuinely required by the engine load path (baseline/colony/population/parca_prep/vecoli/bridge/core). **They are RECLASSIFIED as engine and stay — do NOT sever them.** What remains to clean is (a) the genuinely-research *leaf* imports, (b) broken references to modules that didn't come over, and (c) the stale cache fingerprint that forces the cache-verify skip.

**Files:**
- Create: `viva_ecoli_core/_compare/__init__.py` + `config_adapter` (engine-needed by `vecoli.py`); add `report_cards` only if a `build_composite` path needs it, else leave `core.py`'s registration guarded-absent.
- Modify: `viva_ecoli_core/composites/ecoli_baseline.py` (`scripts.run_comparison_ensemble` `match_simdata` path → registration seam), `viva_ecoli_core/core.py` (`scripts._compare` report-card reg → `_compare` or guarded-absent) + perturbation hook seam, `viva_ecoli_core/composites/vecoli.py` (`scripts._compare.config_adapter` → `viva_ecoli_core._compare`), `viva_ecoli_core/workflow/parca_study.py` (broken `scripts._compare`/`runscripts` refs at ~230,258-260 → guard/remove/internalize), `viva_ecoli_core/library/cache_version.py` (prune `INPUT_FILES`), `tests/conftest.py` + `tests/test_build_engine.py` (de-hardcode the bundle path; coordinate skip-removal).
- Test: `viva-ecoli-core/tests/test_clean_engine.py`

**Interfaces:**
- Consumes: Task 2's engine (HEAD 1035f62).
- Produces: `viva_ecoli_core._compare` (engine-needed helpers, at least `config_adapter`); registration seams `register_match_simdata_hook(core, fn)` / `register_perturbation_hook(core, fn)` that `build_core` invokes if present and that default to no-op; a pruned `INPUT_FILES` so `verify_cache_version` passes on files that exist.

- [ ] **Step 1: Write the failing tests** `tests/test_clean_engine.py`:
```python
import sys, viva_ecoli_core as vec

def test_no_foreign_imports():
    # workflow.* etc. are viva_ecoli_core engine modules now — NOT flagged.
    # The forbidden prefixes are the un-extracted repos/paths.
    for m in list(sys.modules):
        assert not m.startswith(("source-engine", "scripts.", "runscripts")), m

def test_builds_with_no_research_content():
    assert vec.build_composite("ecoli_baseline") is not None
    _ = vec.build_core()

def test_opt_in_hooks_off_by_default():
    # assert BOTH hooks unset on the default baseline config, read via the
    # engine's real config accessor (confirm the accessor in the copied code).
    cfg = vec.default_baseline_config()   # use the REAL accessor name
    assert not cfg.get("match_simdata") and not cfg.get("perturbations")
```
> Replace `default_baseline_config()` with the engine's actual accessor — a meaningful BOTH-unset assertion is required (not the illustrative `or`).
- [ ] **Step 2: Run** `pytest tests/test_clean_engine.py -v`. Expected: FAIL (`scripts.`/`runscripts` still reachable; hook assertion not yet meaningful).
- [ ] **Step 3: Sever the genuine-research leaf imports.** `ecoli_baseline.py`'s `scripts.run_comparison_ensemble` (`match_simdata`) and the `perturbations` overlay → `register_match_simdata_hook`/`register_perturbation_hook`, default no-op (these are opt-in and off the default/gated path). Repoint `vecoli.py` at `viva_ecoli_core._compare.config_adapter`. Fix `workflow/parca_study.py`'s broken `scripts._compare`/`runscripts` refs (guard, remove, or internalize the needed member). Decide `core.py`'s report-card registration by import graph (internalize if a `build_composite` path needs it; else guarded-absent).
- [ ] **Step 4: Prune the cache fingerprint.** In `library/cache_version.py`, remove `INPUT_FILES` entries for dropped composites (`ecoli_time_varying_env`, `ecoli_single_cell`, `ecoli_lineage`, `ecoli_millard`, `ecoli_distilled`, `ecoli_structural`) and for the unshipped `models/parca/parca_state.pkl.gz`, so `verify_cache_version` passes on files present in this repo. **Ruling:** the ParCa blob stays unshipped (its provisioning is Phase 2); the Phase-1 parity golden (Task 4) compares simulation VALUES, not bundle identity. Once `INPUT_FILES` is clean, remove `VIVA_ECOLI_CORE_SKIP_CACHE_VERIFY` from the tests (coordinate with Task 4 so the golden run verifies the cache it actually uses).
- [ ] **Step 5: De-hardcode the test bundle path.** `tests/test_build_engine.py`/`conftest.py` must not hardcode `/Users/eranagmon/code/source-engine/out/cache` (it passes vacuously elsewhere). Resolve it via an env var (e.g. `VIVA_ECOLI_SIMDATA_CACHE`) with a skip-marker when unset, so the suite is honest on CI/other machines.
- [ ] **Step 6: Run** `pytest tests/test_clean_engine.py tests/test_build_engine.py -v`. Expected: PASS (composites still build/run; no `scripts`/`runscripts`/`source-engine` modules imported; hooks unset).
- [ ] **Step 7: Commit** (`refactor: clean engine — sever research leaves, prune cache fingerprint`).

---

### Task 4: Capture the frozen golden + port the self-referential parity gate

**Files:**
- Create: `viva-ecoli-core/tests/goldens/ecoli_baseline.signature.json`, `ecoli_colony.signature.json` (committed small artifacts).
- Create: `viva_ecoli_core/_compare/parity.py` exposing `signature(doc_or_state) -> dict` and `check_parity(name, golden_path, *, seed, condition, n_steps) -> None` (ported faithfully from `scripts/parity_check.py`). **Port BOTH of `parity_check.py`'s checks:** (1) the null-emitter deep **signature** compare, and (2) `--build-check` (real-emitter construct, which catches emitter-schema resolve failures the null emitter hides — directly relevant to the Phase-3 units-on-ports work). The golden is captured by **reusing the existing ParCa bundle at `~/code/source-engine/out/cache/{simData.cPickle,sim_data_cache.dill}`** (scipy 1.17.1, within the pin) — no ParCa refit. Note the source script keys its signature off `--seconds` of sim time, not `n_steps`; preserve whichever the script actually uses and record it in the golden metadata.
- Test: `viva-ecoli-core/tests/test_parity_gate.py`

**Interfaces:**
- Consumes: Task 3's clean engine.
- Produces: `check_parity(name, golden_path, *, seed, condition, n_steps, bundle_path=None) -> None` (raises `AssertionError` with a per-leaf diff on mismatch; raises a clear `RuntimeError` if the ParCa bundle — default location or `bundle_path` — is missing/unloadable).

- [ ] **Step 1: Generate the golden in a separate env.** In a `source-engine`-only environment (never co-installed with `viva_ecoli_core`), run the existing `scripts/parity_check.py` signature routine for `ecoli_baseline` and `ecoli_colony` at a fixed `(seed, condition, n_steps)`; write the signatures to the goldens path. Record `(seed, condition, n_steps)` and the source `source-engine` commit in each JSON's metadata.
- [ ] **Step 2: Write the failing test** `tests/test_parity_gate.py`:
```python
from viva_ecoli_core._compare.parity import check_parity
import pytest

def test_baseline_matches_golden():
    check_parity("ecoli_baseline", "tests/goldens/ecoli_baseline.signature.json",
                 seed=0, condition="basal", n_steps=10)  # values from golden metadata

def test_colony_matches_golden():
    check_parity("ecoli_colony", "tests/goldens/ecoli_colony.signature.json",
                 seed=0, condition="basal", n_steps=2)

def test_missing_parca_bundle_errors_clearly(monkeypatch):
    # point the loader at a nonexistent bundle; expect RuntimeError, not a pass
    with pytest.raises(RuntimeError):
        check_parity("ecoli_baseline", "tests/goldens/ecoli_baseline.signature.json",
                     seed=0, condition="basal", n_steps=1, bundle_path="/no/such")
```
- [ ] **Step 3: Run** `pytest tests/test_parity_gate.py -v`. Expected: FAIL (`parity.py` not yet ported).
- [ ] **Step 4: Port `scripts/parity_check.py`** into `viva_ecoli_core/_compare/parity.py` faithfully, preserving the deep-state signature algorithm and tolerance semantics; add the clear-error path for a missing/unloadable bundle.
- [ ] **Step 5: Run** `pytest tests/test_parity_gate.py -v`. Expected: PASS (signatures match today's `source-engine`).
- [ ] **Step 6: Commit** (`feat: self-referential parity gate + frozen goldens`).

---

### Task 5: Publish the private repo + CI (Phase-1 compromise: fast tests in GitHub, parity gate local/pre-merge)

> **Decided with Eran:** repo is **`vivarium-collective/viva-ecoli-core`, PRIVATE**. GitHub CI runs the **fast tests** (import + build smoke + clean-engine/static-AST). The **parity gate is NOT a GitHub blocking check** — the ParCa bundle isn't on a stock runner; the gate runs **locally/pre-merge** (and optionally on the Mac mini) until Phase 2 makes the bundle natively regenerable + CI-cheap. The bundle-dependent tests (`test_parity_gate.py`, and any build test needing sim_data) must **skip gracefully** on a bundle-less runner, never fail.

**Files:**
- Modify: `.github/workflows/ci.yml`
- Create: `docs/parity-gate.md` (how to run the gate locally; re-baseline-only-deliberately rule; no-co-install rule; where the golden came from)
- Test: `tests/test_ci_config.py`

**Interfaces:**
- Consumes: Tasks 1–4 (scaffold, engine, clean-engine, `test_parity_gate.py`).
- Produces: a private GitHub repo with a green CI running the fast suite; the parity gate documented as a local/mini gate.

- [ ] **Step 1: Create the private repo + push.** `gh repo create vivarium-collective/viva-ecoli-core --private`. Push `main` (bootstrap) and `phase1-extraction`. If `gh` auth/org perms fail, STOP and report. (This is the authorized first outward action.)
- [ ] **Step 2: CI = fast suite.** `ci.yml` installs the package on Python 3.12.12 (scipy `>=1.14,<1.17`, numpy `>=2,<2.5`) and runs `pytest tests`. The bundle-dependent tests skip-with-reason when `VIVA_ECOLI_SIMDATA_CACHE` is unset (as Task 3/4 built them), so CI exercises import + clean-engine + static-AST without a bundle. **If `pip install` is blocked on a GitHub runner by a PRIVATE git dep (e.g. `viva-torch`, `viva-discovery-engine`), STOP and report** — do not hand-hack deps; it's a decision (defer the dep, add auth, or trim).
- [ ] **Step 3: Write `docs/parity-gate.md`** — how to run the gate locally (`VIVA_ECOLI_SIMDATA_CACHE=… pytest tests/test_parity_gate.py`), the golden's provenance (source-engine de5147b @ scipy1.16.3/numpy2.4.6), re-baseline-only-via-deliberate-commit, and the no-co-install rule.
- [ ] **Step 4: Write `tests/test_ci_config.py`** asserting the CI workflow runs `pytest tests` on 3.12.12, and that `docs/parity-gate.md` documents the re-baseline + no-co-install rules. (Do NOT assert a blocking `parity` job — that's deferred to Phase 2.)
- [ ] **Step 5: Run** `pytest tests/test_ci_config.py -v`. Expected: PASS.
- [ ] **Step 6: Open a DRAFT PR** `phase1-extraction` → `main`; confirm the CI fast suite goes green. Do NOT merge (Eran approves merges). Report the PR URL + CI status.
- [ ] **Step 7: Commit** (`ci: fast-suite CI + local parity-gate docs`).

---

### Task 6: Repoint `viva-ecoli-studies` at `viva-ecoli-core` — DEFERRED (Eran, 2026-12-17)

> **Deferred out of this plan.** Scouting found `source-engine` is referenced in **489 files** of `viva-ecoli-studies` (237 Python imports, 54 study/investigation YAML dotted composite paths, and the committed frozen dashboard snapshot that publishes to vivarium-workbench.org) — far beyond a dependency-line repoint. Eran's ruling: close Phase 1 as the extraction + parity gate + published private repo, and do the studies repoint **together with the `source-engine` research fold-in** as a dedicated follow-on project (it will decide compat-alias vs full-rename then). The task text below is retained for that follow-on.

<details><summary>Original Task 6 text (for the follow-on)</summary>

**Files (in a `viva-ecoli-studies` worktree):**
- Modify: `viva-ecoli-studies/pyproject.toml` (engine extra), `workspace.yaml` if it names the engine.
- Test: `viva-ecoli-studies/tests/test_engine_repoint.py`

**Interfaces:**
- Consumes: the published/installable `viva-ecoli-core`.
- Produces: `viva-ecoli-studies` whose `[engine]` extra resolves to `viva-ecoli-core`, with **no** `source-engine` dependency.

- [ ] **Step 1: Create the worktree** off `origin/main` per working discipline.
- [ ] **Step 2: Repoint the `[engine]` extra** from `source-engine` → `viva-ecoli-core` (git dep on the new private repo); remove `source-engine` everywhere in deps. Add a temporary `source-engine`→`viva_ecoli_core` import shim **only** inside studies if any study code imports `source-engine` directly (tracked for removal).
- [ ] **Step 3: Write the test** `tests/test_engine_repoint.py`:
```python
def test_engine_is_core():
    import viva_ecoli_core  # resolves via the engine extra
    import importlib.util
    assert importlib.util.find_spec("source-engine") is None  # source-engine fully dropped
```
- [ ] **Step 4: Run** `pip install -e '.[engine]'` then `pytest tests/test_engine_repoint.py -v` plus the studies' existing smoke suite. Expected: PASS.
- [ ] **Step 5: Commit, push, open PR** (`build: repoint engine extra to viva-ecoli-core`). (Do not merge — Eran approves merges.)

</details>

---

## Notes on deferred work (not in this plan)

Per the spec §7, **folding `source-engine`'s research content into `viva-ecoli-studies` and archiving `source-engine`** is a follow-on, as is **making `viva-ecoli-core` public**. Until the fold-in lands, `source-engine` stays readable-but-frozen as the source of the parity reference.
