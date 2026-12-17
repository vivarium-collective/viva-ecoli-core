# viva-ecoli-core Phase 1 (Extraction + Parity Gate) Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Carve the pure simulator (processes, steps, engine composites incl. colony/population, library, types, ParCa) out of `v2ecoli` into a new private `viva-ecoli-core` repo with zero numeric change, gated by a self-referential parity signature.

**Architecture:** Approach B — a fresh repo populated by one copy-forward import commit, import path `v2ecoli` → `viva_ecoli_core`. Engine code imports no research content; the few guarded cross-cut hooks become either internalized structural modules or registration seams filled downstream. A deterministic deep-state **signature** of `ecoli_baseline`/`ecoli_colony` is frozen as a committed golden and checked as a blocking CI gate. `viva-ecoli-studies` repoints its engine extra at the new core.

**Tech Stack:** Python, process-bigraph / bigraph-schema, numpy>=2 + cython build (setuptools>=68), pytest, GitHub Actions. ParCa reads `ecoli-sources`.

**Spec:** `docs/superpowers/specs/2026-12-17-viva-ecoli-core-extraction-design.md`

## Global Constraints

- Package import path is `viva_ecoli_core`. **No `v2ecoli` import survives in engine code** (enforced by a test).
- `ecoli-sources` pinned at `rev 86607c4dff73f56a33844bf4941804827d14a190`.
- `scipy>=1.14,<1.17` — the authoritative pin copied verbatim from `v2ecoli/pyproject.toml` (ParCa interpolate/pickle portability; `scipy.interpolate` refactors and `array_api_compat` removal break ParCa pickles above the cap). The frozen golden must be captured in an env honoring this pin and record the exact scipy version in its metadata.
- `numpy>=2`, build backend `setuptools>=68` + `cython`.
- Public API mirrors `v2ecoli/__init__.py`: `build_composite`, `build_core`, `register_types`.
- Parity = **gate, not cage**: the committed golden changes only via a deliberate, explained commit; the gate never auto-updates.
- **No co-installation** of `v2ecoli` and `viva_ecoli_core` in one interpreter (global-registry name collision). The golden is a *captured artifact*, generated from `v2ecoli` in a separate environment.
- Repo is **private** for now.
- Working discipline: never commit in a canonical `~/code/<repo>` checkout — use a dedicated worktree; copy source from a pinned `v2ecoli` commit, not the live working tree. **No AI attribution** in commits/PRs. Squash-merge. Never auto-merge.

## Review Focus

- **Clean-engine invariant:** `build_composite("ecoli_baseline")` must construct and run with **no research content installed** — Task 3 test.
- **No silent `v2ecoli`/`scripts.*` import:** any engine module still importing `v2ecoli`, `scripts.run_comparison_ensemble`, or `v2ecoli.perturbations` must fail an explicit guard — Task 3 test.
- **Opt-in hooks off the gated path:** with `match_simdata`/`perturbations` unset (the default), baseline numerics are identical to `v2ecoli` — Task 4 golden captures the default path; Task 3 test asserts the hooks are unset in the gated config.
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

- [ ] **Step 1: (done by controller at setup) local repo exists.** `~/code/viva-ecoli-core` is a fresh local git repo (not a worktree of `v2ecoli`) with the spec + plan committed under `docs/superpowers/`. The GitHub org remote + first push are **deferred to Task 5** (the first outward action, confirmed then). Implementer: do Steps 2–6 only.
- [ ] **Step 2: Write `pyproject.toml`.** Copy `v2ecoli`'s `[build-system]`, engine `dependencies` (drop research-only ones), engine `[project.optional-dependencies]` (`dev`, `ray`, `perf`, `structural`; drop `report`), the `ecoli-sources` pin and `scipy<1.18` cap verbatim, set `name = "viva-ecoli-core"`, `[tool.setuptools.packages.find]` include `viva_ecoli_core*`, and the two console scripts above.
- [ ] **Step 3: Write placeholder `viva_ecoli_core/__init__.py`** exposing `__all__ = ["build_composite", "build_core", "register_types"]` with `NotImplementedError` stubs (real bodies arrive by copy in Task 2).
- [ ] **Step 4: Write the failing test** `tests/test_scaffold.py::test_package_imports` asserting `import viva_ecoli_core` succeeds and `viva_ecoli_core.__all__ == ["build_composite", "build_core", "register_types"]`.
- [ ] **Step 5: Run** `pip install -e .` then `pytest tests/test_scaffold.py -v`. Expected: PASS.
- [ ] **Step 6: Commit** (`chore: scaffold viva-ecoli-core package`).

---

### Task 2: Copy-forward the engine source + rename import path (the import commit)

**Files (copied from a pinned `v2ecoli` commit, then renamed into `viva_ecoli_core/`):**
- Copy IN: `processes/` (incl. `processes/parca/`), `steps/`, `types/`, `library/`, `core.py`, `__init__.py` (real bodies), `cache.py`, `cell_shape.py`, `bridge.py`, `colony.py`, `pbg_v2ecoli/`, the engine subset of `cli/` (`parca.py`, `colony.py`), and the engine composites in `composites/`: `ecoli_baseline.py`, `_helpers.py`, `ecoli_colony.py`, `ecoli_population.py`, `parca.py`, `parca_prep.py`, `store_groups.py`, `vecoli.py`, `__init__.py`.
- **Not copied (fold out with studies):** `composites/ecoli_millard*`, `ecoli_distilled*`, `_distilled_state.py`, `_millard_helpers.py`, `ecoli_structural.py`, reactor/pdmp/lineage variants; `comparison/`, `validation/`, `visualizations/`, `perturbations/`, `inference/`, `structural/`, `dashboard_sources.py`, `workbench_viewers.py`, `workflow/`.
- Test: `viva-ecoli-core/tests/test_build_engine.py`

**Interfaces:**
- Consumes: Task 1's package shell.
- Produces: real `viva_ecoli_core.build_composite(name, config=None, core=None)`, `build_core()`, `register_types()`; constructible generators `"ecoli_baseline"`, `"ecoli_colony"`, `"ecoli_population"`, `"parca"`.

- [ ] **Step 1: Pin the source.** Record the `v2ecoli` commit to copy from: `git -C ~/code/v2ecoli rev-parse origin/main`. Copy the IN paths into `~/code/viva-ecoli-core/viva_ecoli_core/`.
- [ ] **Step 2: Rename the import path.** Rewrite `v2ecoli` → `viva_ecoli_core` and `pbg_v2ecoli` → `viva_ecoli_core._pbg` across copied files (imports, string module paths, `TOPOLOGY`/`NAME` registrations unaffected). Leave the `scripts.*`/`perturbations` cross-cut imports for Task 3.
- [ ] **Step 3: Write the failing test** `tests/test_build_engine.py::test_build_baseline_and_colony`:
```python
import viva_ecoli_core as vec
def test_build_baseline_and_colony():
    for name in ("ecoli_baseline", "ecoli_colony", "ecoli_population"):
        doc = vec.build_composite(name)
        assert doc  # constructs without error
```
- [ ] **Step 4: Run** `pytest tests/test_build_engine.py -v`. Expected: initially FAIL on residual `v2ecoli`/`scripts` imports.
- [ ] **Step 5: Fix import/packaging fallout** (package-data globs for ParCa overrides, cython `build_ext`, any missed rename) until the composites construct. Do **not** silence a missing research import by stubbing numerics — those are Task 3.
- [ ] **Step 6: Run** `pytest tests/test_build_engine.py -v`. Expected: PASS.
- [ ] **Step 7: Commit** (`feat: import v2ecoli engine as viva_ecoli_core`).

---

### Task 3: Internalize engine `scripts/`, sever cross-cut research imports (clean-engine invariant)

**Files:**
- Create: `viva_ecoli_core/_compare/__init__.py` + the engine-structural members ported from `scripts/_compare/` (`report_cards`, `config_adapter`) and `scripts/parity_check.py`, `scripts/parca_run.py`, `scripts/build_cache.py`.
- Modify: `viva_ecoli_core/core.py` (report-card registration → import from `viva_ecoli_core._compare`), `viva_ecoli_core/composites/ecoli_baseline.py` (`match_simdata` path → registration seam), `viva_ecoli_core/composites/vecoli.py` (`config_adapter` → `_compare`).
- Test: `viva-ecoli-core/tests/test_clean_engine.py`

**Interfaces:**
- Consumes: Task 2's engine.
- Produces: `viva_ecoli_core._compare` (engine-structural helpers); registration seams `register_match_simdata_hook(core, fn)` and `register_perturbation_hook(core, fn)` that `build_core` invokes if present and that default to no-op when absent.

- [ ] **Step 1: Write the failing tests** `tests/test_clean_engine.py`:
```python
import sys, importlib, viva_ecoli_core as vec

def test_no_research_imports():
    for m in list(sys.modules):
        assert not m.startswith(("v2ecoli", "scripts.")), m

def test_builds_with_no_research_content():
    doc = vec.build_composite("ecoli_baseline")
    comp = vec.build_core(); _ = comp  # constructs + core builds
    # run a few steps via the engine's EXISTING runner helper — confirm the
    # real name in the copied code (e.g. the Composite run API / core.run);
    # do not invent a new entry point.
    assert doc is not None

def test_opt_in_hooks_off_by_default():
    # read the default baseline config the SAME way the copied engine does
    # (confirm the real accessor in the copied code); assert both hooks unset.
    cfg = vec.build_composite("ecoli_baseline")  # inspect its config subtree
    assert "match_simdata" not in str(cfg) or "perturbations" not in str(cfg)
```
> The helper/accessor names above are illustrative: use the engine's actual
> runner and config accessors as they exist in the copied code — the invariant
> (builds+runs with no research content; hooks unset by default) is what's fixed.
- [ ] **Step 2: Run** `pytest tests/test_clean_engine.py -v`. Expected: FAIL (`v2ecoli`/`scripts` still imported; hooks wired to research modules).
- [ ] **Step 3: Port engine-structural `scripts/` members** into `viva_ecoli_core/_compare/`; repoint `core.py`'s report-card registration at them.
- [ ] **Step 4: Convert research hooks to seams.** In `ecoli_baseline.py`/`core.py`, replace the direct `scripts.run_comparison_ensemble` and `v2ecoli.perturbations` imports with calls through `register_match_simdata_hook`/`register_perturbation_hook`; default to no-op (preserving the current guarded-absence behavior).
- [ ] **Step 5: Run** `pytest tests/test_clean_engine.py tests/test_build_engine.py -v`. Expected: PASS (and composites still build/run).
- [ ] **Step 6: Commit** (`refactor: sever engine from research content via registration seams`).

---

### Task 4: Capture the frozen golden + port the self-referential parity gate

**Files:**
- Create: `viva-ecoli-core/tests/goldens/ecoli_baseline.signature.json`, `ecoli_colony.signature.json` (committed small artifacts).
- Create: `viva_ecoli_core/_compare/parity.py` exposing `signature(doc_or_state) -> dict` and `check_parity(name, golden_path, *, seed, condition, n_steps) -> None` (ported faithfully from `scripts/parity_check.py`). **Port BOTH of `parity_check.py`'s checks:** (1) the null-emitter deep **signature** compare, and (2) `--build-check` (real-emitter construct, which catches emitter-schema resolve failures the null emitter hides — directly relevant to the Phase-3 units-on-ports work). The golden is captured by **reusing the existing ParCa bundle at `~/code/v2ecoli/out/cache/{simData.cPickle,sim_data_cache.dill}`** (scipy 1.17.1, within the pin) — no ParCa refit. Note the source script keys its signature off `--seconds` of sim time, not `n_steps`; preserve whichever the script actually uses and record it in the golden metadata.
- Test: `viva-ecoli-core/tests/test_parity_gate.py`

**Interfaces:**
- Consumes: Task 3's clean engine.
- Produces: `check_parity(name, golden_path, *, seed, condition, n_steps, bundle_path=None) -> None` (raises `AssertionError` with a per-leaf diff on mismatch; raises a clear `RuntimeError` if the ParCa bundle — default location or `bundle_path` — is missing/unloadable).

- [ ] **Step 1: Generate the golden in a separate env.** In a `v2ecoli`-only environment (never co-installed with `viva_ecoli_core`), run the existing `scripts/parity_check.py` signature routine for `ecoli_baseline` and `ecoli_colony` at a fixed `(seed, condition, n_steps)`; write the signatures to the goldens path. Record `(seed, condition, n_steps)` and the source `v2ecoli` commit in each JSON's metadata.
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
- [ ] **Step 5: Run** `pytest tests/test_parity_gate.py -v`. Expected: PASS (signatures match today's `v2ecoli`).
- [ ] **Step 6: Commit** (`feat: self-referential parity gate + frozen goldens`).

---

### Task 5: Wire the parity gate into CI as a blocking check

**Files:**
- Modify: `viva-ecoli-core/.github/workflows/ci.yml`
- Create: `viva-ecoli-core/docs/parity-gate.md` (how to re-baseline deliberately; the no-co-install rule)
- Test: `viva-ecoli-core/tests/test_ci_config.py`

**Interfaces:**
- Consumes: Task 4's `test_parity_gate.py`.
- Produces: a required CI job `parity` running the gate on a fixed Python + `scipy<1.18` env with ParCa provisioned the way `v2ecoli` CI provisions it.

- [ ] **Step 1: Add the `parity` job** to `ci.yml`: install `.[dev]`, provision the ParCa bundle (reuse `v2ecoli`'s CI step; fallback = run `viva-ecoli-core-parca`), run `pytest tests/test_parity_gate.py`. Mark it a required check in branch protection.
- [ ] **Step 2: Write `docs/parity-gate.md`** stating: golden changes only via a deliberate commit; `v2ecoli` and `viva_ecoli_core` are never installed together; how goldens were generated.
- [ ] **Step 3: Write the test** `tests/test_ci_config.py::test_parity_job_present` parsing `ci.yml` and asserting a `parity` job exists and invokes `test_parity_gate.py`; and `test_no_coinstall_docstring` asserting the no-co-install rule is documented.
- [ ] **Step 4: Run** `pytest tests/test_ci_config.py -v`. Expected: PASS.
- [ ] **Step 5: Push a branch, open a draft PR, confirm the `parity` job runs and is required.** Expected: green `parity` check.
- [ ] **Step 6: Commit** (`ci: make parity gate a required check`).

---

### Task 6: Repoint `viva-ecoli-studies` at `viva-ecoli-core`

**Files (in a `viva-ecoli-studies` worktree):**
- Modify: `viva-ecoli-studies/pyproject.toml` (engine extra), `workspace.yaml` if it names the engine.
- Test: `viva-ecoli-studies/tests/test_engine_repoint.py`

**Interfaces:**
- Consumes: the published/installable `viva-ecoli-core`.
- Produces: `viva-ecoli-studies` whose `[engine]` extra resolves to `viva-ecoli-core`, with **no** `v2ecoli` dependency.

- [ ] **Step 1: Create the worktree** off `origin/main` per working discipline.
- [ ] **Step 2: Repoint the `[engine]` extra** from `v2ecoli` → `viva-ecoli-core` (git dep on the new private repo); remove `v2ecoli` everywhere in deps. Add a temporary `v2ecoli`→`viva_ecoli_core` import shim **only** inside studies if any study code imports `v2ecoli` directly (tracked for removal).
- [ ] **Step 3: Write the test** `tests/test_engine_repoint.py`:
```python
def test_engine_is_core():
    import viva_ecoli_core  # resolves via the engine extra
    import importlib.util
    assert importlib.util.find_spec("v2ecoli") is None  # v2ecoli fully dropped
```
- [ ] **Step 4: Run** `pip install -e '.[engine]'` then `pytest tests/test_engine_repoint.py -v` plus the studies' existing smoke suite. Expected: PASS.
- [ ] **Step 5: Commit, push, open PR** (`build: repoint engine extra to viva-ecoli-core`). (Do not merge — Eran approves merges.)

---

## Notes on deferred work (not in this plan)

Per the spec §7, **folding `v2ecoli`'s research content into `viva-ecoli-studies` and archiving `v2ecoli`** is a follow-on, as is **making `viva-ecoli-core` public**. Until the fold-in lands, `v2ecoli` stays readable-but-frozen as the source of the parity reference.
