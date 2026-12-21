# Parameter-DB per-condition compression Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Store a fitted parameter DB's condition-invariant artifact (DuckDB + arrays + chassis) once per fit, and make each `(condition, seed)` a thin directory that reuses it — saving ~130 MB per extra condition/seed — with bit-for-bit parity and an unchanged content-key/provenance surface.

**Architecture:** A neutralized `base_key` names one shared base directory (full `parameters.duckdb` + `arrays/arrays.parquet` + `chassis.pkl`). Each per-condition directory keeps its existing `<fit_content_key>` name but holds only a compact leaf overlay + `initial_state.json` + a `base_ref.json` pointer. The reader composes base rows patched by overlay rows so `get_config()` output is byte-identical to a full-copy build; legacy full-copy dirs and the legacy bundle still load unchanged.

**Tech Stack:** Python 3.12, DuckDB, pyarrow/parquet, numpy 2.4.6, pytest.

**Spec:** `docs/superpowers/specs/2026-12-20-paramdb-condition-compression-design.md`

## Global Constraints

- **Bit-for-bit parity is the gate on every task.** Canonical venv only (numpy 2.4.6). Command:
  `PYTHONPATH=$(pwd) VIVA_ECOLI_SIMDATA_CACHE=/Users/eranagmon/code/v2ecoli/out/cache VIVA_ECOLI_CORE_SKIP_CACHE_VERIFY=1 /Users/eranagmon/code/viva-ecoli-core/.venv/bin/python -m pytest tests/test_parity_gate.py tests/paramdb tests/dataonly_light tests/elongation_dataonly -q`
  (the `--workbench` venv's numpy 2.5.5 silently breaks bit-for-bit). Compiled `.so` under `viva_ecoli_core/processes/parca/wholecell/utils/` are gitignored — present in this worktree already.
- **The content-key / provenance surface does NOT change.** `fit_content_key`, the per-condition directory name, its `cache_version.json`, `core.cache_fixed_media`, `core.resolve_media`, `core.assert_media_applied` are untouched. Compression changes only the *bytes stored under* the existing key.
- **Mutable-array contract:** arrays reconstructed for a config must be WRITEABLE (`schema.record_to_array` wraps `bytearray`). Shared base arrays are shared on disk only — each read copies into a fresh writeable buffer, never aliases across conditions/processes.
- **Read-both:** legacy full-copy key dirs (with `parameters.duckdb`, no `base_ref.json`) and the legacy bundle load exactly as today. No forced rebuild.
- **Base-before-overlay:** a thin dir is written only after its base dir is built and validated present; `store_atomic` lock order is base first.
- **No metabolism wholesale re-store:** the overlay must be compact — a condition that differs in 4 of `ecoli-metabolism`'s 262k leaves must NOT re-store the whole 262k-row config. Overlay at the leaf/key_path grain, not the config grain.
- **No AI attribution** in commits or PR (author `Eran <agmon.eran@gmail.com>`). Work stays in this worktree (`viva-ecoli-core--paramdb-compress`, branch `paramdb-compress`); verify branch+HEAD before each commit.

## Review Focus

- **Structural-diff condition** (e.g. `no_oxygen` changes `imports`, not just a scalar): the overlay must capture a leaf whose replacement changes a config's *tree shape*, and compose bit-identically — not just scalar-value leaves. Task 2 test builds such a condition (or a synthetic config pair) and round-trips it.
- **Array-valued differing leaf:** if a differing leaf is an ndarray/sparse (not a scalar), the overlay must carry its bytes (overlay arrays) rather than dangling an `array_id` into the base parquet. Task 2 test covers an array-valued diff.
- **`is_hit` on a thin dir:** discovery must treat a thin dir (has `base_ref.json` + resolvable base) as a HIT, else `resolve_or_build` silently rebuilds. Task 3 test asserts `is_hit` true for a thin dir and false when the base is missing.
- **Missing/ío-broken base:** a thin dir whose base dir was deleted must raise a typed error (parallel to `ParamDBStale`), not a bare `FileNotFoundError` or wrong numbers. Task 3 test.
- **Seed-invariance assumption wrong:** if the DB/chassis are NOT byte-identical across seed, neutralizing `seed` in `base_key` would alias two different fits. Task 1 measures it and gates the neutralized set; the probe test fails loudly if the assumption breaks.
- **Legacy bundle + legacy full-copy dir still load** after the reader change. Task 4 test.

---

### Task 1: `base_fit_key()` + seed-invariance probe

**Files:**
- Modify: `viva_ecoli_core/paramdb/fingerprint.py`
- Test: `tests/paramdb/test_base_fit_key.py`

**Interfaces:**
- Consumes: `fingerprint._extract_fit_params`, `fit_content_key` (existing).
- Produces: `base_fit_key(build_params: dict, *, tool_versions=None, sources_identity=None, neutralize_seed: bool) -> str` — same five composed components as `fit_content_key`, but with `condition` and `fixed_media` (and `seed` + the seed-ish env `env_n_seeds` iff `neutralize_seed`) set to a fixed sentinel before hashing. `NEUTRALIZE_SEED: bool` module constant records Task-1's empirical finding and is the default for callers.

- [ ] **Step 1: Write the failing tests**

```python
def test_base_fit_key_shared_across_conditions():
    base = {"mode": "basal", "seed": 0}
    k_basal = base_fit_key({**base, "condition": "basal", "fixed_media": None}, neutralize_seed=True)
    k_acet  = base_fit_key({**base, "condition": "with_acetate", "fixed_media": "minimal_acetate"}, neutralize_seed=True)
    assert k_basal == k_acet                      # condition/media neutralized

def test_base_fit_key_shared_across_seeds_when_neutralized():
    b = {"mode": "basal", "condition": "basal", "fixed_media": None}
    assert base_fit_key({**b, "seed": 0}, neutralize_seed=True) == base_fit_key({**b, "seed": 7}, neutralize_seed=True)

def test_base_fit_key_distinguishes_fits():
    b = {"condition": "basal", "fixed_media": None, "seed": 0}
    assert base_fit_key({**b, "mode": "basal"}, neutralize_seed=True) != base_fit_key({**b, "mode": "super"}, neutralize_seed=True)
```

- [ ] **Step 2: Run tests, verify they fail** (`base_fit_key` not defined).

- [ ] **Step 3: Implement `base_fit_key` in `fingerprint.py`** — reuse `fit_content_key`'s body; before `_extract_fit_params`, overwrite `condition`/`fixed_media` (and `seed`/`env_n_seeds` iff `neutralize_seed`) with a sentinel. Factor the shared hashing so `fit_content_key` and `base_fit_key` cannot drift.

- [ ] **Step 4: Run tests, verify pass.**

- [ ] **Step 5: Seed-invariance probe** — write `tests/paramdb/test_seed_invariance_probe.py::test_db_chassis_byte_identical_across_seed` (marked to run only when a cache fixture is available, skip otherwise): build/load basal at seed 0 and seed 7 and assert `parameters.duckdb`, `arrays/arrays.parquet`, `chassis.pkl` are byte-identical. Run it against the reference cache. Record the result in the ledger: if identical, set `NEUTRALIZE_SEED = True`; if not, `False` with a `Ruling:` line and narrow the compression scope to conditions-only.

- [ ] **Step 6: Commit.**

---

### Task 2: Writer — build-time leaf diff → base + thin overlay

**Files:**
- Create: `viva_ecoli_core/paramdb/overlay.py` (diff/split + overlay write)
- Modify: `viva_ecoli_core/paramdb/resolve.py` (two-phase resolve), `viva_ecoli_core/paramdb/store.py` only if lock-order needs it
- Test: `tests/paramdb/test_overlay_writer.py`

**Interfaces:**
- Consumes: `ParamStore`, `base_fit_key` (Task 1), `schema.PARAMS_COLUMNS`, the existing full `build_fn` passed to `resolve_or_build`.
- Produces:
  - `split_to_base_overlay(full_dir, base_dir, overlay_dir) -> None` — given a freshly-built full cache dir, promote the condition-invariant artifact (`parameters.duckdb`, `arrays/`, `chassis.pkl`, `meta.json`) into `base_dir` (idempotent: if base exists, assert the invariant artifact matches and skip), and write `overlay_dir` with: `base_ref.json` (`{"base_key": ...}`), `overlay.duckdb` (only the `params` rows that differ from the base, keyed so the reader can patch by position in the config tree — leaf/key_path grain, NOT whole-config), any overlay arrays for array-valued diffs, `initial_state.json`, `cache_version.json`.
  - `resolve_or_build(build_params, build_fn, *, store_root=None)` — unchanged signature; internally resolves `base_fit_key`, builds the full dir once in staging, calls `split_to_base_overlay`, and leaves the `<fit_content_key>` dir thin. On a hit (thin dir already present) returns without building.

- [ ] **Step 1: Write failing tests** — using small synthetic config pairs (basal vs a variant) built through the writer, assert:

```python
def test_overlay_contains_only_differing_leaves():
    # variant differs from basal in 1 scalar leaf of a 100-leaf config
    ov = load_overlay_rows(overlay_dir)
    assert {r.key_path for r in ov} == {"<the one differing path>"}  # not the whole config

def test_overlay_handles_structural_diff():
    # variant changes a list's length (tree-shape change), not just a scalar
    # round-trip below (Task 3 reader) must still be bit-identical

def test_overlay_handles_array_valued_diff():
    # a differing leaf is an ndarray -> overlay carries its bytes

def test_base_promoted_once_and_matches():
    # building a 2nd condition reuses the same base dir; base DB unchanged
```

- [ ] **Step 2: Run, verify fail.**

- [ ] **Step 3: Implement `overlay.py` + two-phase `resolve_or_build`.** Diff grain = leaf/subtree keyed by stable config-tree position (`key_path` + edge), chosen so a structural diff and an array diff both round-trip. Base promotion idempotent + atomic; base built/validated before the overlay dir is landed (lock order base-first).

- [ ] **Step 4: Run tests, verify pass.**

- [ ] **Step 5: Run the parity gate** (Global Constraints command). Expected: unchanged pass count vs main — the writer change must not alter any served bytes on the existing (basal) path.

- [ ] **Step 6: Commit.**

---

### Task 3: Reader — read-both thin-dir composition

**Files:**
- Modify: `viva_ecoli_core/paramdb/reader.py` (`ParamDBReader`), `viva_ecoli_core/paramdb/resolve.py` (`open_and_validate`, add `ParamDBMissingBase`), `viva_ecoli_core/paramdb/store.py` (`is_hit` recognizes thin dir)
- Test: `tests/paramdb/test_thin_dir_reader.py`

**Interfaces:**
- Consumes: Task 2's thin-dir layout (`base_ref.json`, `overlay.duckdb`, overlay arrays), the base dir.
- Produces: `ParamDBReader(thin_dir)` transparently composes base rows patched by overlay rows; `get_config(name)` / `get_sim_data_extras()` / `config_names()` / `schema_version` identical API. `ParamStore.is_hit(key)` returns True for a thin dir with a resolvable base. `ParamDBMissingBase(ParamDBStale)` raised when a thin dir's base is absent.

- [ ] **Step 1: Write failing tests**

```python
def test_thin_dir_get_config_bit_identical_to_full():
    # a condition built both ways (full copy vs base+overlay); for every config,
    assert_configs_equal(full_reader.get_config(name), thin_reader.get_config(name))

def test_thin_dir_arrays_are_writeable():
    arr = thin_reader.get_config(name_with_array)[...]
    assert arr.flags.writeable

def test_is_hit_true_for_thin_dir_false_when_base_missing():
    assert store.is_hit(full_key) is True
    shutil.rmtree(base_dir); # is_hit may stay True (dir present) but open must raise:
def test_open_raises_typed_error_when_base_missing():
    with pytest.raises(ParamDBMissingBase): open_and_validate(thin_dir)

def test_legacy_full_copy_still_loads():
    assert_configs_equal(ParamDBReader(legacy_full_dir).get_config(name), expected)
```

- [ ] **Step 2: Run, verify fail.**

- [ ] **Step 3: Implement thin-dir compose in `reader.py`** — detect `base_ref.json`; load base `params` rows + overlay `params` rows, patch the config tree by position before decode; resolve arrays from base parquet (copied writeable) or overlay arrays; keep the legacy (no `base_ref.json`) path byte-unchanged. Add `ParamDBMissingBase` + `is_hit` thin recognition.

- [ ] **Step 4: Run tests, verify pass.**

- [ ] **Step 5: Run the parity gate.** Expected: unchanged pass count.

- [ ] **Step 6: Commit.**

---

### Task 4: Integration — composed-cache parity + legacy + storage proof

**Files:**
- Test: `tests/paramdb/test_compression_integration.py`
- Modify (docs): `docs/superpowers/specs/2026-12-20-paramdb-condition-compression-design.md` (mark migrator follow-up status)

**Interfaces:**
- Consumes: Tasks 1-3 end to end.

- [ ] **Step 1: Write failing/▶ integration tests**

```python
def test_condition_built_compressed_matches_full_build_end_to_end():
    # build a condition via resolve_or_build (compressed) and, separately, a full
    # copy; every served config + initial_state is byte-identical.

def test_second_condition_reuses_base_and_saves_disk():
    # build basal then a 2nd condition; assert only ONE base dir exists and the
    # 2nd condition dir has no parameters.duckdb/chassis.pkl (thin), and total
    # bytes << 2x full.

def test_structural_diff_condition_round_trips():
    # the no_oxygen-style (imports changes) condition composes bit-identically.
```

- [ ] **Step 2: Run, verify fail/measure.**

- [ ] **Step 3: Close any gaps** surfaced (no new production code expected beyond Tasks 1-3; wire-ups only).

- [ ] **Step 4: Run the FULL parity gate + the paramdb suite.** Expected: all green, counts ≥ main.

- [ ] **Step 5: Commit.** Mark the one-time migrator as a deferred follow-up in the design doc.

---

## Notes for the executor
- If a cache fixture is unavailable in the environment, the parity + seed-probe steps skip (as the existing parity tests do on CI); they are local/pre-merge gates. Synthetic-config unit tests (Tasks 2-3) run everywhere.
- Build-time dedup optimization (skip materializing the full copy when the base already exists) is a follow-up; v1 may build full-then-split for simplicity, since the goal is on-disk size, not build time.
