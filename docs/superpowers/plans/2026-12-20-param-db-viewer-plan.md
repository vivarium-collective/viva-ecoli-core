# Parameter-DB Viewer Plugin — Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:executing-plans
> (inline — recommended here) or superpowers:subagent-driven-development to
> implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax.

**Goal:** A read-only vivarium-workbench plugin that browses the content-addressed
parameter DB: a 27-bundle audit landing + a lazy, searchable tree that scales to
metabolism's 262K nodes.

**Architecture:** A `WorkbenchPlugin` subclass in `viva_ecoli_core` contributing a
FastAPI `api_router` (live DuckDB queries over the workspace's resolved param DB,
via `ParamDBReader` + read-only `params` queries), a dockable `PanelSpec` + static
JS/CSS frontend, and a `snapshot()` bake for offline/published dashboards.

**Tech Stack:** Python/FastAPI, DuckDB (read-only), `viva_ecoli_core.paramdb`
(`ParamDBReader`, `core._is_param_db_dir`), vanilla JS/CSS frontend.

**Spec:** `docs/superpowers/specs/2026-12-20-param-db-viewer-design.md`
(builds on `…/2026-12-17-viva-ecoli-core-phase2-pipeline-design.md`).

## Global Constraints
- Plugin contract: `vivarium_workbench.plugins.base.WorkbenchPlugin` + `PluginRegistry`
  (`api_router`, `static_dir`, `ui`, `capabilities`, `snapshot`); model on the
  built-in `viewers_bridge` plugin. Routes mount at `/api/plugins/param-db-viewer/*`,
  assets at `/plugins/param-db-viewer/*`.
- DB access is **read-only**; decode via `ParamDBReader` (never re-implement decode).
- Workspace root resolved via `vivarium_workbench.api.deps.get_workspace`.
- `viva_` prefix; **no AI attribution** (no `Co-Authored-By`, no generated-by footer);
  worktree discipline; squash-merge; feature PR against `main`.
- v1 is **pure browse** — no param editing, no curated headline view, no cross-build diff.

## Review Focus
- **Missing/unbuilt DB:** a workspace with no param DB must yield a clean "no DB"
  response (not a 500). → Task 2 test `returns None when absent`; Task 3 test
  `/configs 404/empty-with-notice when unresolved`.
- **Huge bundle never fully loaded:** metabolism (262K) must never be returned whole
  by any route. → Task 4 lazy-children test asserts one level only; search has a
  `limit`.
- **Non-scalar/units/array_ref leaves:** a node route on a `quantity_unum` /
  `array_ref` leaf must return a sane decoded payload, not crash. → Task 4 node test
  covers a unit-tagged leaf.
- **Snapshot without a live app:** the snapshot reader must run with only `ws_root`
  (no FastAPI request). → Task 6 test calls the reader directly.
- **Discovery regression:** the plugin must be discoverable yet load only when
  enabled. → Task 1 test.

---

### Task 1: Plugin skeleton + discovery

**Files:**
- Create: `viva_ecoli_core/paramdb_viewer/__init__.py` (the `ParamDBViewerPlugin`)
- Create: `viva_ecoli_core/paramdb_viewer/ui-manifest.json` (empty panels for now)
- Modify: `pyproject.toml` (add entry point under `[project.entry-points."vivarium_workbench.plugins"]`: `param-db-viewer = "viva_ecoli_core.paramdb_viewer:ParamDBViewerPlugin"`)
- Test: `tests/paramdb_viewer/test_plugin_discovery.py`

**Interfaces:**
- Produces: `ParamDBViewerPlugin(WorkbenchPlugin)` with `name = "param-db-viewer"`,
  `register(self, reg)` calling `reg.capabilities(["runs.db:read"])`, `reg.api_router(router)`,
  `reg.static_dir("static")`, `reg.ui("ui-manifest.json")`. (Router may be empty in Task 1.)

- [ ] **Step 1: Failing test** — discover the plugin via the dev env var and assert it loads enabled.
```python
def test_param_db_viewer_discoverable_and_opt_in(monkeypatch):
    from vivarium_workbench.plugins import discovery, loader
    monkeypatch.setenv("VIVARIUM_WORKBENCH_PLUGIN_MODULES",
                       "viva_ecoli_core.paramdb_viewer:ParamDBViewerPlugin")
    plugins = discovery.discover_plugins()
    names = [p.name for p in plugins]
    assert "param-db-viewer" in names
```
- [ ] **Step 2:** Run → FAIL (module missing).
- [ ] **Step 3:** Create the package + class + minimal `ui-manifest.json` (`{"css":[],"js":[],"panels":[]}`) + an empty `router = APIRouter()` module; add the pyproject entry point.
- [ ] **Step 4:** Run → PASS.
- [ ] **Step 5:** Commit.

### Task 2: Workspace param-DB resolver

**Files:**
- Create: `viva_ecoli_core/paramdb_viewer/resolve.py`
- Test: `tests/paramdb_viewer/test_resolve.py`

**Interfaces:**
- Produces: `resolve_workspace_param_db(ws_root: str | Path) -> Path | None` — returns
  the param-DB dir to browse: prefer `<ws_root>/out/cache` when `core._is_param_db_dir`,
  else the newest `<ws_root>/out/paramdb_store/<key>/` containing `parameters.duckdb`,
  else `None`.

- [ ] **Step 1: Failing test** — a tmp ws with a param-DB dir resolves; an empty ws returns None.
```python
def test_resolve_prefers_out_cache_then_store(tmp_path, built_db):
    # built_db: a fixture dir containing parameters.duckdb (+ arrays/, meta.json)
    import shutil, os
    cache = tmp_path / "out" / "cache"; cache.parent.mkdir(parents=True)
    os.symlink(built_db, cache)
    assert resolve_workspace_param_db(tmp_path) == cache.resolve() or resolve_workspace_param_db(tmp_path) == cache
    assert resolve_workspace_param_db(tmp_path / "empty") is None
```
- [ ] **Step 2–4:** RED → implement → GREEN.
- [ ] **Step 5:** Commit.

### Task 3: `/configs` audit route + consumer map

**Files:**
- Create: `viva_ecoli_core/paramdb_viewer/router.py` (real routes)
- Create: `viva_ecoli_core/paramdb_viewer/consumers.py` (static `CONFIG_CONSUMER: dict[str,str]` from the audit — metabolism→metabolism.py, equilibrium→equilibrium.py, …; listeners→ecoli_baseline.py)
- Test: `tests/paramdb_viewer/test_routes_configs.py`

**Interfaces:**
- Consumes: Task 2 `resolve_workspace_param_db`; `ParamDBReader.config_names()`;
  `get_workspace` dependency.
- Produces: `GET /configs` → `[{name, node_count, leaf_count, consumer_process, has_arrays}]`
  (one per cached config); clean empty-with-notice when the DB is unresolved.

- [ ] **Step 1: Failing test** (FastAPI `TestClient`, `get_workspace` overridden to the built-DB ws):
```python
def test_configs_lists_bundles_with_consumers(client_built):
    r = client_built.get("/api/plugins/param-db-viewer/configs"); assert r.status_code == 200
    rows = {d["name"]: d for d in r.json()}
    assert "ecoli-metabolism" in rows
    assert rows["ecoli-metabolism"]["consumer_process"].endswith("metabolism.py")
    assert rows["ecoli-metabolism"]["node_count"] == max(d["node_count"] for d in rows.values())
```
- [ ] **Step 2–4:** RED → implement route (read-only DuckDB counts grouped by `config_name`; `kind='scalar'` ⇒ leaf; `has_arrays` ⇒ any `array_ref`) + consumer map → GREEN.
- [ ] **Step 5:** Commit.

### Task 4: Lazy tree + node + search routes

**Files:**
- Modify: `viva_ecoli_core/paramdb_viewer/router.py`
- Test: `tests/paramdb_viewer/test_routes_tree.py`

**Interfaces:**
- Produces:
  - `GET /config/{name}/children?parent=<node_id|root>` → one level: `[{node_id, edge, kind, has_children, leaf_value?}]` (query `params WHERE config_name=? AND parent_id=?`).
  - `GET /config/{name}/node/{node_id}` → `{key_path, kind, value, units?}` (decode via `ParamDBReader`).
  - `GET /config/{name}/search?q=<substr>&limit=100` → `key_path LIKE` matches (bounded).

- [ ] **Step 1: Failing tests** — children-at-root returns >0 nodes and never the whole bundle; a known `key_path` search returns ≥1 match within `limit`; a unit-tagged leaf node returns a decoded `value` + `units`.
- [ ] **Step 2–4:** RED → implement → GREEN (assert the metabolism children call returns only direct children, not 262K rows).
- [ ] **Step 5:** Commit.

### Task 5: Frontend panel (manifest + static)

**Files:**
- Modify: `viva_ecoli_core/paramdb_viewer/ui-manifest.json` (add one `panels` entry)
- Create: `viva_ecoli_core/paramdb_viewer/static/viewer.js`, `…/static/viewer.css`
- Test: `tests/paramdb_viewer/test_manifest.py` (+ manual QA for the UI itself)

**Interfaces:**
- Produces: `ui-manifest.json` `panels: [{id:"param-db", title:"Parameters", icon:"database", group:"explore", side:"left", entry:"mountParamDbViewer"}]`; `viewer.js` defines `mountParamDbViewer(ctx)` rendering the bundle list (from `/configs`) + lazy tree + search box (calling the Task 3–4 routes via `ctx.api(...)`).

- [ ] **Step 1: Failing test** — `ui-manifest.json` parses and declares exactly one panel whose `entry` matches a function defined in `viewer.js` (grep), and `css`/`js` name files that exist.
- [ ] **Step 2–4:** RED → author manifest + JS/CSS (model on `viewers_bridge/static/bridge.js`) → GREEN.
- [ ] **Step 5:** Commit. **Then manual QA:** enable in the `--paramdb`/`--workbench` workspace (`VIVARIUM_WORKBENCH_PLUGIN_MODULES` + `plugins:`), restart, confirm the panel renders and metabolism browses lazily.

### Task 6: Snapshot bake (offline)

**Files:**
- Modify: `viva_ecoli_core/paramdb_viewer/__init__.py` (add `reg.snapshot(...)`)
- Create: `viva_ecoli_core/paramdb_viewer/snapshot.py` (readers)
- Test: `tests/paramdb_viewer/test_snapshot.py`

**Interfaces:**
- Produces: `reg.snapshot(routes={"/configs": configs_reader, "/config/<name>/children": root_children_reader, …})` where each `reader(ws_root) -> json-able` runs with no live app; big bundles capped to audit + root level.

- [ ] **Step 1: Failing test** — `configs_reader(built_db_ws)` returns the same shape as `GET /configs`, with no FastAPI request.
- [ ] **Step 2–4:** RED → implement readers (share the Task 3–4 query helpers) → GREEN.
- [ ] **Step 5:** Commit.

---

## Notes for the executor
- **Test DB fixture:** a `fast`-mode param DB already exists at
  `out/paramdb_store/<key>/` in this worktree (built during the materialize-fix
  verification). Point `built_db`/`client_built` fixtures at it, or rebuild with
  `python -m viva_ecoli_core.cli.parca --mode fast -o out/sim_data --cache-dir out/cache`
  (~2 min; Cython `.so` already present).
- **Run tests** with the `--workbench` venv + `PYTHONPATH=<this worktree>`:
  `PYTHONPATH=$(pwd) ../viva-ecoli-core--workbench/.venv/bin/python -m pytest tests/paramdb_viewer/ -q`.
- **PR structure:** this viewer is separable from the materialize fix (`fc666f5`);
  split into its own PR (cherry-pick onto `main` after the fix lands, or branch the
  viewer off `main`).
