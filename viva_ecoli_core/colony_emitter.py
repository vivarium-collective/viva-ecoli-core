"""Bounded-RAM per-cell phenotype recorder for the colony composite.

Why this exists
---------------
The colony's default outer emitter wired the whole ``cells`` map into a
``RAMEmitter``. Measured cost: ``emit_cells=True`` grows RSS ~1.5 MB/tick vs
~0.09 MB/tick with ``emit_cells=False`` — i.e. **the outer emitter is ~94% of
the "colony RAM leak"** the investigation chased as a mysterious native/C leak.

Isolation runs (colonies) showed the cost is **not** storage: a no-op emitter
and a typed-shallow emit schema *both* still leaked ~1.6 MB/tick. The leak is
the process-bigraph **emit-gather deep-copying the heavy cells map** (each
cell's embedded 55-process WCM state) every tick to hand it to an *emitter*;
the freed copies aren't returned to the OS, so RSS climbs (and is invisible to
tracemalloc because the bulk is numpy buffers).

Crucially, a **process** wired to ``cells`` gets a cheap typed *view*, not a
deep copy — that's why ``PymunkProcess`` (also wired to ``['cells']``) is
leak-free. So per-cell capture must run as a PROCESS, not an emitter.

``ColonyPhenotypeRecorder`` is a process typed ``map[pymunk_agent]`` (the same
shallow view PymunkProcess uses, which never materialises each cell's ``ecoli``
sub-state). Each tick it reads the scalar phenotype panel per live cell and
appends it to resizable zarr arrays in tidy/long format (one row per
``(tick, cell)``), keeping only a bounded flush buffer in RAM. The result is an
xarray-readable zarr store with exactly the fields the phenotype studies need
(size-at-division, inter-division time, added size, growth rate) at O(1) memory.
"""
from __future__ import annotations

import ctypes
import ctypes.util
import gc
import math
import os
import platform
from typing import Any, Dict

from process_bigraph import Process


def release_memory() -> None:
    """Return freed allocator pages to the OS (bounds long-run colony RSS).

    The colony's dominant per-tick RAM growth is allocator ARENA RETENTION: the
    inner WCM's polypeptide-elongation step allocates large numpy working arrays
    (~1.3 MB/tick via buildSequences/polymerize) and scipy's LSODA integrator
    allocates rwork/iwork every solve; the pages are freed but the allocator
    doesn't hand them back, so RSS climbs (invisible to tracemalloc). On glibc
    (Linux — the HPC target) ``malloc_trim(0)`` reclaims them. macOS has no
    equivalent that helps here, so this is effectively a no-op on the dev mini
    and must be validated on Linux. Cheap enough to call every flush.
    """
    gc.collect()
    try:
        if platform.system() == "Linux":
            ctypes.CDLL("libc.so.6").malloc_trim(0)
    except Exception:
        pass

# Columns written to zarr per cell per tick. ``x``/``y`` come from ``location``;
# ``volume`` is computed from the capsule geometry (length + radius); the rest
# are read straight off the pymunk_agent view.
COLUMNS = ["mass", "length", "volume", "x", "y", "angle", "radius"]

#: The zarr store a recorder writes inside a results directory (see ``_store_uri``).
STORE_NAME = "colony_phenotype.zarr"


def _store_uri(out_uri: str) -> str:
    """The store a recorder writes. ``out_uri`` that names a zarr store (ends in
    ``.zarr``) is used as is, which keeps every local caller working; anything else
    is a results DIRECTORY (local or ``s3://``, e.g. the run's output prefix) and
    holds ``colony_phenotype.zarr``, so a remote runner that only knows where the
    run's files go needs no store name of its own."""
    if not out_uri or out_uri.rstrip("/").endswith(".zarr"):
        return out_uri
    return f"{out_uri.rstrip('/')}/{STORE_NAME}"


def _num(v: Any) -> float:
    """Coerce a possibly-unit / possibly-None value to a plain float (NaN on miss)."""
    if v is None:
        return math.nan
    mag = getattr(v, "magnitude", None)  # pint / unum quantities
    if mag is not None:
        v = mag
    try:
        return float(v)
    except (TypeError, ValueError):
        return math.nan


def half_tick(interval: Any) -> float:
    """How far the job clock may sit from a window boundary and still be at it.

    The clock is a float sum of the tick interval: 0.1 s steps reach 3600 s about 2e-9
    short. A boundary on the tick grid is therefore met within half a tick (1e-9 s when
    the interval is not given). The recorder, the manifest writer and a cell's own save
    trigger all use this one rule."""
    return 0.5 * interval if interval else 1e-9


def _capsule_volume(length: float, radius: float) -> float:
    """Volume of a rod-shaped cell = cylinder + 2 hemispherical caps."""
    if math.isnan(length) or math.isnan(radius):
        return math.nan
    return math.pi * radius * radius * length + (4.0 / 3.0) * math.pi * radius ** 3


class ColonyPhenotypeRecorder(Process):
    """Stream a per-cell phenotype panel to a zarr store with bounded RAM.

    Wire it like PymunkProcess (a process, so it gets a leak-free typed view of
    the cells), pointed at a store path::

        {
          '_type': 'process',
          'address': 'local:ColonyPhenotypeRecorder',
          'config': {'out_uri': '.../runs.<id>.zarr'},
          'interval': 1.0,
          'inputs': {'cells': ['cells'], 'global_time': ['global_time']},
        }

    The store holds one group of 1-D arrays along a ``record`` dimension:
    ``time, cell_id, mass, length, volume, x, y, angle, radius`` — tidy/long
    format, loaded with ``xarray.open_zarr`` and pivoted per cell. ``out_uri`` is a
    ``*.zarr`` store or a results directory (see ``_store_uri``).

    A chain job's clock restarts at 0 (see ``make_colony_document``), so three
    optional settings place the job in the chain; ``record_until`` and
    ``flush_from`` compare against the RAW job time to within half a tick (1e-9 s when the
    interval is not given; a window end is expected on the tick grid), 0 = off:

    * ``time_offset``: added to every recorded time (the colony time at the job's
      start), so a chain's windows read as one timeline;
    * when ``interval`` is given, the recorded job time is snapped to the tick grid
      (``round(t / interval) * interval``; the grid starts at the job's clock 0 and the run
      is a single ``run()`` from it), so no float drift reaches the store and, for a window
      of whole seconds on the usual grids, a window's last tick carries exactly the next
      window's first time (``time_offset``). A window that is not a float multiple of the
      interval, such as 0.3 s on a 0.1 s grid, misses by one ulp;
    * ``record_until``: nothing is recorded after this job time, so adjacent windows
      tile ``[offset, offset + W]`` instead of overlapping by the ticks a job runs
      past its window;
    * ``flush_from``: from this job time on, flush every tick. A remote run has no
      guaranteed end-of-run ``close()``, so without it the last ticks of a window
      stay in the buffer and are lost.

    ``env_size`` (the chamber edge, um; 0 = unknown) is stored as a store attribute
    next to ``time_offset``, so a picture can draw the chamber from the store alone.
    """

    config_schema = {
        "out_uri": {"_type": "string", "_default": ""},
        "flush_every": {"_type": "integer", "_default": 50},
        "time_offset": {"_type": "float", "_default": 0.0},
        "flush_from": {"_type": "float", "_default": 0.0},
        "record_until": {"_type": "float", "_default": 0.0},
        "env_size": {"_type": "float", "_default": 0.0},
    }

    def __init__(self, config, core):
        super().__init__(config, core)
        self.out_uri = _store_uri((config or {}).get("out_uri") or "")
        self.flush_every = int((config or {}).get("flush_every") or 50)
        self.time_offset = float((config or {}).get("time_offset") or 0.0)
        self.flush_from = float((config or {}).get("flush_from") or 0.0)
        self.record_until = float((config or {}).get("record_until") or 0.0)
        self.env_size = float((config or {}).get("env_size") or 0.0)
        self._cols = {"time": [], "cell_id": []}
        for c in COLUMNS:
            self._cols[c] = []
        self._ticks_buffered = 0
        self._zroot = None
        self._string_dtype = None

    # A process typed map[pymunk_agent] -> engine hands us the shallow per-cell
    # view (mass/length/radius/angle/location), never the deep `ecoli` state.
    def inputs(self) -> Dict:
        return {"cells": "map[pymunk_agent]", "global_time": "float"}

    # Pure side-effect recorder: it writes to zarr, produces no state updates.
    def outputs(self) -> Dict:
        return {}

    def update(self, state, interval=None) -> Dict:
        raw_t = _num((state or {}).get("global_time", 0.0))
        tol = half_tick(interval)
        if self.record_until and raw_t > self.record_until + tol:
            return {}
        # On a tick grid, record the grid time: the clock's float sum drifts off it (see
        # half_tick), which would stamp a window's last tick just short of the next
        # window's first and keep the drift in the store.
        if interval and math.isfinite(raw_t):
            raw_t_grid = round(raw_t / interval) * interval
        else:
            raw_t_grid = raw_t
        t = raw_t_grid + self.time_offset
        cells = (state or {}).get("cells") or {}
        for cid, cell in cells.items():
            if not isinstance(cell, dict):
                continue
            mass = _num(cell.get("mass"))
            length = _num(cell.get("length"))
            radius = _num(cell.get("radius"))
            angle = _num(cell.get("angle"))
            loc = cell.get("location") or ()
            x = _num(loc[0]) if len(loc) > 0 else math.nan
            y = _num(loc[1]) if len(loc) > 1 else math.nan
            self._cols["time"].append(t)
            self._cols["cell_id"].append(str(cid))
            self._cols["mass"].append(mass)
            self._cols["length"].append(length)
            self._cols["volume"].append(_capsule_volume(length, radius))
            self._cols["x"].append(x)
            self._cols["y"].append(y)
            self._cols["angle"].append(angle)
            self._cols["radius"].append(radius)
        self._ticks_buffered += 1
        if (self._ticks_buffered >= self.flush_every
                or (self.flush_from and raw_t >= self.flush_from - tol)):
            self.flush()
        return {}

    # ---- zarr sink ---------------------------------------------------------
    def _ensure_store(self):
        import numpy as np
        import zarr

        if self._zroot is not None or not self.out_uri:
            return
        if "://" not in self.out_uri:      # an s3:// store has no directory to make
            os.makedirs(os.path.dirname(self.out_uri) or ".", exist_ok=True)
        self._string_dtype = (
            np.dtypes.StringDType() if hasattr(np, "dtypes") else object)
        root = zarr.open_group(self.out_uri, mode="a")
        root.attrs.setdefault("time_offset", self.time_offset)
        if self.env_size:
            root.attrs.setdefault("env_size", self.env_size)
        specs = [("time", "<f8"), ("cell_id", self._string_dtype)]
        specs += [(c, "<f4") for c in COLUMNS]
        # A store written before a column existed (a recorder without ``radius``) must not be
        # appended to: the missing array would be created empty, and cutting every array to the
        # shortest below would then resize every older row away.
        absent = [n for n, _ in specs if n not in root]
        held = max((root[n].shape[0] for n, _ in specs if n in root), default=0)
        if absent and held:
            raise ValueError(
                f"{self.out_uri} holds {held} rows but no {absent} column; it was written by an "
                "older recorder. Use a fresh store.")
        for name, dt in specs:
            if name in root:
                continue
            arr = root.create_array(
                name, shape=(0,), chunks=(4096,), dtype=dt,
                dimension_names=["record"],  # zarr v3 xarray-readability
            )
            arr.attrs["_ARRAY_DIMENSIONS"] = ["record"]  # v2 fallback
        # A job killed in the middle of a flush leaves the arrays it had not reached shorter.
        # A retry appends to each array from its own end, which would shift every later row
        # between columns: cut every array to the shortest before appending.
        rows = min(root[name].shape[0] for name, _ in specs)
        for name, _ in specs:
            if root[name].shape[0] > rows:
                root[name].resize((rows,))
        self._zroot = root

    def flush(self) -> None:
        n = len(self._cols["time"])
        self._ticks_buffered = 0
        if not n:
            return
        import numpy as np

        self._ensure_store()
        if self._zroot is None:  # no store configured -> drop (still bounded)
            for k in self._cols:
                self._cols[k].clear()
            return
        for name in ["time", "cell_id"] + COLUMNS:
            arr = self._zroot[name]
            old = arr.shape[0]
            arr.resize((old + n,))
            if name == "cell_id":
                arr[old:old + n] = np.asarray(self._cols[name], dtype=arr.dtype)
            else:
                arr[old:old + n] = np.asarray(self._cols[name], dtype="<f8")
            self._cols[name].clear()
        # Reclaim the WCM's per-tick allocator churn on the HPC (Linux) target,
        # amortised at the flush cadence rather than every tick.
        release_memory()

    # Called by the run harness at end-of-run to persist the tail buffer.
    def close(self, *args, **kwargs) -> None:
        self.flush()


# ---- whole-colony save: the manifest and the process that writes it ----------

MANIFEST_SCHEMA = 1
#: The pymunk body of one cell, as the colony's ``cells`` store holds it.
BODY_FIELDS = ("type", "location", "angle", "length", "radius", "mass", "volume",
               "velocity", "elasticity", "adhesins")


def build_manifest(cells, *, job_index, colony_time, window, base_seed,
                   ecoli_interval, env_size):
    """The restore point of one chain job: every live cell, sorted by id.

    ``cells`` is ``{id: cell view}`` (the ``cells`` store); each entry names the
    cell's carry file (relative to the manifest's directory) and its pymunk body.
    A cell's ``seed`` is recorded when its ``ecoli`` node carries it."""
    entries = []
    for cid in sorted(cells):
        cell = cells[cid]
        config = ((cell.get("ecoli") or {}).get("config") or {})
        entries.append({
            "id": cid,
            "seed": config.get("seed"),
            "carry": f"cells/{cid}.json",
            "body": {k: cell[k] for k in BODY_FIELDS if k in cell},
        })
    manifest = {
        "schema": MANIFEST_SCHEMA, "job_index": int(job_index),
        "colony_time": float(colony_time), "window": float(window),
        "base_seed": int(base_seed), "ecoli_interval": float(ecoli_interval),
        "env_size": float(env_size), "cells": entries,
    }
    return validate_manifest(manifest)


def validate_manifest(manifest):
    """Return ``manifest`` or raise ``ValueError`` naming what is wrong: schema,
    non-empty, sorted unique ids, one carry file per id, every body field."""
    if manifest.get("schema") != MANIFEST_SCHEMA:
        raise ValueError(f"manifest schema {manifest.get('schema')!r} != {MANIFEST_SCHEMA}")
    ids = [e.get("id") for e in manifest.get("cells") or []]
    if not ids:
        raise ValueError("manifest has no cells")
    if len(set(ids)) != len(ids):
        raise ValueError(f"manifest ids are not unique: {sorted(i for i in set(ids) if ids.count(i) > 1)}")
    if ids != sorted(ids):
        raise ValueError("manifest cells are not sorted by id")
    for e in manifest["cells"]:
        if e.get("carry") != f"cells/{e['id']}.json":
            raise ValueError(f"cell {e['id']!r}: carry {e.get('carry')!r} is not cells/<id>.json")
        absent = [k for k in BODY_FIELDS if k not in (e.get("body") or {})]
        if absent:
            raise ValueError(f"cell {e['id']!r}: body lacks {absent}")
    return manifest


def preflight(manifest, sizes):
    """Raise ``RuntimeError`` naming every cell whose carry file is absent or
    empty in ``sizes`` (``cache.list_sizes`` of the manifest's ``cells/``): a
    restore must fail here, loudly, never run a cell dead (EcoliWCM swallows a
    failed build when it has no carry file)."""
    bad = sorted(e["id"] for e in manifest["cells"]
                 if not sizes.get(e["carry"].rsplit("/", 1)[-1]))
    if bad:
        raise RuntimeError(f"restore preflight: no carry file (or an empty one) for {len(bad)} "
                           f"of {len(manifest['cells'])} cells: {bad}")


def load_manifest(store):
    """Load and validate ``<store>/manifest.json`` (local or s3://)."""
    from viva_ecoli_core.cache import load_json

    return validate_manifest(load_json(f"{store.rstrip('/')}/manifest.json"))


class ColonyManifestWriter(Process):
    """Write a chain job's ``manifest.json`` once every live cell has saved.

    Wire it like the phenotype recorder (a process, so ``cells`` is a cheap view)::

        {'_type': 'process', 'address': 'local:ColonyManifestWriter',
         'config': {'store': '<carry_dir>', 'save_after': 2700.0, ...},
         'interval': 1.0,
         'inputs': {'cells': ['cells'], 'global_time': ['global_time']}}

    Each cell saves ITSELF to ``<store>/cells/<id>.json`` at job-elapsed
    ``save_after`` (a shard actor exposes no way to ask it from here; see
    ``EcoliWCM``). From ``global_time >= save_after`` (to within half a tick, see
    ``half_tick``) this process lists
    ``cells/`` each tick and, the first tick every live id has a non-empty file,
    writes the manifest: LAST, so it is the commit marker (a store with cell
    files and no manifest is not a restore point; rerun the job under a new
    store). One S3 PUT is atomic; a local write is not, so a local store is
    dev-only. Its body fields are read on the commit tick: the window tick itself
    when every cell has saved (the same instant as the cell files), later only if
    a file was late. Run the job ``save_after`` + 2 intervals and treat a missing
    manifest as a FAILED job whatever the job state says: a cell whose update
    fails softly never saves, and nothing here can raise at the end of a run (the
    harness does not close processes). The class name and the ``store`` key keep
    run_pbg's emitter redirect off it (it rewrites addresses that contain
    "emitter" and ``out_dir``/``out_uri`` keys).
    """

    config_schema = {
        "store": {"_type": "string", "_default": ""},
        "save_after": {"_type": "float", "_default": 0.0},
        "job_index": {"_type": "integer", "_default": 0},
        "colony_time": {"_type": "float", "_default": 0.0},   # colony time at this job's start
        "base_seed": {"_type": "integer", "_default": 0},
        "ecoli_interval": {"_type": "float", "_default": 1.0},
        "env_size": {"_type": "float", "_default": 30.0},
    }

    def __init__(self, config, core):
        super().__init__(config, core)
        self._written = False

    def inputs(self) -> Dict:
        return {"cells": "map[pymunk_agent]", "global_time": "float"}

    def outputs(self) -> Dict:
        return {}

    def update(self, state, interval=None) -> Dict:
        cfg = self.config
        if self._written or _num(state.get("global_time")) < float(cfg["save_after"]) - half_tick(interval):
            return {}
        from viva_ecoli_core.cache import list_sizes, save_json

        store = cfg["store"].rstrip("/")
        cells = state.get("cells") or {}
        sizes = list_sizes(f"{store}/cells")
        if not cells or not all(sizes.get(f"{cid}.json") for cid in cells):
            return {}
        save_json(build_manifest(
            cells, job_index=cfg["job_index"],
            colony_time=cfg["colony_time"] + cfg["save_after"], window=cfg["save_after"],
            base_seed=cfg["base_seed"], ecoli_interval=cfg["ecoli_interval"],
            env_size=cfg["env_size"]), f"{store}/manifest.json")
        self._written = True
        return {}
