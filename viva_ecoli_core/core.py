"""Shared infrastructure for viva_ecoli_core composites.

Provides the bigraph-schema ``core`` (with ECOLI_TYPES registered) and the
cache-loading/saving helpers used by every architecture's
``@composite_generator`` function in ``viva_ecoli_core/composites/``.
"""

from __future__ import annotations

import copy
import functools
import hashlib
import json
import os
import shutil
import socket
import tempfile
import time
import warnings
from typing import Any

try:
    import fcntl  # POSIX only; guarded so Windows imports of core.py still work.
except ImportError:  # pragma: no cover - platform dependent
    fcntl = None  # type: ignore[assignment]

import dill
from bigraph_schema import allocate_core

from viva_ecoli_core.cache import load_initial_state, save_initial_state, save_json
from viva_ecoli_core.library.cache_version import (
    REQUIRED_CACHE_CONFIG_NAMES,
    StaleCacheError,
    verify_cache_version,
    write_cache_version,
)
# Import at module load so the shared pint UnitRegistry has
# nucleotide/amino_acid/count defined before any dill.load hydrates
# a Quantity whose unit string references those names.
from viva_ecoli_core.library.unit_bridge import rebind_cache_quantities  # noqa: F401
from viva_ecoli_core.paramdb.resolve import packaged_param_db, resolve_store_param_db
from viva_ecoli_core.types import ECOLI_TYPES


__all__ = [
    "build_core",
    "register_ecoli_core",
    "register_ecoli_processes",
    "load_cache_bundle",
    "save_cache",
    "save_sim_input",
    "StaleCacheError",
    "cache_fixed_media",
    "resolve_media",
    "assert_media_applied",
]


def cache_fixed_media(cache_dir: str) -> str | None:
    """The runtime medium a per-condition cache was built for, from its own record.

    Reads ``cache_version.json`` ``build_params.fixed_media`` first, then falls back
    to ``initial_state.json`` ``environment.media_id``. Returns ``None`` when neither
    is present (a generic cache), so the caller leaves the composite's ``media``
    default unchanged. The multigen runner threads this into the composite's
    ``media`` config so a labeled condition actually runs on its intended medium —
    without it, the config default ('minimal') silently clobbered the cache's medium
    and every condition ran glucose minimal.
    """
    cv_path = os.path.join(cache_dir, "cache_version.json")
    try:
        with open(cv_path) as fh:
            build_params = (json.load(fh) or {}).get("build_params") or {}
        fixed = build_params.get("fixed_media")
        if fixed:
            return str(fixed)
    except (OSError, ValueError):
        pass
    is_path = os.path.join(cache_dir, "initial_state.json")
    try:
        with open(is_path) as fh:
            environment = (json.load(fh) or {}).get("environment") or {}
        media_id = environment.get("media_id")
        if media_id:
            return str(media_id)
    except (OSError, ValueError):
        pass
    return None


DEFAULT_MEDIA = "minimal"


def resolve_media(cache_dir: str, media: str | None = DEFAULT_MEDIA) -> str | None:
    """The medium a build should run on: explicit caller medium > cache's own > default.

    ``media`` of ``None``/``""``/the ``"minimal"`` default means "caller did not
    choose", so the cache's recorded medium (:func:`cache_fixed_media`) applies; a
    generic cache (None) leaves ``media`` unchanged. Any other value is an explicit
    caller choice and wins. Ports #1034 (which always passed the cache's
    medium); here the explicit-override path is preserved.
    """
    if media and media != DEFAULT_MEDIA:
        return media
    return cache_fixed_media(cache_dir) or media


def assert_media_applied(built_media, expected_media) -> None:
    """Post-build guard: raise if the built composite's media_id != the intended one.

    ``expected_media`` of None/"" (nothing intended) is a no-op. Makes the
    all-glucose-minimal confound (#1034) impossible to regress silently.
    """
    if expected_media and built_media != expected_media:
        raise ValueError(
            f"media guard: intended media={expected_media!r} but built composite "
            f"media_id={built_media!r} - media not applied")


def register_ecoli_core(core):
    """Register ecoli types/links onto an EXISTING bigraph-schema core.

    Behavior-preserving split of ``build_core``'s post-``allocate_core()``
    body: this is the piece a ``@composite_generator``'s ``core_extensions``
    hook needs (see ``viva_ecoli_core.composites.ecoli_baseline``) so a generic
    runner can provision a bare core via ``core_extensions`` alone, without
    calling ``build_core()`` itself. ``build_core()`` below is now just
    ``register_ecoli_core(allocate_core())``.
    """
    core.register_types(ECOLI_TYPES)
    # Register emitters as links so they're discoverable (dashboard scans
    # core.link_registry for Emitter subclasses). Parquet stays the default
    # (workspace.yaml runtime.default_emitter = parquet). Be defensive: these
    # carry heavy optional deps — register what imports successfully and never
    # let an emitter import break build_core.
    try:
        from process_bigraph.emitter import SQLiteEmitter, RAMEmitter
        core.register_link("SQLiteEmitter", SQLiteEmitter)
        core.register_link("RAMEmitter", RAMEmitter)
    except Exception:
        pass
    try:
        from viva_emitters import ParquetEmitter
        core.register_link("ParquetEmitter", ParquetEmitter)
    except Exception:
        pass
    try:
        from viva_emitters import XArrayEmitter
        core.register_link("XArrayEmitter", XArrayEmitter)
    except Exception:
        pass
    try:
        # Bounded-RAM per-cell phenotype sink for the colony composite (streams
        # a scalar panel to zarr instead of accumulating the cells map in RAM).
        from viva_ecoli_core.colony_emitter import ColonyPhenotypeRecorder
        core.register_link("ColonyPhenotypeRecorder", ColonyPhenotypeRecorder)
    except Exception:
        pass
    # Placeholder labeled-vector types so a SERIALIZED composite (the dashboard
    # composite-runner builds documents via build_generator, which doesn't run
    # the derivers' initialize() side-effects) can resolve ``overwrite[<vec>]``
    # port schemas at realize time. CountsDeriver / RnapData re-register these
    # with their real shape + element labels in initialize(); the labels are
    # what the output_metadata walker reads. Resolution only needs the type to
    # exist, so a bare array placeholder is enough.
    for _vec in ('monomer_counts_vec', 'rna_init_event_per_cistron_vec'):
        try:
            core.register_type(_vec, {'_inherit': 'array', '_data': 'int64'})
        except Exception:
            pass
    # Compose pulled-in external repos' cores. Each repo self-registers its OWN
    # processes via its build_core(core) (the cross-repo core convention), so we
    # no longer reach DOWN and register their classes here. Guarded per-repo — a
    # missing/older dep must never break build_core for the rest of viva_ecoli_core.
    #   - viva_ketchup: KetchupEstimator / KetchupDynamicEstimator
    #     (local:KetchupEstimator resolution in the ketchup composites)
    #   - viva_bioreactordesign: BiRDTransportProcess
    #     (local:BiRDTransportProcess in the mbp-03 coupled-reactor composite)
    import importlib as _il
    for _dep in ("viva_ketchup", "viva_bioreactordesign"):
        try:
            _m = _il.import_module(_dep)
            _bc = getattr(_m, "build_core", None) or getattr(
                _il.import_module(f"{_dep}.core"), "build_core", None)
            if _bc is not None:
                _bc(core)
        except Exception:
            pass
    # BiRDTransportHours: viva_ecoli_core's OWN seconds->hours adapter the coupled
    # composite wires (not part of the bioreactordesign repo), so it stays
    # registered here. See viva_ecoli_core/steps/bird_transport_hours.py.
    try:
        from viva_ecoli_core.steps.bird_transport_hours import BiRDTransportHours
        core.register_link("BiRDTransportHours", BiRDTransportHours)
    except Exception:
        pass
    # Report-card Steps (resolved by name in the comparison harness). No
    # build_composite path needs them (only the research comparison tooling does),
    # so registration is guarded-absent: it happens only if a downstream package
    # provides ``viva_ecoli_core._compare.report_cards``; otherwise a no-op.
    try:
        import importlib as _il2
        _rc = _il2.import_module("viva_ecoli_core._compare.report_cards")
        core.register_links(_rc.REPORT_CARD_STEPS)
    except ImportError:
        pass
    except Exception:  # noqa: BLE001 — never let card registration break build_core
        pass
    # viva_ecoli_core's own WCM process/step classes as first-class Registry entries.
    # The composites instantiate these DIRECTLY (the partitioned WCM
    # architecture), so without this they never enter core.link_registry —
    # used everywhere yet invisible in the dashboard Registry.
    try:
        register_ecoli_processes(core)
    except Exception:  # noqa: BLE001 — never let it break build_core
        pass
    return core


def register_ecoli_processes(core):
    """Register viva_ecoli_core's own WCM process/step classes (``viva_ecoli_core.processes.*``)
    onto ``core`` by class name, so they are first-class, discoverable Registry
    entries — not merely instantiated inside the composites. The partitioned WCM
    architecture builds these processes DIRECTLY (import + instantiate), which
    never enters the core's name registry, so the dashboard Registry couldn't see
    them even though every baseline run uses them.

    Filters to process-bigraph-native classes (``process_bigraph.Process`` /
    ``Step`` subclasses — the ``EcoliStep`` ports); vivarium-core Steps and
    unrelated classes are skipped. Best-effort + idempotent: a module that fails
    to import, or a class that fails to register, is skipped — never fatal to
    build_core. Heavy subpackages (e.g. ``viva_ecoli_core.processes.parca``) are not
    descended into. Returns the number registered.
    """
    import importlib
    import inspect
    import pkgutil

    import process_bigraph as _pb

    try:
        pkg = importlib.import_module("viva_ecoli_core.processes")
    except Exception:
        return 0
    n = 0
    for modinfo in pkgutil.iter_modules(pkg.__path__):
        if modinfo.ispkg:
            continue
        try:
            mod = importlib.import_module(f"viva_ecoli_core.processes.{modinfo.name}")
        except Exception:
            continue
        for name, obj in vars(mod).items():
            if not (inspect.isclass(obj) and obj.__module__ == mod.__name__):
                continue
            if obj in (_pb.Process, _pb.Step) or not issubclass(obj, (_pb.Process, _pb.Step)):
                continue
            try:
                core.register_link(name, obj)
                n += 1
            except Exception:
                pass
    return n


def build_core():
    """Create and configure a bigraph-schema core with ecoli types.

    Also registers ``LineageProcess`` for the ``ray:`` address protocol (item 101/109) --
    unlike other composite-specific registrations (colony's ``_register_colony_core``,
    lineage_ray_batch's ``register_ray_lineage`` via its own ``core_extensions``), this one
    lives here, on the CORE BUILDER ITSELF, because ``run_pbg.py`` only runs
    ``apply_core_extensions`` on its ``--composite-id`` branch -- the ``/compose/v1`` raw-document
    branch has no ``composite_id`` at all, so a raw ``.pbg`` document with a ``ray:LineageProcess``
    address would otherwise fail to resolve under ``PBG_CORE_BUILDER=viva_ecoli_core.core:build_core``.

    Deliberately calls ONLY ``register_ray_lineage`` (a pure registry write: ``register_types`` +
    ``register_process_class``, no Ray connection) -- NOT ``prewarm_lineage_pool``. Confirmed
    directly (``process_bigraph/protocols/ray.py:528-536``): ``RayProtocolRuntime.__init__`` calls
    ``ray.init()`` eagerly whenever Ray isn't already running. Calling ``prewarm_lineage_pool``
    unconditionally here would make EVERY caller of ``build_core()`` -- chain-dispatch's per-
    generation jobs, local scripts, tests, anything -- eagerly try to init Ray, whether or not it
    ever resolves a ``ray:`` address. Known, accepted trade-off from omitting it: a raw document
    dispatched through ``/compose/v1/run-document`` (the one path this unblocks) gets the ray:
    protocol's own DEFAULT pool sizing (``os.cpu_count()``) on first real resolution, not the
    cluster-derived ``RAY_SHARDS_DEFAULT`` -- callers on that path who need correct sizing must
    still call ``prewarm_lineage_pool`` themselves before dispatch, same as ``lineage_ray_batch``'s
    own composite_generator already does via its own ``core_extensions``.
    """
    from viva_ecoli_core.workflow.batch_lineage_ray import register_ray_lineage

    core = register_ecoli_core(allocate_core())
    register_ray_lineage(core)
    from viva_ecoli_core.hooks import install_default_hooks
    install_default_hooks(core)  # opt-in research seams; no-op unless registered
    return core


# Importing viva_ecoli_core.core also registers the pulled-in viva-ketchup composite
# *generators* (the @composite_generator decorators fire on import), so the
# dashboard's run subprocess — which does `from viva_ecoli_core.core import build_core`
# then looks up the generator in the registry — can resolve ketchup_baseline /
# ketchup_dynamic. Guarded so it's a no-op when viva-ketchup isn't installed.
try:
    import viva_ketchup.composites  # noqa: F401
except Exception:
    pass


_SKIP_CACHE_VERIFY_ENV = "VIVA_ECOLI_CORE_SKIP_CACHE_VERIFY"
_skip_cache_verify_warned = False


def _cache_verify_skipped() -> bool:
    """Whether the cache-version staleness check should be bypassed.

    Reads ``VIVA_ECOLI_CORE_SKIP_CACHE_VERIFY`` at call time (not import time) so
    tests/scripts can toggle it via ``monkeypatch.setenv`` /
    ``os.environ`` without needing a fresh process. This is an escape
    hatch for deliberate cross-version work (e.g. comparing a cache built
    on a different commit); it warns once per process so a skip never
    goes unnoticed in logs.
    """
    global _skip_cache_verify_warned
    if not os.environ.get(_SKIP_CACHE_VERIFY_ENV):
        return False
    if not _skip_cache_verify_warned:
        warnings.warn(
            f"{_SKIP_CACHE_VERIFY_ENV} is set: skipping ParCa cache "
            "staleness verification. A stale or mis-calibrated cache may "
            "load silently. Unset this env var for normal use.",
            stacklevel=2,
        )
        _skip_cache_verify_warned = True
    return True


# --- Lazy auto-build of the default wild-type cache --------------------------
#
# A fresh clone/worktree has the committed ParCa fixture
# (``models/parca/parca_state.pkl.gz``) but no ``out/cache`` (it is gitignored),
# so the first sim-touching call used to hard-fail with a StaleCacheError that
# told the user to go run ``scripts/build_cache.py`` by hand. Building from the
# shipped fixture is ~3s and idempotent, so instead we build it on demand: the
# single ``load_cache_bundle`` path every consumer (workbench, CLI, tests, CI)
# funnels through recovers automatically.
#
# Scope guards keep this safe:
#   * Only the DEFAULT wild-type slot (``out/cache``) auto-builds. A custom
#     ``cache_dir`` (a strain / condition cache) still raises loudly — it must
#     be built deliberately with the right fixture, never overwritten with the
#     wild-type one. The load path can only ever raise for a *missing* or
#     *code-drift* cache (it passes no ``expected_build_params``), both of which
#     rebuilding the wild-type fixture fixes.
#   * A file lock serializes concurrent builds (parallel sweeps / shared
#     ``out/cache`` symlinks) so they converge instead of stampeding.
#   * ``VIVA_ECOLI_CORE_NO_AUTO_CACHE=1`` opts out (deliberate cross-version work), and
#     every auto-build logs a one-line notice so it is never silent.
_AUTO_CACHE_ENV = "VIVA_ECOLI_CORE_NO_AUTO_CACHE"
_DEFAULT_CACHE_DIR = "out/cache"


def _auto_cache_disabled() -> bool:
    return os.environ.get(_AUTO_CACHE_ENV, "").strip().lower() in (
        "1", "true", "yes", "on")


def _is_default_cache_dir(cache_dir: str) -> bool:
    """True iff ``cache_dir`` names the default wild-type ``out/cache`` slot.

    Compared lexically (not via ``realpath``) so a shared-artifact symlink
    (``out/cache`` → a sibling worktree's cache) still counts as the default
    slot. Accepts both the relative default and its absolutized form.
    """
    want = os.path.normpath(_DEFAULT_CACHE_DIR)
    if os.path.normpath(cache_dir) == want:
        return True
    return os.path.normpath(os.path.abspath(cache_dir)) == \
        os.path.normpath(os.path.abspath(_DEFAULT_CACHE_DIR))


def _ensure_default_cache(cache_dir: str) -> bool:
    """Best-effort build of the default cache from the shipped ParCa fixture.

    No-op (returns False) unless auto-build is enabled and ``cache_dir`` is the
    default wild-type slot. Otherwise builds ``cache_dir`` from the committed
    fixture if it is missing/stale, under an exclusive file lock, and returns
    True if a usable cache is present afterwards. Never raises — the caller
    re-runs ``verify_cache_version`` and surfaces the original error if the
    build did not help.
    """
    if _auto_cache_disabled() or not _is_default_cache_dir(cache_dir):
        return False
    try:
        from viva_ecoli_core.cli.build_cache import _cache_is_valid, build_cache
    except Exception:
        return False

    lock_path = os.path.abspath(cache_dir) + ".build.lock"
    try:
        os.makedirs(os.path.dirname(lock_path) or ".", exist_ok=True)
    except Exception:
        pass

    def _do_build() -> bool:
        if _cache_is_valid(cache_dir):
            return True
        warnings.warn(
            f"ParCa cache at {cache_dir!r} is missing or stale, and neither the "
            "content-addressed store nor the shipped param-DB fixture "
            "(models/parca/param_db) resolved; falling back to a legacy build from "
            "a raw ParCa fixture if one is reachable. "
            f"Set {_AUTO_CACHE_ENV}=1 to disable this and fail instead.",
            stacklevel=2,
        )
        build_cache(fixture=None, cache_dir=cache_dir, if_stale=True)
        return _cache_is_valid(cache_dir)

    try:
        import fcntl
        with open(lock_path, "w") as lf:
            fcntl.flock(lf, fcntl.LOCK_EX)
            # Re-check under the lock: another process may have just built it.
            return _do_build()
    except (ImportError, OSError):
        # No fcntl (non-POSIX) or lock failure — build without the lock.
        try:
            return _do_build()
        except Exception:
            return False
    except Exception:
        return False


@functools.lru_cache(maxsize=4)
def _load_cache_bundle_cached(cache_dir):
    """Raw loader — memoized by cache_dir.

    Staleness verification is deliberately NOT done here: this function's
    result is memoized by ``cache_dir`` alone, so a check performed only on
    the first (cache-miss) call would silently stop running on every
    subsequent call for the same ``cache_dir`` within this process — and
    the escape-hatch env var wouldn't be re-read at call time either. See
    ``load_cache_bundle``, the public entry point, which verifies on every
    call before delegating to this memoized loader.
    """
    initial_state = load_initial_state(
        os.path.join(cache_dir, 'initial_state.json'))
    cache_path = os.path.join(cache_dir, 'sim_data_cache.dill')
    # Side-effectful imports (upstream vEcoli's bigraph_types) can
    # replace pint.application_registry after unit_bridge has
    # registered nucleotide/amino_acid/count on our ureg. Reassert
    # the app registry so dill.load's Quantity unpickle resolves
    # those custom units against the registry that has them.
    import pint
    from viva_ecoli_core.types.quantity import ureg
    pint.set_application_registry(ureg)
    with open(cache_path, 'rb') as f:
        cache = dill.load(f)
    rebind_cache_quantities(cache)
    return initial_state, cache


def _is_param_db_dir(cache_dir) -> bool:
    """A parameter-DB dir (``parameters.duckdb`` present, no legacy dill).

    Additive detection: a legacy bundle dir keeps its existing path untouched.
    """
    return ((os.path.exists(os.path.join(cache_dir, 'parameters.duckdb'))
             or os.path.exists(os.path.join(cache_dir, 'base_ref.json')))
            and not os.path.exists(os.path.join(cache_dir, 'sim_data_cache.dill')))


def load_param_db_loader(db_dir: str):
    """DB-backed ``LoadSimData``: cached configs and the ``__sim_data_extras__``
    live-object parameters come from the DB. Only a LEGACY bundle that still
    ships a ``chassis.pkl`` beside the DB gets a raw-object delegate (back-compat
    for pre-chassis-free dirs); fresh bundles have none."""
    from viva_ecoli_core.library.sim_data import LoadSimData
    from viva_ecoli_core.paramdb.resolve import open_and_validate

    open_and_validate(db_dir)  # structural gate (schema version, required configs)
    from viva_ecoli_core.paramdb.reader import resolve_chassis

    # Thin dir: chassis lives in the (condition-neutral) base dir; re-apply the
    # thin dir's recorded condition on the raw loader. Legacy dir: unchanged.
    from viva_ecoli_core.paramdb.reader import thin_raw_loader_kw

    chassis, _ = resolve_chassis(db_dir)
    kw = thin_raw_loader_kw(db_dir)  # condition / fixed_media (see its SCOPE note)
    return LoadSimData.from_param_db(db_dir, raw_sim_data_path=chassis, **kw)


@functools.lru_cache(maxsize=2)
def _load_param_db_core(db_dir: str):
    """Heavy DB-bundle load — memoized by ``db_dir``.

    Builds the DB-backed ``LoadSimData`` (one ``ParamDBReader``) and decodes all
    27 cached configs ONCE, plus the DB-sourced ``unique_names`` /
    ``dry_mass_inc_dict`` (from ``__sim_data_extras__``) and the founder
    ``initial_state``. In a colony run every daughter rebuilds its baseline from
    the same ``db_dir``, so without this memo the 27 configs were re-decoded per
    daughter.

    This mirrors ``_load_cache_bundle_cached`` exactly: the heavy objects are
    shared read-only across calls and ONLY the mutated ``initial_state`` is
    deep-copied (in ``_load_param_db_bundle``). Sharing is safe because the
    baseline/colony build path wraps these in a ``CachedConfigLoader`` whose
    mock ``sim_data`` carries ``unique_names`` / ``dry_mass_inc_dict``, and it
    deep-copies ``configs`` before any ``config_overrides`` mutation — the SAME
    read-only contract the legacy path already relies on. ``maxsize=2`` bounds
    memory (a colony reuses a single ``db_dir``).

    NOTE: the ``open_and_validate`` schema gate (inside ``load_param_db_loader``)
    now runs ONCE per ``db_dir`` rather than per call — intentional, and safe
    only because a content-addressed DB dir is immutable (no staleness/env-bypass
    concept applies, unlike the legacy per-call ``verify_cache_version``). Do not
    "restore" per-call validation into this memo; it would defeat the win.
    """
    loader = load_param_db_loader(db_dir)
    configs = {n: loader.get_config_by_name(n) for n in _CACHE_CONFIG_NAMES}
    apply_legacy_shims(configs)
    # ``unique_names`` / ``dry_mass_inc_dict`` are live-object parameters the
    # composite generators read straight off the bundle (ecoli_baseline.py).
    # A fresh bundle stores them in the DB's ``__sim_data_extras__`` (the getters
    # below return them with no raw object). A legacy bundle that predates the
    # extras falls back to a chassis.pkl shipped beside the DB, if one is present.
    unique_names = loader.get_unique_names()
    dry_mass_inc_dict = loader.get_dry_mass_inc_dict()
    if unique_names is None and getattr(loader, '_raw_sim_data_path', None):
        # Legacy bundle that still ships a chassis.pkl beside the DB: fall back
        # to it (back-compat). Fresh DBs carry __sim_data_extras__ and never
        # reach here.
        raw = loader._raw_loader('param_db_bundle').sim_data
        unique_names = list(
            raw.internal_state.unique_molecule
            .unique_molecule_definitions.keys())
        dry_mass_inc_dict = getattr(raw, 'expectedDryMassIncreaseDict', {})
    elif unique_names is None:
        # R1: a DB with neither __sim_data_extras__ nor a chassis.pkl cannot
        # supply the live-object parameters. Fail loud instead of building a
        # runtime with missing unique_names / dry_mass_inc_dict.
        raise RuntimeError(
            f"parameter DB {db_dir!r} has no __sim_data_extras__ and no "
            "chassis.pkl to fall back to; it predates chassis-free bundles. "
            "Re-materialize it (materialize_param_db now stores the extras).")
    if loader.get_unique_names() is not None:
        # Fresh DB (carries ``__sim_data_extras__``): the canonical runtime must
        # build NO raw/live sim_data. Fail loudly if anything constructed one.
        if getattr(loader, '_raw_loader_instance', None) is not None:
            raise RuntimeError(
                "a raw sim_data loader was instantiated while building the "
                f"runtime from fresh parameter DB {db_dir!r}; fresh DBs "
                "(with __sim_data_extras__) must never touch raw sim_data.")
    init = os.path.join(db_dir, 'initial_state.json')
    initial_state = load_initial_state(init) if os.path.exists(init) else None
    return loader, configs, unique_names, dry_mass_inc_dict, initial_state


def _load_param_db_bundle(db_dir: str) -> dict[str, Any]:
    (loader, configs, unique_names,
     dry_mass_inc_dict, initial_state) = _load_param_db_core(db_dir)
    out: dict[str, Any] = {
        'configs': configs,
        'param_db_loader': loader,
    }
    if unique_names is not None:
        out['unique_names'] = unique_names
        out['dry_mass_inc_dict'] = dry_mass_inc_dict
    if initial_state is not None:
        # Deep-copy the founder per call: ``build_document`` mutates it, and the
        # memoized core shares the SAME object across colony daughters. Mirrors
        # ``load_cache_bundle``'s legacy branch (configs shared read-only, only
        # initial_state copied).
        out['initial_state'] = copy.deepcopy(initial_state)
    return out


# --- Legacy-config shims: ONE table, applied at BOTH load sites ---------------
# Pre-existing caches / DBs carry live callables or ``{"_function", "_data"}``
# registry refs that the data-only processes no longer read. Behaviors:
#   unwrap   {"_function", "_data"} ref -> its ``_data`` payload (else untouched)
#   drop_ref pop the key iff it is a ``{"_function": ...}`` ref
#   pop      pop the key unconditionally
#   hook     call a named special-case ``fn(cfg)``
# Every rule is scoped to its key, idempotent, and tolerates a missing config.
def _recover_aa_supply_trio(cfg: dict) -> None:
    """The AA synthesis/import/export trio were live ``Metabolism`` bound methods in
    legacy bundles; recover the plain data block from the bound instance."""
    from viva_ecoli_core.library.aa_supply import (
        AA_SUPPLY_DATA_FIELDS, aa_supply_data_from_metabolism)

    for k in AA_SUPPLY_DATA_FIELDS:
        v = cfg.get(k)
        if callable(v) and hasattr(v, "__self__"):
            cfg[k] = aa_supply_data_from_metabolism(v.__self__, k)


def _unwrap(*keys):
    return [(k, "unwrap") for k in keys]


_LEGACY_SHIMS: dict[str, list] = {
    "ecoli-polypeptide-elongation": (
        _unwrap("make_elongation_rates", "elong_rate_by_ppgpp",
                "get_pathway_enzyme_counts_per_aa")
        + [(None, _recover_aa_supply_trio),
           # live ``Metabolism`` bound method; no longer read nor declared.
           ("aa_supply_scaling", "pop")]),
    "ecoli-tf-binding": [("p_promoter_bound_tf", "drop_ref")],
    "ecoli-polypeptide-initiation": _unwrap(
        "make_elongation_rates", "rna_id_to_cistron_indexes"),
    "ecoli-chromosome-replication": _unwrap(
        "get_dna_critical_mass", "make_elongation_rates"),
    "ecoli-transcript-elongation": _unwrap(
        "make_elongation_rates", "get_attenuation_stop_probabilities"),
    "ecoli-transcript-initiation": _unwrap(
        "make_elongation_rates", "synth_prob", "copy_number",
        "get_rnap_active_fraction_from_ppGpp"),
    "ecoli-metabolism": (
        _unwrap("concentration_updates", "get_import_constraints",
                "get_kinetic_constraints", "get_biomass_as_concentrations",
                "get_ppGpp_conc", "exchange_data_from_media", "get_masses")
        # legacy bundles carry the live ``metabolism`` object + bound constraints
        + [("metabolism", "pop"), ("exchange_constraints", "pop")]),
}


def _apply_shim_rules(cfg, rules) -> None:
    if not isinstance(cfg, dict):
        return
    for key, behavior in rules:
        if callable(behavior):
            behavior(cfg)
            continue
        v = cfg.get(key)
        if behavior == "unwrap":
            if isinstance(v, dict) and "_function" in v:
                cfg[key] = v.get("_data", {})
        elif behavior == "drop_ref":
            if isinstance(v, dict) and "_function" in v:
                del cfg[key]
        elif behavior == "pop":
            cfg.pop(key, None)
        else:  # pragma: no cover
            raise ValueError(f"unknown legacy-shim behavior {behavior!r}")


def apply_legacy_shims(configs) -> None:
    """Apply the unified legacy-shim table to every migrated config in ``configs``."""
    for name, rules in _LEGACY_SHIMS.items():
        _apply_shim_rules(configs.get(name), rules)


# Thin per-config entry points (kept for the regression tests / external callers).
def _unwrap_legacy_function_refs(pe_cfg: dict) -> None:
    _apply_shim_rules(pe_cfg, _LEGACY_SHIMS["ecoli-polypeptide-elongation"])


def _unwrap_legacy_tf_binding(tf_cfg) -> None:
    _apply_shim_rules(tf_cfg, _LEGACY_SHIMS["ecoli-tf-binding"])


def _strip_legacy_function_refs(cfg, keys) -> None:
    """Unwrap ``{"_function","_data"}`` refs for ``keys`` (scoped, idempotent)."""
    _apply_shim_rules(cfg, _unwrap(*keys))


def load_cache_bundle(cache_dir: str) -> dict[str, Any]:
    """Load the ParCa cache bundle from ``cache_dir``.

    Returns a flat dict containing ``initial_state`` plus whatever keys the
    underlying dill cache provides (typically ``configs``, ``unique_names``,
    ``dry_mass_inc_dict``).

    Verifies ``cache_dir`` against the current cache fingerprint
    (``viva_ecoli_core.library.cache_version.verify_cache_version``) on every call,
    raising ``StaleCacheError`` if the cache was built from a different
    ParCa fixture / sim_data / unit-bridge / composite code. Set
    ``VIVA_ECOLI_CORE_SKIP_CACHE_VERIFY=1`` to bypass this for deliberate
    cross-version work; doing so logs a one-time warning.

    If the DEFAULT wild-type cache (``out/cache``) is missing or stale, it is
    built automatically from the shipped ParCa fixture (~3s, idempotent, file
    -locked) and the load retries — so a fresh clone/worktree "just works".
    A custom ``cache_dir`` still raises ``StaleCacheError`` (it must be built
    deliberately with the right fixture). Set ``VIVA_ECOLI_CORE_NO_AUTO_CACHE=1`` to
    disable the auto-build and fail loudly instead.

    The heavy work (reading the dill, rebinding pint Quantities onto the
    shared UnitRegistry) is memoized per ``cache_dir``; ``initial_state`` is
    deep-copied because ``build_document`` mutates it, while the cache dict
    is returned by reference (read-only).
    """
    if _is_param_db_dir(cache_dir):
        return _load_param_db_bundle(cache_dir)
    if not _cache_verify_skipped():
        try:
            verify_cache_version(cache_dir)
        except StaleCacheError:
            # Default slot with no usable legacy cache: prefer a VALIDATED param
            # DB already in the content-addressed store (pull-only, never builds)
            # over building a legacy dill cache. This is the discovery seam that
            # removes the need to symlink a store DB into out/cache — the default
            # composite transparently finds the DB the ParCa CLI produced.
            if _is_default_cache_dir(cache_dir):
                store_db = resolve_store_param_db()
                if store_db is not None:
                    return _load_param_db_bundle(store_db)
                # No store DB: fall to the param-DB fixture this package SHIPS
                # (models/parca/param_db) — the DB that replaced the raw
                # parca_state.pkl.gz, so a fresh checkout loads a DB and builds no
                # legacy dill cache from a pickle (I3).
                pkg_db = packaged_param_db()
                if pkg_db is not None:
                    return _load_param_db_bundle(pkg_db)
            # Missing/stale default cache and no shipped/stored DB: build it from
            # the shipped fixture and retry. A custom-strain cache_dir is a no-op
            # here, so its original error re-raises below (built deliberately).
            _ensure_default_cache(cache_dir)
            verify_cache_version(cache_dir)
    initial_state, cache = _load_cache_bundle_cached(cache_dir)
    # The translation_supply / trna_charging selector flags were removed from
    # the elongation process config_schema (model choice is now a wiring
    # choice). Strip them from pre-existing caches so old caches still build.
    # Idempotent; safe to mutate the memoized cache once.
    pe_cfg = cache.get("configs", {}).get("ecoli-polypeptide-elongation")
    if isinstance(pe_cfg, dict):
        pe_cfg.pop("translation_supply", None)
        pe_cfg.pop("trna_charging", None)
    apply_legacy_shims(cache.get("configs", {}))
    return {"initial_state": copy.deepcopy(initial_state), **cache}


_CACHE_CONFIG_NAMES = [
    'post-division-mass-listener', 'ecoli-mass-listener', 'media_update',
    'exchange_data', 'ecoli-tf-unbinding', 'ecoli-tf-binding',
    'ecoli-equilibrium', 'ecoli-two-component-system', 'ecoli-rna-maturation',
    'ecoli-transcript-initiation', 'ecoli-polypeptide-initiation',
    'ecoli-chromosome-replication', 'ecoli-protein-degradation',
    'ecoli-rna-degradation', 'ecoli-complexation',
    'ecoli-transcript-elongation', 'ecoli-polypeptide-elongation',
    'ecoli-chromosome-structure', 'ecoli-metabolism',
    'RNA_counts_listener', 'rna_synth_prob_listener',
    'monomer_counts_listener', 'dna_supercoiling_listener',
    'ribosome_data_listener', 'rnap_data_listener',
    'unique_molecule_counts', 'allocator',
]

def _hash_file(path: str) -> str:
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b''):
            h.update(chunk)
    return h.hexdigest()


def _fingerprint_perturbations(perturbations) -> str | None:
    """Stable, JSON-safe fingerprint of an in-memory sim_data perturbation.

    ``perturbations`` is whatever strain-defining mutation was baked into the
    sim_data before the bundle was written (e.g. new_gene_cache's ``applied``
    dict of ids / indices / per-target values). It becomes a
    ``build_params['perturbations']`` value that folds into ``inputs_hash`` and
    is compared requested-vs-stored, so two perturbed strains no longer share a
    cache fingerprint (P1-6). Returns ``None`` for a falsy/absent perturbation
    (the wild-type build), a short hex digest otherwise. Never raises —
    numpy scalars / non-serializable leaves fall back to ``repr`` rather than
    crashing bundle-saving.
    """
    if not perturbations:
        return None
    if isinstance(perturbations, str):
        payload = perturbations.encode()
    else:
        payload = json.dumps(
            perturbations, sort_keys=True, default=repr).encode()
    return hashlib.sha256(payload).hexdigest()


def _resolve_n_seeds() -> int | None:
    """The fit's actual V2PARCA_N_SEEDS, for recording into build_params.

    Lazy + defensive: step_05 pulls in the heavy ParCa stack
    (stochastic_arrow, ...), which callers of the generic composite path
    (not building a cache bundle) shouldn't be forced to import. Never
    raises — a missing/broken import just records ``None`` rather than
    crashing bundle-saving (PARCA_REVIEW A9's "gracefully handle a package
    not being importable" applies here too).
    """
    try:
        from viva_ecoli_core.processes.parca.steps.step_05_fit_condition import (
            resolved_n_seeds,
        )
        return resolved_n_seeds()
    except Exception:
        return None


def _lock_owner(lock_path: str) -> str:
    """Best-effort ``pid host ts`` string a lock holder wrote, for error text."""
    try:
        with open(lock_path) as f:
            return f.read().strip() or "unknown"
    except OSError:
        return "unknown"


def _write_sim_input_bundle(loader, bundle_dir, *, seed=None, condition=None,
                            fixed_media=None, condition_manifest_hash=None,
                            new_genes=None, bundle_overrides=None,
                            bundle_manifest=None, perturbations=None,
                            sources=None):
    """Atomic, locked wrapper around :func:`_write_sim_input_bundle_into` (a3).

    The bundle is built into a sibling temp dir *beside* the target (same
    filesystem, so the final ``os.rename`` is atomic), under an exclusive
    ``flock`` on ``<bundle_dir>.lock``. Only once every artifact is written is
    the temp dir renamed into place; the previous bundle, if any, is moved to
    ``<bundle_dir>.old-<ts>`` first (rollback point) and removed on success.

    A concurrent reader therefore sees either the COMPLETE old bundle or the
    COMPLETE new one — never a half-written directory where, say,
    ``cache_version.json`` is present but ``sim_data_cache.dill`` is still being
    dill-dumped (the interleave that let ``verify_cache_version`` stamp a
    partial bundle valid, or one builder win the marker while another won the
    dill). A second concurrent BUILDER fails fast with a clear "another process
    is building this" error rather than interleaving writes.

    On Windows (no ``fcntl.flock``) the lock is skipped but the temp-dir +
    atomic-rename path still runs, so single-writer atomicity holds there too.
    """
    bundle_dir = os.path.abspath(bundle_dir)
    parent = os.path.dirname(bundle_dir) or "."
    os.makedirs(parent, exist_ok=True)

    # Preserve the rebuild-in-place condition.json auto-detection (below): the
    # PRIOR build's manifest lives in the real target, but the inner writer now
    # builds into an empty temp dir and would never see it. Resolve it here
    # from the target when the caller didn't pass one explicitly.
    if condition_manifest_hash is None:
        prior_manifest = os.path.join(bundle_dir, 'condition.json')
        if os.path.exists(prior_manifest):
            condition_manifest_hash = _hash_file(prior_manifest)

    lock_path = bundle_dir + ".lock"
    lockf = open(lock_path, "w")
    try:
        if fcntl is not None and hasattr(fcntl, "flock"):
            try:
                fcntl.flock(lockf, fcntl.LOCK_EX | fcntl.LOCK_NB)
            except BlockingIOError:
                raise RuntimeError(
                    f"another process is building {bundle_dir!r} "
                    f"(lock holder: {_lock_owner(lock_path)}); wait for it to "
                    f"finish or kill it, then retry."
                )
            lockf.write(f"{os.getpid()} {socket.gethostname()} "
                        f"{time.time():.0f}\n")
            lockf.flush()

        tmp = tempfile.mkdtemp(prefix=".build-", dir=parent)
        old = None
        try:
            _write_sim_input_bundle_into(
                loader, tmp, seed=seed, condition=condition,
                fixed_media=fixed_media,
                condition_manifest_hash=condition_manifest_hash,
                new_genes=new_genes, bundle_overrides=bundle_overrides,
                bundle_manifest=bundle_manifest, perturbations=perturbations,
                sources=sources)
            if os.path.isdir(bundle_dir):
                old = bundle_dir + f".old-{int(time.time())}"
                # An identically-named leftover from a prior crash would break
                # the rename; clear it first.
                shutil.rmtree(old, ignore_errors=True)
                os.rename(bundle_dir, old)
            os.rename(tmp, bundle_dir)
        except BaseException:
            shutil.rmtree(tmp, ignore_errors=True)
            # If we already moved the last-good bundle aside but never landed
            # the new one, restore it so the target is never left missing.
            if old is not None and not os.path.isdir(bundle_dir) \
                    and os.path.isdir(old):
                os.rename(old, bundle_dir)
            raise
        else:
            if old is not None:
                shutil.rmtree(old, ignore_errors=True)
    finally:
        lockf.close()


def _write_sim_input_bundle_into(loader, bundle_dir, *, seed=None,
                                 condition=None,
                                 fixed_media=None, condition_manifest_hash=None,
                                 new_genes=None, bundle_overrides=None,
                                 bundle_manifest=None, perturbations=None,
                                 sources=None):
    """Write the simulation-input bundle from an instantiated LoadSimData.

    Shared body of ``save_cache`` (path-based) and ``save_sim_input``
    (live-object). Emits ``initial_state.json``, ``sim_data_cache.dill``,
    ``metadata.json``, and the cache-version marker into ``bundle_dir``.

    Callers go through :func:`_write_sim_input_bundle`, which runs this into a
    sibling temp dir under a lock and atomically renames it into place — do not
    call this directly for a real cache dir, or a concurrent reader can observe
    a partially-written bundle.

    ``seed``/``condition``/``fixed_media``/``condition_manifest_hash`` are
    the actual build parameters this specific bundle was built with
    (PARCA_REVIEW A7) — recorded into ``cache_version.json``'s
    ``build_params`` (folded into ``inputs_hash``) so two bundles built with
    different parameters no longer produce byte-identical fingerprints.
    ``n_seeds`` is resolved independently (A8) since it isn't a parameter of
    ``LoadSimData`` — it governs the *fit* upstream of this bundle-writing
    step, not sim-data hydration.

    ``new_genes``/``bundle_overrides``/``bundle_manifest``/``perturbations``
    (P1-6) identify WHICH STRAIN this bundle is, so a wild-type cache and a
    new-gene / knockout / perturbed cache no longer share a fingerprint and a
    wrong-strain ``--cache-dir`` is caught by ``verify_cache_version`` instead
    of silently mis-calibrating the sim. ``perturbations`` is fingerprinted to
    a stable digest (see ``_fingerprint_perturbations``); the other three are
    recorded verbatim.

    ``sources`` (schema 3) declares the upstream artifacts this bundle was
    DERIVED FROM — each a ``{"layer","path"}`` dict, e.g. the ParCa
    ``parca_state.pkl`` chassis. It is threaded into ``write_cache_version`` so
    the ``derived_from`` provenance chain is recorded and folded into
    ``inputs_hash``. Default ``None`` (no declared chain) is backward
    compatible for callers that don't yet know their sources.
    """
    os.makedirs(bundle_dir, exist_ok=True)

    state = loader.generate_initial_state()
    save_initial_state(state, os.path.join(bundle_dir, 'initial_state.json'))

    configs = {}
    failed: list[tuple[str, Exception]] = []
    for name in _CACHE_CONFIG_NAMES:
        try:
            configs[name] = loader.get_config_by_name(name)
        except Exception as e:  # noqa: BLE001 — surface the name+error, don't lose it
            # Don't crash the whole cache build on one bad config: the
            # legacy vEcoli sim_data doesn't always expose every
            # config-getter's inputs (e.g. ``ecoli-metabolism-redux``
            # needs redux-specific attrs).  But DO print each failure
            # loudly — silently dropping ``ecoli-mass-listener`` /
            # ``ecoli-metabolism`` produces a cache that crashes the
            # online sim's Equilibrium step with a divide-by-zero on
            # ``listeners.mass.cell_mass``, which is obscure to debug.
            failed.append((name, e))
    if failed:
        print(f"  sim-input bundle: {len(failed)} config(s) failed to build "
              f"and were omitted:")
        for name, exc in failed:
            print(f"    - {name}: {type(exc).__name__}: {exc}")

    # PARCA_REVIEW A6: a bundle missing a REQUIRED config must never be
    # fingerprinted as valid — it passes verify_cache_version today and the
    # sim then dies on a divide-by-zero in listeners.mass.cell_mass /
    # crashes in Equilibrium. Abort before writing sim_data_cache.dill,
    # simData.cPickle, metadata.json, or cache_version.json: no marker means
    # verify_cache_version already refuses this bundle_dir as stale/partial
    # (same convention as an interrupted build). Unlike A3's mechanistic
    # fits, there is no opt-in bypass here — the review's fix is "hard-fail
    # the build", not "write it anyway with a flag".
    missing_required = sorted(
        name for name in REQUIRED_CACHE_CONFIG_NAMES if name not in configs)
    if missing_required:
        failed_by_name = dict(failed)
        detail = "; ".join(
            f"{name}: {type(failed_by_name[name]).__name__}: "
            f"{failed_by_name[name]}" if name in failed_by_name
            else f"{name}: not attempted"
            for name in missing_required)
        raise RuntimeError(
            f"sim-input bundle at {bundle_dir!r} is missing required "
            f"config(s) {missing_required} ({detail}). Refusing to write "
            f"sim_data_cache.dill / cache_version.json for a bundle that "
            f"would pass verify_cache_version but crash the online sim "
            f"(PARCA_REVIEW A6). Fix the underlying config-getter failure "
            f"— there is no bypass for a required config."
        )

    unique_names = list(
        loader.sim_data.internal_state.unique_molecule
        .unique_molecule_definitions.keys())

    dry_mass_inc = getattr(loader.sim_data, 'expectedDryMassIncreaseDict', {})

    cache = {
        'configs': configs,
        'unique_names': unique_names,
        'dry_mass_inc_dict': dry_mass_inc,
    }
    cache_path = os.path.join(bundle_dir, 'sim_data_cache.dill')
    with open(cache_path, 'wb') as f:
        dill.dump(cache, f)

    # NO raw SimulationData pickle is written (I3): viva_ecoli_core produces no
    # ``simData.cPickle``. The param DB (materialize_param_db) is the authoritative
    # artifact, and viva_ecoli_core's own composite uses the ``configs`` dict above.
    # The vEcoli comparison arm, which used to consume viva_ecoli_core's exported
    # ``simData.cPickle`` so the two arms shared one ParCa output, now sources its
    # OWN upstream sim_data (vecoli.py: ``$VIVA_ECOLI_CORE_UPSTREAM_SIMDATA`` / the
    # vEcoli-native ParCa cache) — the decoupling that lets the raw pickle go.

    # Record the media this bundle was BUILT for. A per-condition bundle bakes
    # media_id into its configs at generation; recording it here lets a later
    # run cheaply detect a stale/wrong-media bundle (e.g. a with_aa bundle that
    # baked 'minimal' before the condition->media fix) without loading the
    # 164MB dill. Pull it from the same configs the composite actually runs on.
    _bundle_media_id = None
    try:
        _bundle_media_id = configs.get('media_update', {}).get('media_id')
    except AttributeError:
        pass
    save_json({'unique_names': unique_names, 'media_id': _bundle_media_id},
              os.path.join(bundle_dir, 'metadata.json'))

    # A rebuild-in-place (e.g. re-running scripts/build_condition_cache.py at
    # the same --cache dir) leaves a condition.json manifest from the PRIOR
    # build already on disk; fold its hash in when no explicit
    # condition_manifest_hash/patch id was supplied. On a fresh build of a
    # patched cache there is no condition.json yet at this point (it's
    # written by the caller after save_sim_input returns), so this stays
    # None there — pass condition_manifest_hash explicitly if that ordering
    # ever changes.
    resolved_manifest_hash = condition_manifest_hash
    if resolved_manifest_hash is None:
        manifest_path = os.path.join(bundle_dir, 'condition.json')
        if os.path.exists(manifest_path):
            resolved_manifest_hash = _hash_file(manifest_path)

    build_params = {
        'condition': condition,
        'fixed_media': fixed_media,
        'seed': seed,
        'n_seeds': _resolve_n_seeds(),
        'condition_manifest_hash': resolved_manifest_hash,
        # P1-6 strain identity.
        'new_genes': new_genes,
        'bundle_overrides': bundle_overrides,
        'bundle_manifest': bundle_manifest,
        'perturbations': _fingerprint_perturbations(perturbations),
    }
    write_cache_version(bundle_dir, build_params=build_params,
                        configs=sorted(configs.keys()), sources=sources)
    print(f"Sim-input bundle saved to {bundle_dir}")


def save_cache(sim_data_path, cache_dir='out/cache', seed=0, sources=None):
    """Generate the simulation-input bundle from a dilled SimulationDataEcoli.

    Prefer ``save_sim_input(sim_data, ...)`` when the SimulationDataEcoli is
    already in memory — this entry point exists for callers that only have a
    pickle path (legacy vEcoli ``simData.cPickle``).

    ``sources`` (schema 3): the upstream artifacts consumed (e.g. the ParCa
    chassis ``{"layer":"chassis","path": sim_data_path}``), recorded into the
    cache's ``derived_from`` provenance chain. Default ``None`` is backward
    compatible.
    """
    from viva_ecoli_core.library.sim_data import LoadSimData
    loader = LoadSimData(sim_data_path=sim_data_path, seed=seed)
    _write_sim_input_bundle(loader, cache_dir, seed=seed, sources=sources)


def save_sim_input(sim_data, bundle_dir='out/cache', seed=0,
                   condition=None, fixed_media=None,
                   condition_manifest_hash=None,
                   new_genes=None, bundle_overrides=None,
                   bundle_manifest=None, perturbations=None,
                   sources=None):
    """Generate the simulation-input bundle from a live ``SimulationDataEcoli``.

    Skips the ~300 MB dill round-trip that ``save_cache`` performs to load
    sim_data from disk. Use this when you already have a hydrated
    ``SimulationDataEcoli`` in hand (e.g. straight off the parca composite or
    its fixture) — the resulting bundle is byte-for-byte equivalent to what
    ``save_cache`` would produce from the same sim_data dilled to a file.

    ``condition`` (e.g. "acetate") and ``fixed_media`` (e.g. "minimal_acetate")
    select a non-default nutrient condition so the generated initial state
    reflects that condition's growth rate / doubling time — both already live in
    the ParCa state's ``condition_to_doubling_time`` / saved media, so no refit
    is needed. Omitted → default basal / minimal (glucose).

    ``condition_manifest_hash`` (PARCA_REVIEW A7): pass the hash/id of a
    patch manifest (e.g. ``build_condition_cache.py``'s in-memory
    ``patch_record`` before its ``condition.json`` is written) when the
    caller already knows it, so it lands in ``cache_version.json``'s
    ``build_params`` on the very first build rather than only on a rebuild
    (see ``_write_sim_input_bundle``'s condition.json auto-detection).
    """
    from viva_ecoli_core.library.sim_data import LoadSimData
    kwargs = {"sim_data": sim_data, "seed": seed}
    if condition is not None:
        kwargs["condition"] = condition
    if fixed_media is not None:
        kwargs["fixed_media"] = fixed_media
    loader = LoadSimData(**kwargs)
    _write_sim_input_bundle(loader, bundle_dir, seed=seed, condition=condition,
                            fixed_media=fixed_media,
                            condition_manifest_hash=condition_manifest_hash,
                            new_genes=new_genes,
                            bundle_overrides=bundle_overrides,
                            bundle_manifest=bundle_manifest,
                            perturbations=perturbations,
                            sources=sources)
