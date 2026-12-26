"""
EcoliWCM — whole-cell E. coli model as a Process with bridge.

Wraps the full viva_ecoli_core simulation (55 biological steps) as a single
Process node with inputs/outputs connected to internal stores via
a Composite bridge. This allows the whole-cell model to be embedded
inside viva_munk colony simulations or any other bigraph composite.

The bridge maps:
    external inputs  →  internal stores
    internal stores  →  external outputs

Usage in a viva_munk document::

    'ecoli': {
        '_type': 'process',
        'address': 'local:EcoliWCM',
        'config': {'cache_dir': 'out/cache'},
        'interval': 1.0,
        'inputs': {'local': ['local']},
        'outputs': {
            'mass': ['mass'],
            'volume': ['volume'],
        },
    }

Files the config names. A document can name any path, and a service that runs
documents its users upload (compose-api) runs them with the uploaded files beside
them, so EcoliWCM loads a file its config names only when the person running the
process has set ``VIVA_ECOLI_CORE_TRUST_DOCUMENT_FILES=1`` (``TRUST_DOCUMENT_FILES_ENV``)
in its environment, and otherwise raises ``UntrustedFileError``:

* ``cache_dir`` (``''`` means ``out/cache``): a cache built beforehand by
  ``viva_ecoli_core-cache --cache DIR``. Loading it unpickles ``DIR/sim_data_cache.dill``,
  which can run any code.
* ``carry_path``: a cell's carried state, which is merged into its model and can
  add processes there that load any file. A carry file this process wrote for a
  daughter at a division needs no opt-in.

``cache_dir: 'packaged'`` (``PACKAGED_CACHE``) needs none: wild type loads the param-DB fixture shipped inside
the viva_ecoli_core package (``viva_ecoli_core/models/parca/param_db`` — the DB that replaced the raw
``parca_state.pkl.gz``, ``packaged_param_db``) directly, with no build and no temporary disk. No checkout, no
prebuilt cache, no network, no raw pickle.

``perturbations`` (``{transcription unit id: synthesis probability}``, e.g.
``{'TU00259[c]': 1.1e-3}``) fixes those units' total synthesis probability, so a strain a researcher would
otherwise ship as a prebuilt cache is stated as numbers and needs no file. A perturbed strain is still built into
a temporary directory removed at exit (not the shipped wild-type DB). It applies only with ``cache_dir:
'packaged'`` and is handed on to each daughter at a division. One process serves at most ``MAX_PACKAGED_BUILDS``
distinct inputs (wild type counts).
"""

import atexit
import functools
import math
import os
import shutil
import tempfile
import threading
import traceback
import warnings
import zlib

import numpy as np
from process_bigraph import Process, Composite

from viva_ecoli_core.colony_emitter import half_tick


#: ``cache_dir`` value: build the simulation input from the ParCa state this package ships (module docstring).
PACKAGED_CACHE = 'packaged'

# The owner's opt-in (viva_ecoli_core/trust.py; module docstring), shared with the `method` type's imports.
from viva_ecoli_core.trust import TRUST_DOCUMENT_FILES_ENV, UntrustedFileError, trusted  # noqa: E402,F401

# The package's own copy (a symlink to models/parca/ in a checkout, package data once installed), not
# data_loader._DEFAULT_PATH, which prefers the ParCa state of a workspace found by walking up from the working
# directory.
_PACKAGED_PARCA_STATE = os.path.join(
    os.path.dirname(os.path.abspath(__file__)), 'models', 'parca', 'parca_state.pkl.gz')


# Carry files this process wrote for daughters at a division (_handle_division): the cell's own state, not a
# document's, so a daughter loads one without the opt-in.
_DIVISION_CARRIES = set()


def _require_trust(what, why):
    """Refuse to load ``what``, which EcoliWCM's config named, unless the person running the process opted in."""
    if not trusted():
        raise UntrustedFileError(
            f"EcoliWCM will not load {what}: {why}, and its config, which a document can set, named it. If you "
            f"trust the document and its files, set {TRUST_DOCUMENT_FILES_ENV}=1 in the environment of the process "
            f"that runs it.")


#: Most packaged inputs one process builds (wild type counts), each ~250 MB of temporary disk kept until exit: a
#: document with a cell per distinct strain would otherwise fill the disk.
MAX_PACKAGED_BUILDS = 3

#: ``functools.cache`` does not lock its body, and a document can run its cells on threads (Composite's
#: ``parallel_processes``): without this, threads all pass the count below before any build finishes, and the same
#: input is built more than once. One build at a time, held by ``_resolve_cache_dir``.
_PACKAGED_BUILD_LOCK = threading.Lock()


@functools.cache
def _packaged_cache_dir(perturbations=()):
    """The simulation input for the packaged ParCa artifact (with ``perturbations``, as ``_perturbation_key``
    returns them, fixed), once per process and per set of perturbations. This body runs only for an input not
    resolved/built yet, and only under ``_PACKAGED_BUILD_LOCK``, so ``currsize`` is how many are.

    Wild type (no perturbations) resolves the param-DB fixture this package SHIPS (``packaged_param_db``,
    ``models/parca/param_db``) and loads it directly — no build, no raw pickle, no temporary disk (I3).

    A perturbed strain needs a *fitted* ``sim_data`` object to mutate, which the shipped param DB does not
    carry (it stores the precomputed state, not the fit machinery). If a raw ParCa fixture is reachable the
    legacy build path still serves it; in a DB-only package it is not, so the perturbed-packaged path raises a
    clear ``NotImplementedError`` naming the fit route (``resolve_or_build`` / ``viva-ecoli-core-parca``) rather
    than crashing opaquely on a missing pickle (I3)."""
    from viva_ecoli_core.cli.build_cache import build_cache

    if not perturbations:
        from viva_ecoli_core.paramdb.resolve import packaged_param_db
        db = packaged_param_db()
        if db is not None:
            return db
        # No shipped DB (e.g. a workspace that ships only a legacy raw fixture):
        # fall through to the legacy build from _PACKAGED_PARCA_STATE below.

    if _packaged_cache_dir.cache_info().currsize >= MAX_PACKAGED_BUILDS:
        raise ValueError(
            f"this process has built {MAX_PACKAGED_BUILDS} packaged inputs (each wild type or one distinct set of "
            f"perturbations, ~250 MB of temporary disk, kept until it exits), the most it builds: put the strains in "
            f"separate runs")
    if perturbations and not os.path.exists(_PACKAGED_PARCA_STATE):
        raise NotImplementedError(
            "cache_dir='packaged' with perturbations needs a fitted sim_data object to mutate, but this package "
            "ships only a param-DB fixture (models/parca/param_db), not a raw parca_state. A perturbed strain "
            "requires a ParCa fit: build a content-addressed DB for the strain with resolve_or_build(...) "
            "(viva-ecoli-core-parca) and pass its directory as cache_dir, or supply a raw parca_state.pkl.gz. "
            "Wild-type 'packaged' (no perturbations) loads the shipped DB directly, no fit needed.")
    root = tempfile.mkdtemp(prefix='viva-ecoli-core-packaged-cache-')
    atexit.register(shutil.rmtree, root, ignore_errors=True)
    cache_dir = os.path.join(root, 'cache')
    build_cache(_PACKAGED_PARCA_STATE, cache_dir, perturbations=dict(perturbations))
    return cache_dir


def _perturbation_key(perturbations):
    """The ``perturbations`` config as a hashable, order-free tuple of ``(unit id, float probability)``, empty for wild
    type; a value ``check_perturbations`` refuses is refused here, before anything is built."""
    from viva_ecoli_core.cli.build_cache import check_perturbations

    return tuple(sorted(check_perturbations(perturbations).items()))


def _resolve_cache_dir(cache_dir, perturbations=None):
    """The directory EcoliWCM loads its simulation input from, for its ``cache_dir`` and ``perturbations`` config."""
    key = _perturbation_key(perturbations)
    if key and cache_dir != PACKAGED_CACHE:
        raise ValueError(
            f"perturbations apply only to cache_dir {PACKAGED_CACHE!r}, which builds the input from numbers; "
            f"{cache_dir or 'out/cache'!r} is a cache built beforehand, which already holds its strain")
    if cache_dir == PACKAGED_CACHE:
        # No argument for wild type: the one cache entry the rest of the package (and its tests) share.
        with _PACKAGED_BUILD_LOCK:
            return _packaged_cache_dir(key) if key else _packaged_cache_dir()
    cache_dir = cache_dir or 'out/cache'
    _require_trust(
        f"the cache directory {cache_dir!r}",
        f"loading it unpickles {os.path.join(cache_dir, 'sim_data_cache.dill')}, which can run any code (cache_dir "
        f"{PACKAGED_CACHE!r} builds the simulation input from the ParCa state viva_ecoli_core ships instead)")
    return cache_dir


def _length_from_volume(volume, radius=0.5):
    """Capsule cell length (um) from volume (fL ~ um^3): V = (4/3)pi r^3 + pi r^2 a,
    l = a + 2r. A non-positive volume gives the minimum (a sphere, 2r)."""
    if volume <= 0:
        return 2.0
    cylinder_a = (volume - (4 / 3) * math.pi * radius**3) / (math.pi * radius**2)
    return max(2 * radius, cylinder_a + 2 * radius)


def _daughter_seed(seed, cell_id):
    """Independent RNG seed for one colony cell: (seed + i + 1) collided across
    cells; this hashes the mother's seed, the lineage-encoding id (zlib.crc32,
    stable across processes unlike str hash) and the depth, as the lineage path
    derives its per-generation seeds."""
    from viva_ecoli_core.workflow.lineage import _derive_generation_seed

    return _derive_generation_seed(
        seed, zlib.crc32(str(cell_id).encode()), str(cell_id).count('_'))


def _restored_seed(seed, cell_id, job_index):
    """RNG seed of a cell restored by job ``job_index`` of a colony chain: the
    base seed, the cell's id and the job index mixed by the lineage path's own
    ``_derive_generation_seed``, so a cell's stream differs from job to job and
    from every sibling's (the cell's previous stream is not carried)."""
    from viva_ecoli_core.workflow.lineage import _derive_generation_seed

    return _derive_generation_seed(seed, zlib.crc32(str(cell_id).encode()), job_index)


def colony_cell(body, *, transport, interval, **config):
    """Complete a pymunk body dict into a colony cell: embed its EcoliWCM process
    node and initialize the stores EcoliWCM writes to. The ONE wiring shared by
    founders (colony.py), division daughters (``EcoliWCM._handle_division``) and
    restored cells, so a division/restore never builds a cell the founders do not:
    ``agent_id``/``location``/``angle`` drive daughter placement and ``agents`` is
    the wire the division update writes ``{_remove, _add}`` to. ``config`` is the
    cell's EcoliWCM config (the caller's; ``transport`` is added so daughters
    inherit local-vs-ray). The wiring below leaves ``chromosome_state`` unwired, so
    the cell does not compute it (``emit_chromosome_state`` False unless a caller
    passes it)."""
    body['ecoli'] = {
        '_type': 'process',
        'address': f'{transport}:EcoliWCM',
        'config': {'emit_chromosome_state': False, **config, 'transport': transport},
        'interval': interval,
        'inputs': {
            'local': ['local'],
            'agent_id': ['id'],
            'location': ['location'],
            'angle': ['angle'],
        },
        'outputs': {
            'mass': ['mass'],
            'length': ['length'],
            'volume': ['volume'],
            'exchange': ['exchange'],
            'agents': ['..', '..', 'cells'],
        },
    }
    body.setdefault('local', {})
    body.setdefault('volume', 0.0)
    body.setdefault('exchange', {})
    # Pre-populate the shared-field species keys. A map[float] store only
    # receives a process's update on keys that already exist — an empty
    # ``local``/``exchange`` silently drops CellFieldExchange's sampled
    # concentrations and this cell's reported uptake (verified: empty map ->
    # writes dropped; pre-keyed -> writes land). So the field never couples
    # unless the keys are seeded here.
    for _k in (config.get('field_species') or {}):
        body['local'].setdefault(_k, 0.0)
        body['exchange'].setdefault(_k, 0.0)
    return body


def _refuse_existing_local(path):
    """Two runs sharing a carry directory would overwrite each other's file and a
    cell would load ANOTHER run's state: refuse a local file that already exists.
    For an s3:// prefix this cannot be checked here (no HEAD in
    ``cache.save_json``): the caller must pass a run-unique prefix (include the
    run id)."""
    if not path.startswith('s3://') and os.path.exists(path):
        raise FileExistsError(
            f"carry file {path} already exists: carry_dir must be unique per run")


def _mag(value, default=0.0):
    """Coerce a possibly unit-carrying mass/volume reading to a plain float.

    Depending on the ParCa cache, the WCM ``listeners.mass`` fields come back
    as pint ``Quantity`` objects (e.g. femtograms) rather than bare floats, and
    ``float(Quantity)`` raises. The numeric magnitude is already in the unit the
    bridge has always assumed (fg for mass, fL for volume — it used bare
    ``float()`` before units were added), so take ``.magnitude`` when present.
    """
    if value is None:
        return float(default)
    return float(getattr(value, 'magnitude', value))


class EcoliWCM(Process):
    """Whole-cell E. coli as a single Process with bridge to internals.

    Holds an internal Composite (the full viva_ecoli_core model) and exposes
    selected internal stores as external ports. Built lazily on first
    update() to avoid heavy imports at discovery time.
    """

    # Structured contract — what this process reads, computes, and writes.
    # Surfaced by the workbench loom (card contract band + Inspector) and by
    # ``bigraph_schema.contract.resolve_contract``. Each port bridges an
    # internal store of the embedded 55-process whole-cell model.
    contract = {
        "summary": (
            "Whole-cell E. coli as one process — the full viva_ecoli_core model "
            "(transcription, translation, metabolism, replication, …) embedded "
            "via a Composite bridge, exposing a handful of colony-facing ports."
        ),
        "inputs": {
            "local": "Local environment metabolite concentrations (mM) the cell senses/imports.",
            "agent_id": "This cell's unique id within the colony.",
            "location": "Cell centroid (x, y) in the 2D environment (µm).",
            "angle": "Cell body orientation (radians).",
        },
        "outputs": {
            "mass": "Dry-mass increment this step (fg), accumulated onto the physical body.",
            "length": "Updated cell length (µm) from biomass growth.",
            "volume": "Updated cell volume (µm³).",
            "exchange": "Net metabolite exchange fluxes with the environment (counts/step).",
            "agents": "Division events written to the colony agents map ({_add: daughter, _remove: mother}).",
        },
        "assumptions": [
            "Each cell runs an independent whole-cell model; cells couple only through pymunk physics + the shared environment.",
            "The inner Composite is built lazily on first update() and needs a ParCa cache.",
            "The embedded model's own emitter is minimized (global_time only) to avoid a per-cell RAM leak in growing colonies.",
        ],
    }

    config_schema = {
        # The simulation input: 'packaged', or a prebuilt cache directory ('' = out/cache) that is loaded only with
        # VIVA_ECOLI_CORE_TRUST_DOCUMENT_FILES=1 in the environment (see the module docstring).
        'cache_dir':      {'_type': 'string', '_default': ''},
        # With cache_dir 'packaged': {transcription unit id: synthesis probability} to fix in the built input. Held as
        # the document wrote it, and serialized as it is (viva_ecoli_core/types/perturbation_map.py): a typed map would coerce a
        # document's "x", true or null to 0.0 (a unit fixed at zero) before check_perturbations could refuse it, and an
        # untyped field is dropped when the composite is saved.
        'perturbations':  {'_type': 'PerturbationMap', '_default': {}},
        'seed':           {'_type': 'integer', '_default': 0},
        'molecule_map':   {'_default': {}},
        # Shared colony field: {field_name: ecoli exchange key}, e.g.
        # {'glucose': 'GLC[p]', 'acetate': 'AC[p]', 'co2': 'CO2[p]'}. When set,
        # the cell reports per-tick uptake/secretion amounts on ``exchange`` for
        # CellFieldExchange, and only molecule_map'd field species are pushed
        # into boundary.external (so secreted species diffuse in the field
        # without being fed back as a sensed external concentration).
        'field_species':  {'_default': {}},
        # Transport for daughters spawned at division — 'local' or 'ray'.
        # Threaded through so a Ray colony's daughters are also Ray actors.
        'transport':      {'_type': 'string', '_default': 'local'},
        # Optional realistic starting body mass (fg) for daughters, mirroring
        # the colony's init_mass so units stay coherent across generations.
        'init_mass':      {'_default': None},
        # Colony environment edge (um) so division places daughters within the
        # actual environment bounds (not a hard-coded default).
        'env_size':       {'_default': 30},
        # Per-cell carry (a faithful daughter, or a mid-cycle restore). Both are
        # REFERENCES (a path or s3:// URI), never arrays: config is deep-copied
        # into every emitter-history record and shipped to the Ray shard, so the
        # ~10 MB cell state must stay on disk/S3. ``carry_path`` is the JSON this
        # cell is restored from (empty = a fresh cell from the ParCa cache);
        # ``carry_dir`` is where this cell writes its daughters' carry files
        # (empty = a private temp dir, local transport only: a Ray shard on
        # another node cannot read it, so a remote colony sets an s3:// prefix).
        'carry_path':     {'_type': 'string', '_default': ''},
        'carry_dir':      {'_type': 'string', '_default': ''},
        # Whole-colony save at the end of a chain window (see colony.py): at its
        # first update with job-elapsed within half a tick (``half_tick``) of
        # ``save_after`` this cell writes its own
        # carry file to ``<save_dir>/<agent_id>.json`` (empty save_dir = never).
        # A cell born at job-elapsed e inherits ``save_after - e``; one born at or
        # past the window gets its birth carry written there directly.
        'save_dir':       {'_type': 'string', '_default': ''},
        'save_after':     {'_type': 'float', '_default': 0.0},
        # Whether update() computes and returns ``chromosome_state`` (a snapshot for
        # visualization). The colony never wires that output, so ``colony_cell``
        # turns it off; any other caller keeps the default.
        'emit_chromosome_state': {'_type': 'boolean', '_default': True},
        # Which daughters continue at a division: 'all' (both, the colony) or 'first' (daughter 0 only, so a run
        # follows ONE lineage through the generations at the cost of one cell, not a doubling colony). Daughters
        # inherit it, so a lineage stays a lineage.
        'lineage': {'_type': 'string', '_default': 'all'},
    }

    def initialize(self, config):
        # ``transport`` becomes the process address of this cell's daughters (colony_cell), and a document can set it.
        if config.get('transport', 'local') not in ('local', 'ray'):
            raise ValueError(f"EcoliWCM transport must be 'local' or 'ray', not {config.get('transport')!r}")
        if config.get('lineage', 'all') not in ('all', 'first'):
            raise ValueError(f"EcoliWCM lineage must be 'all' or 'first', not {config.get('lineage')!r}")
        self._composite = None
        self._released = False  # set once the cell has divided: its model is gone for good
        self._agent_id = None   # the colony id of this instance's first update
        self._prev_mass = 0.0
        self._prev_volume = 0.0
        self._prev_length = 2.0
        self._prev_exchange = {}  # cumulative env.exchange baseline per field species
        self._elapsed = 0.0     # job-elapsed: the sum of the intervals this cell ran
        self._saved = False     # the end-of-window carry file is written once

    def inner_composite(self):
        """The full inner whole-cell ``Composite`` this process wraps.

        The ``inner_composite()`` convention marks this as a "Composite Process"
        and lets tooling (the workbench loom Explorer) drill from this single
        ``EcoliWCM`` node into the 55-process model it embeds. Built lazily (same
        path as ``update()``), so browsing a colony only pays the ParCa cost for
        the cell actually opened.
        """
        self._refuse_if_released()
        if self._composite is None:
            self._build_composite()
        return self._composite

    def _refuse_if_released(self):
        """A cell that has divided has dropped its model for good (``_release``).
        Rebuilding it from config would resurrect the dead mother from its own birth
        carry file (or as a fresh ParCa cell), so any later use raises instead."""
        if self._released:
            raise RuntimeError(
                f"EcoliWCM {self._agent_id!r} has divided and released its model; "
                "it must not be updated, saved or inspected again")

    def _release(self):
        """Drop the inner model of a cell that has just divided. Called only after
        its daughters' carry files are written: the daughters continue the cell from
        those files, so the mother's multi-hundred-MB model is dead weight."""
        from viva_ecoli_core.colony_emitter import release_memory

        self._composite = None
        self._released = True
        release_memory()

    def inputs(self):
        return {
            'local': 'map[millimolar]',       # environment metabolite concentrations (mM)
            'agent_id': 'string',
            'location': 'tuple[micrometer,micrometer]',  # cell centroid (x, y) in µm
            'angle': 'radian',                # body orientation (rad)
        }

    def _build_composite(self):
        """Lazily construct the internal viva_ecoli_core Composite with bridge."""
        from viva_ecoli_core.core import build_core
        from viva_ecoli_core.composites.ecoli_baseline import baseline
        # Import types to trigger resolve dispatch registration
        import viva_ecoli_core.types  # noqa: F401

        carry_path = self.config.get('carry_path') or ''
        if carry_path and carry_path not in _DIVISION_CARRIES:
            _require_trust(f"the carry file {carry_path!r}",
                           "its state is merged into the cell's model, where it can add processes that load any file")
        cache_dir = _resolve_cache_dir(self.config.get('cache_dir', ''), self.config.get('perturbations'))
        seed = int(self.config.get('seed', 0))

        internal_core = build_core()

        # Embedded inner WCM: its in-RAM emitter history is NEVER read — the
        # bridge reads composite.state directly (see _read_outputs /
        # _read_chromosome_state). So build the inner composite with the minimal
        # global_time-only RAMEmitter instead of the default full-state capture
        # (bulk ~25k molecules + four unique-molecule node arrays appended every
        # tick into an unbounded, never-read history). That full capture is a
        # ~7.7 MB/sim-s per-cell RSS leak that OOM-kills a growing colony — found
        # in the colonies investigation and localized to this inner emitter.
        #
        # This selection is threaded through baseline()'s own ``emitter="null"``
        # parameter rather than by mutating the module-global
        # ``_NULL_EMITTER_OVERRIDE`` flag directly: baseline() already owns that
        # global's full set/restore lifecycle, scoped to this single call (see
        # ecoli_baseline.py's ``elif emitter == "null"`` branch + its
        # ``finally``). A caller-managed save/restore around a raw global
        # mutation (the previous approach here) has no such guarantee — any new
        # embedding path that forgets the restore step silently re-inherits the
        # full-state RAMEmitter default (CD2 pipeline audit, P2-8).
        document = baseline(
            core=internal_core, seed=seed, cache_dir=cache_dir,
            emitter="null")

        # Use the full document directly — preserves agents wrapper.
        # The division step's '..' wire to parent agents will resolve to
        # the empty agents dict when there's no outer container, which is
        # safe because division won't trigger until t=~2500s.
        if carry_path:
            from viva_ecoli_core.cache import load_initial_state
            from viva_ecoli_core.composites._helpers import seed_mass_listener
            from viva_ecoli_core.workflow.lineage import (
                apply_carry_clock, apply_carry_state)

            carry = load_initial_state(carry_path)
            clock = carry.pop('_clock', 0.0)
            agent = document['state']['agents']['0']
            apply_carry_state(agent, carry)
            agent['listeners']['mass'] = {'dry_mass': 0.0, 'cell_mass': 0.0}
            seed_mass_listener(agent, internal_core)
            apply_carry_clock(document['state'], agent, clock)

        self._composite = Composite(document, core=internal_core)

        # Seed previous values for delta computation
        cell_state = self._composite.state.get('agents', {}).get('0', {})
        mass_data = cell_state.get('listeners', {}).get('mass', {})
        self._prev_mass = _mag(mass_data.get('dry_mass'), 0.0)
        self._prev_volume = _mag(mass_data.get('volume'), 0.0)
        if carry_path:
            self._prev_length = _length_from_volume(self._prev_volume)

        # Seed the cumulative-exchange baseline so the first field delta is 0,
        # not a jump from the full running total.
        field_species = self.config.get('field_species') or {}
        if field_species:
            from viva_ecoli_core.steps.derivers.exchange_flux_listener import resolve_exchange_key
            env_exchange = cell_state.get('environment', {}).get('exchange', {}) or {}
            for field_name, key in field_species.items():
                v = resolve_exchange_key(env_exchange, key)
                self._prev_exchange[field_name] = float(v) if v is not None else 0.0

    def save_carry(self, path):
        """Write this cell's live state to ``path`` (JSON, local or s3://) so a
        new cell can resume it via ``carry_path``: the four divisible stores plus
        the inner clock (chromosome division deadlines are absolute on it).
        Injected extra stores and the ``lysed`` latch are NOT saved: exact for the
        baseline, not for a dosed / lysis run."""
        from viva_ecoli_core.cache import save_initial_state
        from viva_ecoli_core.library.division import CORE_DIVISIBLE_KEYS

        cell = self.inner_composite().state['agents']['0']
        payload = {k: cell[k] for k in CORE_DIVISIBLE_KEYS}
        payload['_clock'] = float(self._composite.state['global_time'])
        save_initial_state(payload, path)

    def _read_chromosome_state(self):
        """Extract chromosome state snapshot for visualization."""
        cell = self._composite.state.get('agents', {}).get('0', self._composite.state)
        unique = cell.get('unique', {})

        # Full chromosomes
        fc = unique.get('full_chromosome')
        n_chromosomes = 0
        if fc is not None and hasattr(fc, 'dtype') and '_entryState' in fc.dtype.names:
            n_chromosomes = int(fc['_entryState'].sum())

        # Active replisomes (replication forks)
        rep = unique.get('active_replisome')
        fork_coords = []
        n_forks = 0
        if rep is not None and hasattr(rep, 'dtype') and '_entryState' in rep.dtype.names:
            active = rep[rep['_entryState'].view(np.bool_)]
            n_forks = len(active)
            if n_forks > 0 and 'coordinates' in rep.dtype.names:
                fork_coords = active['coordinates'].tolist()

        # Active RNAPs
        rnap = unique.get('active_RNAP')
        n_rnap = 0
        rnap_coords = []
        if rnap is not None and hasattr(rnap, 'dtype') and '_entryState' in rnap.dtype.names:
            active_rnap = rnap[rnap['_entryState'].view(np.bool_)]
            n_rnap = len(active_rnap)
            if n_rnap > 0 and 'coordinates' in rnap.dtype.names:
                rnap_coords = active_rnap['coordinates'].tolist()

        # Mass breakdown
        mass_data = cell.get('listeners', {}).get('mass', {})

        return {
            'n_chromosomes': n_chromosomes,
            'n_forks': n_forks,
            'fork_coords': fork_coords,
            'n_rnap': n_rnap,
            'rnap_coords': rnap_coords,
            'dry_mass': _mag(mass_data.get('dry_mass'), 0),
            'protein_mass': _mag(mass_data.get('protein_mass'), 0),
            'rna_mass': _mag(mass_data.get('rRna_mass'), 0) +
                        _mag(mass_data.get('tRna_mass'), 0) +
                        _mag(mass_data.get('mRna_mass'), 0),
            'dna_mass': _mag(mass_data.get('dna_mass'), 0),
        }

    def _read_outputs(self):
        """Read mass/volume from internal composite, compute length."""
        cell = self._composite.state.get('agents', {}).get('0', self._composite.state)
        mass_data = cell.get('listeners', {}).get('mass', {})
        cur_mass = _mag(mass_data.get('dry_mass'), 0.0)
        cur_volume = _mag(mass_data.get('volume'), 0.0)
        growth = _mag(mass_data.get('growth'), 0.0)

        d_mass = cur_mass - self._prev_mass
        d_volume = cur_volume - self._prev_volume
        self._prev_mass = cur_mass
        self._prev_volume = cur_volume

        d_mass_physical = max(0.0, d_mass)

        # Compute length from volume using capsule geometry:
        # V = (4/3)πr³ + πr²a, l = a + 2r
        length = _length_from_volume(cur_volume)
        d_length = length - self._prev_length
        self._prev_length = length

        exchange = {}
        if growth != 0.0:
            exchange['biomass'] = growth

        # Per-tick metabolite amounts for the shared colony field (opt-in via
        # field_species: {field_name: ecoli exchange key}). environment.exchange
        # is a CUMULATIVE signed count (negative = uptake, positive = secretion),
        # so difference it, then convert counts -> a field "amount" such that
        # CellFieldExchange's ΔC = amount / bin_volume(µm³) lands in mM:
        #   amount = Δcounts · 1e18 / N_A   (independent of bin volume).
        # Sign flows through: glucose Δ<0 depletes its field; acetate/CO2 Δ>0
        # build theirs.
        field_species = self.config.get('field_species') or {}
        if field_species:
            from viva_ecoli_core.steps.derivers.exchange_flux_listener import resolve_exchange_key
            AMOUNT_PER_COUNT = 1e18 / 6.02214076e23  # mM·µm³ per molecule
            env_exchange = cell.get('environment', {}).get('exchange', {}) or {}
            for field_name, key in field_species.items():
                cur = resolve_exchange_key(env_exchange, key)
                cur = float(cur) if cur is not None else 0.0
                prev = self._prev_exchange.get(field_name, cur)
                exchange[field_name] = (cur - prev) * AMOUNT_PER_COUNT
                self._prev_exchange[field_name] = cur

        return d_mass_physical, d_length, d_volume, exchange

    def outputs(self):
        return {
            'mass': 'femtogram',          # dry-mass increment (fg)
            'length': 'micrometer',       # cell length (µm)
            'volume': 'femtoliter',       # cell volume (fL)
            'exchange': 'map[float]',     # net metabolite exchange (counts/step)
            'agents': 'map[map]',         # division events ({_add, _remove})
            'chromosome_state': 'map',    # snapshot of chromosome for visualization
        }

    def update(self, state, interval):
        # The engine keys cells by ``id(shadow)`` and skips ``init_cell`` for an id it
        # has seen, so a reused id would serve one cell this instance's model. An
        # instance serves exactly one colony id: the first id it is updated for. (No
        # id on the wire, e.g. a standalone embed: nothing to check.)
        agent_id = state.get('agent_id')
        if agent_id is not None:
            if self._agent_id is None:
                self._agent_id = agent_id
            elif agent_id != self._agent_id:
                raise RuntimeError(
                    f"EcoliWCM serving {self._agent_id!r} was updated for {agent_id!r}: "
                    "a reused engine id would hand one cell another cell's model")
        self._refuse_if_released()
        if self._composite is None:
            try:
                self._build_composite()
            except Exception as e:
                # A cell restored from a carry file must never run dead: a bad
                # file/cache raises instead of the zero-output resilience below.
                # Nor may a refused file, or a packaged cell, whose failed build
                # would repeat every tick, pass for a dead cell. Nor a cell whose
                # document states perturbations: a mismatched config would run as a
                # cell that is not the strain it names.
                if (self.config.get('carry_path') or self.config.get('perturbations') not in (None, {})
                        or isinstance(e, UntrustedFileError)
                        or self.config.get('cache_dir') == PACKAGED_CACHE):
                    raise
                print(f"[EcoliWCM] _build_composite failed: {e}")
                traceback.print_exc()
                return {'mass': 0.0, 'volume': 0.0, 'exchange': {}}
        self._elapsed += float(interval)

        # Push external concentrations directly into internal boundary
        local = state.get('local') or {}
        mol_map = self.config.get('molecule_map', {})
        cell_state = self._composite.state.get('agents', {}).get('0', self._composite.state)
        boundary = cell_state.get('boundary', {}).get('external', {})
        if isinstance(boundary, dict):
            # In shared-field mode only declared external nutrients (those in
            # molecule_map) are sensed; secreted species (acetate, CO2) still
            # diffuse in the field but are not injected as external readings.
            only_mapped = bool(self.config.get('field_species'))
            for mc_name, conc in local.items():
                if only_mapped and mc_name not in mol_map:
                    continue
                ecoli_name = mol_map.get(mc_name, mc_name)
                boundary[ecoli_name] = float(conc)

        # Run the internal composite directly. Detect division three ways
        # (the inner Division step's mass-threshold path doesn't set the
        # `divide` flag — it emits a structural `_remove`+`_add` on the
        # inner agents map — so flag-watching alone misses natural division):
        #   (a) exception with "divide"/"DIVISION" in the message
        #   (b) `divide: True` written by MarkDPeriod into agents.0.divide
        #   (c) the inner agents map changed across run() — mother removed
        #       or daughter ids added
        agents_before = set((self._composite.state.get('agents') or {}).keys())
        division_fired = False
        try:
            self._composite.run(interval)
        except Exception as e:
            # A builtin computation error (e.g. ZeroDivisionError, whose message
            # contains the substring "division") is a real failure, not a
            # division signal — surface it instead of mislabeling it as a
            # division or swallowing it into a zero-output return that masks the
            # bug. Only a genuine division (a structural agents-map update raised
            # through by process-bigraph) is treated as one; other unexpected
            # non-code exceptions keep the pre-existing zero-output colony
            # resilience.
            from viva_ecoli_core.library.division import (
                is_division_exception, NON_DIVISION_ERRORS)
            if is_division_exception(e):
                warnings.warn(
                    f"EcoliBridge: treating a raised exception as a division "
                    f"signal at interval={interval}: {e!r}")
                division_fired = True
            elif isinstance(e, NON_DIVISION_ERRORS):
                raise
            if not division_fired:
                return {'mass': 0.0, 'volume': 0.0, 'exchange': {}}

        # ``divide`` alone should not be seen without the agents map changing:
        # MarkDPeriod and Division are Steps that settle in the same time slice, and
        # Division returns {} unless ``divide`` is set AND two chromosomes exist.
        # That is expected from the code, not established by a run: no real division
        # run reached the RuntimeError below, so none showed the flag without the
        # agents map changing. If it ever does (an inconsistent state),
        # _handle_division raises instead of minting fresh daughters
        # (select_carry_daughters).
        cell = self._composite.state.get('agents', {}).get('0', self._composite.state)
        if cell.get('divide', False):
            division_fired = True

        agents_after = set((self._composite.state.get('agents') or {}).keys())
        if agents_before and agents_before != agents_after:
            division_fired = True

        if division_fired:
            return self._handle_division(state, interval)

        # Normal: read outputs and return deltas
        d_mass, d_length, d_volume, exchange = self._read_outputs()

        # End of a chain window: save this cell itself (a shard actor exposes no
        # way for the driver to ask for it). A dividing cell does not reach here:
        # its daughters carry the save (see _handle_division).
        # ``_elapsed`` is a float sum of the interval, so the window is met to within half a
        # tick (``half_tick``), as the recorder and the manifest writer meet it.
        save_dir = self.config.get('save_dir') or ''
        if (save_dir and not self._saved
                and self._elapsed >= float(self.config.get('save_after') or 0.0) - half_tick(interval)):
            path = f"{save_dir.rstrip('/')}/{state['agent_id']}.json"
            _refuse_existing_local(path)
            self.save_carry(path)
            self._saved = True

        out = {
            'mass': d_mass,
            'length': d_length,
            'volume': d_volume,
            'exchange': exchange,
        }
        if self.config.get('emit_chromosome_state', True):
            out['chromosome_state'] = self._read_chromosome_state()
        return out

    def _handle_division(self, state, interval):
        """Handle WCM division: produce the daughter cells in the colony (both, or daughter 0 for a lineage).

        ``interval`` is the mother's current tick interval (passed in from
        ``update``); daughters inherit it so they tick at the same cadence
        as the rest of the colony. (``self.config`` does not declare
        ``interval`` — it lives on the wire, not in process config.)"""
        # The mother's agent '0' is already gone from the inner composite (the
        # Division step replaced it with its daughters), so her mass is the last
        # reading of the previous tick, not a listener lookup (which fell back to
        # a hard-coded 380 fg).
        mother_mass = self._prev_mass if self._prev_mass > 0 else 380.0
        half_mass = mother_mass / 2

        # Both biological daughters exist inside the inner composite right now:
        # carry each one's state to disk and hand the daughter cell a reference,
        # so a daughter continues the mother's divided state instead of being
        # rebuilt fresh from the ParCa cache. Never mint a fresh cell silently.
        from viva_ecoli_core.cache import save_initial_state
        from viva_ecoli_core.workflow.lineage import select_carry_daughters
        inner_agents = self._composite.state.get('agents') or {}
        # No mother snapshot: injected extra stores are divided from each
        # daughter's own cell (exact for the baseline, which registers no
        # dividers; see select_carry_daughters). A division signalled by an
        # exception (is_division_exception) with no agents-map change reaches
        # here with no daughters: that raises on purpose rather than minting a
        # fresh cell. Whether a bare ``divide`` flag can fire without the Division
        # step replacing the mother in the same tick is NOT established.
        carries = select_carry_daughters(
            {'0'}, inner_agents, None, mother_id=state.get('agent_id', 'unknown'))
        carry_dir = self.config.get('carry_dir') or ''
        if not carry_dir:
            if getattr(self, '_own_carry_dir', None) is None:
                self._own_carry_dir = tempfile.mkdtemp(prefix='viva-ecoli-core-carry-')
            carry_dir = self._own_carry_dir
        # Chain window: a daughter born at job-elapsed e saves itself W - e after
        # its birth; born at or past the window, its birth carry IS its save.
        save_dir = self.config.get('save_dir') or ''
        remaining = float(self.config.get('save_after') or 0.0) - self._elapsed if save_dir else 0.0
        born_saved = bool(save_dir) and remaining <= half_tick(interval)

        # Get mother cell's physical state from the colony
        agent_id = state.get('agent_id', 'unknown')

        # Build two daughter EcoliWCM specs
        cache_dir = self.config.get('cache_dir', 'out/cache')
        perturbations = self.config.get('perturbations') or {}
        seed = int(self.config.get('seed', 0))
        transport = self.config.get('transport', 'local')
        init_mass = self.config.get('init_mass', None)
        env_size = float(self.config.get('env_size', 30))

        from viva_munk.processes.multibody import (
            make_rng, build_microbe, daughter_locations)
        # zlib.crc32, not hash(): str hash is salted per process (PYTHONHASHSEED),
        # which made the placement RNG differ between otherwise identical runs.
        rng = make_rng(seed + zlib.crc32(str(agent_id).encode()) % 10000)

        # Place daughters with viva-munk's CANONICAL geometry-aware placement
        # (the same daughter_locations GrowDivide uses): two non-overlapping
        # capsules centered on the mother's position along her long axis, so
        # they replace the mother in place instead of jumping elsewhere.
        mother_loc = state.get('location', (env_size / 2, env_size / 2))
        if isinstance(mother_loc, (list, tuple)) and len(mother_loc) >= 2:
            mx, my = float(mother_loc[0]), float(mother_loc[1])
        else:
            mx, my = env_size / 2, env_size / 2
        mother_angle = float(state.get('angle', 0))
        d_radius = 0.5
        # Daughter capsule: half the mother's volume (a daughter is born half the
        # mother's size, not at a fixed 2.0 um).
        d_length = _length_from_volume(self._prev_volume / 2)
        parent_state = {
            'location': (mx, my), 'angle': mother_angle, 'type': 'segment',
            'length': self._prev_length, 'radius': d_radius,
        }
        locs = daughter_locations(
            parent_state, gap=d_radius * 0.1,
            daughter_length=d_length, daughter_radius=d_radius)

        # A lineage keeps daughter 0 only: the other is neither written nor built. With no sibling to make room
        # for, she stays where her mother was (a lineage would otherwise drift half a cell per generation).
        if self.config.get('lineage', 'all') == 'first':
            locs = [(mx, my)]
        # Every path is checked BEFORE any file is written, so a refusal never
        # leaves a half-written pair behind (_refuse_existing_local says why a
        # local file that already exists is refused).
        out_dir = (save_dir if born_saved else carry_dir).rstrip('/')
        carry_paths = [f"{out_dir}/{agent_id}_{i}.json" for i in range(len(locs))]
        for carry_path in carry_paths:
            _refuse_existing_local(carry_path)

        daughters = {}
        for i, loc in enumerate(locs):
            d_id = f'{agent_id}_{i}'
            carry_path = carry_paths[i]
            # Synchronous write inside update(): ~10 MB per daughter (~5 GB for a
            # 2^8 colony); on S3 this stalls the lock-step tick (not measured).
            # Carry files are NEVER deleted here: a daughter that is restarted must
            # find its file, so retention is the run directory's / S3 lifecycle's job.
            save_initial_state(carries[f'0{i}'], carry_path)
            _DIVISION_CARRIES.add(carry_path)
            # Pass agent_id=d_id so the daughter's `id` field MATCHES its key in
            # the colony cells map. Without this, build_microbe assigns a random
            # id, so when the daughter later divides its _remove=[random-id]
            # never matches its key -> the mother is never removed -> the colony
            # over-counts (2 -> 6 instead of 2 -> 4) and stale mothers clutter
            # the layout. velocity=(0,0) so daughters DON'T get build_microbe's
            # random kick (0-0.4 um/s) and fly away from the placement spot —
            # they inherit the mother's (near-zero) velocity like GrowDivide.
            _, d_body = build_microbe(
                rng, env_size=env_size, agent_id=d_id,
                x=float(loc[0]), y=float(loc[1]), angle=mother_angle,
                length=d_length, radius=d_radius, density=0.02,
                velocity=(0.0, 0.0),
            )
            # A daughter's body starts at half the mother's ABSOLUTE dry mass (her
            # last reading), so the colony's mass field keeps one baseline across a
            # division whether or not the founders were seeded with init_mass (a
            # fixed init_mass here put every daughter ~7% above half the mother).
            # init_mass is only the fallback when there is no reading.
            d_body['mass'] = (half_mass if self._prev_mass > 0 or init_mass is None
                              else float(init_mass))
            # Each daughter gets its own EcoliWCM, inheriting the mother's
            # transport (local vs ray) so a Ray colony stays all-Ray.
            daughters[d_id] = colony_cell(
                d_body, transport=transport, interval=interval,
                cache_dir=cache_dir,
                # A perturbed cell's daughters are built from the same perturbed input; a wild-type cell's
                # daughters get no such key, as before.
                **({'perturbations': perturbations} if perturbations else {}),
                seed=_daughter_seed(seed, d_id),
                carry_path=carry_path,
                carry_dir=carry_dir,
                init_mass=init_mass,
                env_size=env_size,
                save_dir='' if born_saved else save_dir,
                save_after=0.0 if born_saved else remaining,
                lineage=self.config.get('lineage', 'all'),
            )

        # The daughters' carry files are written: the mother's model is dead weight now.
        self._release()

        # Return structural update: remove mother, add daughters
        return {
            'mass': 0.0,
            'length': 0.0,
            'volume': 0.0,
            'exchange': {},
            'agents': {
                '_remove': [agent_id] if agent_id != 'unknown' else [],
                '_add': daughters,
            },
        }


def ecoli_document(cache_dir='out/cache', seed=0):
    """Return a process-bigraph document spec for an EcoliWCM process.

    This is a convenience function for embedding E. coli in larger
    composites. The returned dict can be placed directly into a
    composite document::

        doc = {
            'cells': {
                'cell_0': {
                    **ecoli_document(),
                    # additional cell state...
                }
            }
        }
    """
    return {
        '_type': 'process',
        'address': 'local:EcoliWCM',
        'config': {
            'cache_dir': cache_dir,
            'seed': seed,
        },
        'interval': 1.0,
        'inputs': {
            'local': ['local'],
        },
        'outputs': {
            'mass': ['mass'],
            'volume': ['volume'],
            'exchange': ['exchange'],
        },
    }
