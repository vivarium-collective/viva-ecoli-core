"""
E. coli Colony Simulation

Places whole-cell E. coli models (viva_ecoli_core) inside the multi-cell
pymunk physics framework. Each cell in the colony has:
- Full viva_ecoli_core whole-cell model (55 biological steps) via EcoliWCM bridge
- Physical body in 2D pymunk space (capsule shape)
- Whole-cell dry mass drives the physical body's mass
- Spatial interactions (collisions, jitter) via pymunk 2D physics

Usage:
    from viva_ecoli_core.colony import make_colony
    colony = make_colony(n_cells=2, env_size=30)
    colony.run(100.0)
"""

import os
import numpy as np
from process_bigraph import Composite
from process_bigraph.emitter import emitter_from_wires

from viva_munk import core_import
from viva_munk.processes.multibody import (
    build_microbe, make_rng)

from viva_ecoli_core.colony_field_exchange import ColonyFieldExchange

from viva_ecoli_core.bridge import EcoliWCM, colony_cell, _restored_seed
from viva_ecoli_core.cache import is_s3_uri, list_sizes
from viva_ecoli_core.colony_emitter import load_manifest, preflight
from viva_ecoli_core.types import ECOLI_TYPES


def _stores_overlap(a, b):
    """True when store locations ``a`` and ``b`` are one directory or one lies inside
    the other. Compared by path component, never by string prefix (``g0001-r1`` and
    ``g0001-r10`` are siblings); a local path is resolved so a trailing slash, ``..``
    or a symlink cannot hide that two paths are one (case aliases on a
    case-insensitive local filesystem are not resolved; a local store is dev-only)."""
    a, b = (p.rstrip('/') if is_s3_uri(p) else os.path.realpath(p).rstrip('/') for p in (a, b))
    return a == b or a.startswith(b + '/') or b.startswith(a + '/')


def make_colony_document(
    n_cells=1,
    env_size=30,
    physics_interval=1.0,
    ecoli_interval=1.0,
    cache_dir='out/cache',
    seed=0,
    jitter_per_second=1e-4,
    damping_per_second=0.5,
    init_mass=None,
    transport='local',
    emit_cells=True,
    phenotype_store=None,
    carry_dir='',
    restore_from='',
    save_after=0.0,
    job_index=0,
    shared_field=False,
    glucose_init=25.0,
    field_diffusion=0.05,
    n_bins=None,
    field_depth=1.0,
    field_species=None,
    brownian=True,
    temperature=300.0,
    viscosity=1e-3,
    translational_drag_scale=1.0,
    rotational_drag_scale=4.0,  # calibrated: passive E. coli D_r band (colony-behavior/jitter-calibration)
):
    """Build a colony document with n whole-cell E. coli agents.

    Each cell has:
    - Physical body (pymunk_agent capsule)
    - Embedded EcoliWCM process (whole-cell model via bridge)
    - Mass output from EcoliWCM drives physical body mass

    Args:
        n_cells: Number of initial cells.
        env_size: Size of the 2D environment (micrometers).
        physics_interval: Seconds between physics updates.
        ecoli_interval: Seconds between whole-cell model updates.
        cache_dir: Path to viva_ecoli_core sim_data cache.
        seed: Random seed.
        jitter_per_second: Brownian impulse std applied by pymunk each substep.
            Defaults to viva-munk's 1e-4. (Was hard-coded to 0.5 — ~5000x that —
            which, with the tiny density-seeded body mass, flung cells around in
            the colony.gif. See ``init_mass``.)
        damping_per_second: pymunk velocity damping factor per second.
        init_mass: If set, seed each body's mass to this value (fg) instead of
            build_microbe's density(0.02)-derived mass (~0.04 pymunk units). The
            EcoliWCM ``mass`` output is a fg DELTA that accumulates onto the body
            mass; seeding a realistic dry mass (~200 fg) keeps units coherent
            rather than summing pymunk-density units with femtograms.
        transport: Per-cell EcoliWCM transport — ``'local'`` (single-threaded,
            GIL-bound) or ``'ray'`` (one OS process per cell via the
            process-bigraph Ray protocol). Daughters inherit this through the
            cell config so dynamically-added cells use the same transport.
        carry_dir: where cells write carry files (division daughters; with
            ``save_after`` also the job's store: ``cells/`` and ``manifest.json``).
        restore_from: a previous job's store dir: resume ITS colony (every cell
            from its carry file, body from the manifest) instead of ``n_cells``
            fresh founders. The ParCa cache is not read here; cell files are. Must be
            disjoint from ``carry_dir`` (not equal to it, nor containing or inside it);
            its manifest's env_size, base_seed (``seed``) and ecoli_interval must equal
            this job's, and ``job_index`` must exceed the manifest's.
        save_after: colony-time window W (s) of one job in a chain: every live cell
            saves itself at job-elapsed W and a ColonyManifestWriter commits the
            manifest. Run W + 2 ecoli_intervals. 0 = no end-of-window save.
        job_index: this job's position in the chain (manifest field; mixed into
            each restored cell's seed).

    Returns:
        Document dict for Composite().
    """
    if restore_from and carry_dir and _stores_overlap(restore_from, carry_dir):
        # This job writes cells/<id>.json and manifest.json under carry_dir. On an
        # s3:// store nothing checks that a file is absent first (see
        # _refuse_existing_local), so a carry_dir that is, contains or sits inside
        # the restore point would silently overwrite it or put the new store inside
        # it. Every job of a chain owns a disjoint sibling prefix (<root>/g<k>-r<a>).
        raise ValueError(f"restore_from {restore_from} and carry_dir {carry_dir} are one "
                         f"store or one inside the other: each job needs its own store")

    save_dir = ''
    if save_after > 0:
        if not carry_dir:
            raise ValueError("save_after needs carry_dir: the job's store")
        if abs(save_after / ecoli_interval - round(save_after / ecoli_interval)) > 1e-9:
            # Cells save on their own update grid: an off-grid window would put the
            # saved state (and the manifest's colony_time) on a different instant.
            raise ValueError(f"save_after {save_after} is not a multiple of ecoli_interval {ecoli_interval}")
        save_dir = f"{carry_dir.rstrip('/')}/cells"

    # Shared diffusing field (opt-in). Each cell reports per-tick uptake
    # (glucose) and secretion (acetate, CO2) amounts on its ``exchange`` for
    # CellFieldExchange; only glucose is mapped back as a sensed external
    # concentration (``molecule_map``). The CO2 id is a default — override
    # ``field_species`` to match the medium's exact metabolite ids if needed.
    if field_species is None:
        field_species = {'glucose': 'GLC[p]', 'acetate': 'AC[p]',
                         'co2': 'CARBON-DIOXIDE[p]'}
    sensed_map = {'glucose': field_species['glucose']} if 'glucose' in field_species else {}
    if n_bins is None:
        n_bins = (int(round(env_size)), int(round(env_size)))

    def cell_config(**kw):
        field_cfg = {'molecule_map': sensed_map, 'field_species': field_species} if shared_field else {}
        return dict(cache_dir=cache_dir, init_mass=init_mass, env_size=env_size,
                    # Where every cell of this run writes its daughters' carry files
                    # (see EcoliWCM): run-unique, and an s3:// prefix on a remote
                    # colony (a Ray shard on another node cannot read a local path).
                    carry_dir=carry_dir, save_dir=save_dir, save_after=float(save_after),
                    **field_cfg,
                    **kw)

    rng = make_rng(seed)
    cells = {}
    colony_time = 0.0
    if restore_from:
        manifest = load_manifest(restore_from)
        # ecoli_interval: the window W is a multiple of it and cells detect their
        # division one tick late, so another interval shifts both for the chain.
        for key, want in (('env_size', env_size), ('base_seed', seed),
                          ('ecoli_interval', ecoli_interval)):
            if manifest[key] != want:
                raise ValueError(f"restore_from {restore_from}: manifest {key} "
                                 f"{manifest[key]!r} != this job's {want!r}")
        if job_index <= manifest['job_index']:
            # A repeated or omitted job_index would give the same ids the same
            # derived seeds in two jobs of the chain.
            raise ValueError(f"restore_from {restore_from}: job_index {job_index} must exceed "
                             f"the manifest's {manifest['job_index']}")
        root = restore_from.rstrip('/')
        # MANDATORY: a missing or empty cell file would otherwise surface as a
        # cell that silently does not run.
        preflight(manifest, list_sizes(f"{root}/cells"))
        colony_time = manifest['colony_time']
        for entry in manifest['cells']:
            cid = entry['id']
            # Absolute body from the manifest (mass included: restored cells keep
            # the colony's mass baseline, not init_mass).
            body = {'id': cid, **entry['body']}
            for k in ('location', 'velocity'):
                body[k] = tuple(body[k])
            cells[cid] = colony_cell(
                body, transport=transport, interval=ecoli_interval,
                **cell_config(seed=_restored_seed(seed, cid, job_index),
                              carry_path=f"{root}/{entry['carry']}"))

    for i in range(0 if restore_from else n_cells):
        x = env_size / 2 + rng.uniform(-5, 5)
        y = env_size / 2 + rng.uniform(-5, 5)
        angle = rng.uniform(0, 2 * np.pi)

        # Deterministic initial-cell id (a_0, a_1, …). build_microbe's default id
        # is randomly generated (untied to the seed), so it changes on every
        # build — which breaks resolving a cell by id across two builds (the loom
        # Explorer re-builds the colony to instantiate + drill into a cell).
        # Seeding a stable id keeps the composite reproducible; daughters spawned
        # at division still get fresh unique ids.
        agent_id, cell_body = build_microbe(
            rng, agent_id=f'a_{i}', env_size=env_size,
            x=x, y=y, angle=angle,
            length=2.0, radius=0.5, density=0.02,
        )
        if init_mass is not None:
            cell_body['mass'] = float(init_mass)

        # Embed EcoliWCM process inside each cell: the same wiring daughters and
        # restored cells get (colony_cell), so initial cells can themselves divide
        # cleanly. ``transport`` is threaded into config so daughters inherit
        # local-vs-ray.
        cells[agent_id] = colony_cell(
            cell_body, transport=transport, interval=ecoli_interval,
            **cell_config(seed=seed + i))

    emit_wires = (
        {'time': ['global_time']}
        if (phenotype_store or not emit_cells) else
        {'agents': ['cells'], 'time': ['global_time']}
    )

    document = {
        'cells': cells,

        'multibody': {
            '_type': 'process',
            'address': 'local:PymunkProcess',
            'config': {
                'env_size': env_size,
                'jitter_per_second': jitter_per_second,
                'damping_per_second': damping_per_second,
                # Overdamped Brownian (low-Reynolds) motion: at the bacterial
                # scale cells have no inertia, so they jitter (translation AND
                # rotation) and are dragged by viscosity rather than coasting.
                # Thermal magnitude derives from T, viscosity and cell geometry;
                # jitter_per_second/damping_per_second are unused when on.
                'brownian': brownian,
                'temperature': temperature,
                'viscosity': viscosity,
                'translational_drag_scale': translational_drag_scale,
                'rotational_drag_scale': rotational_drag_scale,
            },
            'interval': physics_interval,
            'inputs': {
                'segment_cells': ['cells'],
            },
            'outputs': {
                'segment_cells': ['cells'],
            },
        },

        # Colony emitter: global_time only whenever we're capturing per-cell
        # data the leak-free way (or when emit_cells is off).
        #
        # The heavy per-cell capture does NOT go through an emitter. Emitters
        # deep-copy the wired `cells` map every tick — each cell's embedded
        # 55-process WCM state — costing ~1.6 MB/tick of RSS that the OS never
        # reclaims (the "colony RAM leak", ~94% of it, invisible to tracemalloc
        # because it's numpy buffers). A *process* gets a cheap typed VIEW of the
        # cells instead (that's why PymunkProcess, also wired to ['cells'], is
        # leak-free). So per-cell phenotypes are recorded by a process
        # (ColonyPhenotypeRecorder, added below when `phenotype_store` is set).
        # The legacy emit_cells=True full-map RAMEmitter is kept only for
        # back-compat callers that read the emitted trajectory (e.g. the GIF).
        'emitter': emitter_from_wires(emit_wires),
    }

    # Leak-free per-cell phenotype capture: a process typed map[pymunk_agent]
    # sees a shallow view of the cells (never the deep `ecoli` state), so it
    # streams mass/length/volume/x/y/angle to zarr at O(1) RAM.
    if phenotype_store:
        document['phenotype_recorder'] = {
            '_type': 'process',
            'address': 'local:ColonyPhenotypeRecorder',
            # A chain job's clock restarts at 0: place its rows on the colony's
            # timeline and stop recording at the window's end (see the recorder).
            'config': {'out_uri': phenotype_store,
                       'time_offset': float(colony_time),
                       'flush_from': float(save_after),
                       'record_until': float(save_after),
                       'env_size': float(env_size)},
            'interval': ecoli_interval,
            'inputs': {
                'cells': ['cells'],
                'global_time': ['global_time'],
            },
        }
        if save_after <= 0:
            # A remote run never calls close(). A window flushes from its end
            # (flush_from); with no window the end of the run is unknown, so flush
            # every tick or the last ticks (up to flush_every - 1) are lost.
            document['phenotype_recorder']['config']['flush_every'] = 1

    # Whole-colony save: commits manifest.json once every live cell has saved
    # itself (the cells do that; see EcoliWCM save_dir/save_after).
    if save_after > 0:
        document['manifest_writer'] = {
            '_type': 'process',
            'address': 'local:ColonyManifestWriter',
            'config': {
                'store': carry_dir, 'save_after': float(save_after),
                'job_index': int(job_index), 'colony_time': float(colony_time),
                'base_seed': int(seed), 'ecoli_interval': float(ecoli_interval),
                'env_size': float(env_size),
            },
            'interval': ecoli_interval,
            'inputs': {
                'cells': ['cells'],
                'global_time': ['global_time'],
            },
        }

    # Colony-growth GIF: a Visualization Step that accumulates the same cheap
    # per-cell view (map[pymunk_agent], leak-free) each tick and renders an
    # animated GIF of the colony at the end (render_results in the run flush).
    # Not with a phenotype store: the recorder already streams the same view to
    # disk at O(1) RAM, and the picture is rendered from that store after the run
    # (this Step's frames would only pile up in the head's memory).
    if not phenotype_store:
        document['colony_growth_gif'] = {
            '_type': 'step',
            'address': 'local:ColonyGrowthGif',
            'config': {'title': 'Colony growth', 'env_size': float(env_size)},
            'inputs': {
                'cells': ['cells'],
                'global_time': ['global_time'],
            },
        }

    # Shared diffusing nutrient/by-product field: cells deplete glucose and
    # secrete acetate/CO2 into a 2D grid that DiffusionAdvection spreads, so
    # gradients form. CellFieldExchange moves amounts between each cell's
    # exchange/local and the grid (see bridge.EcoliWCM field_species). Mirrors
    # viva-munk's glucose_growth document.
    if shared_field:
        nx, ny = int(n_bins[0]), int(n_bins[1])
        species = list(field_species.keys())
        fields = {
            name: (np.full((ny, nx), float(glucose_init), dtype=float)
                   if name == 'glucose' else np.zeros((ny, nx), dtype=float))
            for name in species
        }
        document['fields'] = fields
        document['diffusion'] = {
            '_type': 'process',
            'address': 'local:DiffusionAdvection',
            'config': {
                'n_bins': (nx, ny),
                'bounds': (float(env_size), float(env_size)),
                'default_diffusion_rate': float(field_diffusion),
                'diffusion_coeffs': {name: float(field_diffusion) for name in species},
                'advection_coeffs': {name: (0.0, 0.0) for name in species},
            },
            'interval': ecoli_interval,
            'inputs': {'fields': ['fields']},
            'outputs': {'fields': ['fields']},
        }
        document['cell_field_exchange'] = {
            '_type': 'process',
            'address': 'local:ColonyFieldExchange',
            'config': {
                'n_bins': (nx, ny),
                'bounds': (float(env_size), float(env_size)),
                'depth': float(field_depth),
                'field_species': dict(field_species),
            },
            'interval': ecoli_interval,
            'inputs': {'agents': ['cells'], 'fields': ['fields']},
            'outputs': {'agents': ['cells'], 'fields': ['fields']},
        }
        emit_wires['fields'] = ['fields']
        document['emitter'] = emitter_from_wires(emit_wires)

        # Draw the glucose field as a heatmap behind the cells in the colony GIF.
        document['colony_growth_gif']['config']['field_overlay'] = {
            'key': 'fields', 'mol_id': 'glucose',
            'cmap': 'YlGn', 'colorbar': True, 'norm': 'linear',
        }
        document['colony_growth_gif']['inputs']['fields'] = ['fields']

    return document


def make_colony(
    n_cells=1,
    env_size=30,
    cache_dir='out/cache',
    seed=0,
    jitter_per_second=1e-4,
    damping_per_second=0.5,
    init_mass=None,
    transport='local',
    parallel_processes=None,
    emit_cells=True,
    phenotype_store=None,
    carry_dir='',
    ecoli_interval=1.0,
    restore_from='',
    save_after=0.0,
    job_index=0,
    shared_field=False,
    glucose_init=25.0,
    field_diffusion=0.05,
    n_bins=None,
    field_depth=1.0,
    field_species=None,
    brownian=True,
    temperature=300.0,
    viscosity=1e-3,
    translational_drag_scale=1.0,
    rotational_drag_scale=4.0,  # calibrated: passive E. coli D_r band (colony-behavior/jitter-calibration)
):
    """Create a colony Composite ready to run.

    Args:
        transport: ``'local'`` (default, single-threaded) or ``'ray'`` (one OS
            process per cell via the process-bigraph Ray protocol).
        parallel_processes: Whether the engine dispatches per-tick process
            updates concurrently. Defaults to True when ``transport='ray'``,
            False otherwise.
        jitter_per_second / damping_per_second / init_mass: physics-fidelity
            knobs — see make_colony_document.

    Returns:
        process_bigraph.Composite instance.
    """
    core = core_import()
    core.register_types(ECOLI_TYPES)
    # Register EcoliWCM so Composite can resolve 'local:EcoliWCM' AND so the
    # Ray protocol's _resolve_target can find it in core.link_registry.
    core.register_link('EcoliWCM', EcoliWCM)
    # Bounded-RAM per-cell phenotype sink (streams to zarr instead of
    # accumulating the cells map in RAM). Registered on the colony's own core
    # so 'local:ColonyPhenotypeRecorder' resolves even outside build_core().
    from viva_ecoli_core.colony_emitter import ColonyManifestWriter, ColonyPhenotypeRecorder
    core.register_link('ColonyPhenotypeRecorder', ColonyPhenotypeRecorder)
    core.register_link('ColonyManifestWriter', ColonyManifestWriter)
    # The colony document always adds a colony_growth_gif step; register it so a
    # Composite built straight from make_colony (not only via build_core) resolves it.
    from viva_ecoli_core.visualizations.colony_growth_gif import ColonyGrowthGif
    core.register_link('ColonyGrowthGif', ColonyGrowthGif)
    core.register_link('ColonyFieldExchange', ColonyFieldExchange)

    if transport == 'ray':
        from process_bigraph.protocols import ray as ray_protocol
        ray_protocol.register_types(core)          # register the 'ray:' address
        ray_protocol.register_process_class('EcoliWCM', EcoliWCM)
        if parallel_processes is None:
            parallel_processes = True
    elif parallel_processes is None:
        parallel_processes = False

    doc = make_colony_document(
        n_cells=n_cells,
        env_size=env_size,
        cache_dir=cache_dir,
        seed=seed,
        jitter_per_second=jitter_per_second,
        damping_per_second=damping_per_second,
        init_mass=init_mass,
        transport=transport,
        emit_cells=emit_cells,
        phenotype_store=phenotype_store,
        carry_dir=carry_dir,
        ecoli_interval=ecoli_interval,
        restore_from=restore_from,
        save_after=save_after,
        job_index=job_index,
        shared_field=shared_field,
        glucose_init=glucose_init,
        field_diffusion=field_diffusion,
        n_bins=n_bins,
        field_depth=field_depth,
        field_species=field_species,
        brownian=brownian,
        temperature=temperature,
        viscosity=viscosity,
        translational_drag_scale=translational_drag_scale,
        rotational_drag_scale=rotational_drag_scale,
    )

    return Composite(
        {'state': doc, 'parallel_processes': bool(parallel_processes)},
        core=core,
    )


if __name__ == '__main__':
    import time
    import sys

    n = int(sys.argv[1]) if len(sys.argv) > 1 else 1
    dur = float(sys.argv[2]) if len(sys.argv) > 2 else 10.0

    print(f"Building colony with {n} E. coli cell(s)...")
    t0 = time.time()
    colony = make_colony(n_cells=n, env_size=30)
    print(f"Built in {time.time()-t0:.1f}s")

    print(f"Cells: {list(colony.state['cells'].keys())}")

    print(f"Running {dur}s...")
    t0 = time.time()
    colony.run(dur)
    wall = time.time() - t0
    print(f"Done in {wall:.1f}s ({dur/wall:.1f}x realtime)")

    cells = colony.state['cells']
    for cid, cell in cells.items():
        loc = cell.get('location', (0, 0))
        mass = cell.get('mass', 0)
        vol = cell.get('volume', 0)
        print(f"  {cid}: loc=({loc[0]:.1f},{loc[1]:.1f}), mass={mass:.1f}fg, vol={vol:.4f}fL")
