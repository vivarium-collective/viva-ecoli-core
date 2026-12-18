"""Topology adapter: run a ``bulk``-speaking viva_ecoli_core process on per-class stores.

The wrapped process is untouched. On each update the adapter gathers the
per-(compartment, class) stores into the flat ``bulk`` structured array the
process expects, calls the process's own ``update``, and re-expresses its bulk
delta list ``[(flat_idx, delta), ...]`` as per-class ``(local_idx, delta, weight)``
triples, one output port per store.

Non-bulk inputs: ``input_map`` (process input path -> snapshot read path, so a
process can read ``listeners.mass.cell_mass`` from ``boundary.cell_mass``) and
``const_inputs`` (path -> fixed value, deep-copied per call) are assembled into the nested input dict
the process expects. A declared input leaf with a ``_default`` is optional
(falls back to the default); one without a default that is neither mapped nor
constant, or whose read path is absent, raises ValueError. Map/const keys must
be declared non-bulk input paths.

Non-bulk outputs: ``output_map`` (process output port path -> place-graph write
path) emits unique-molecule update dicts (``{set/add/delete}``, which accumulate
in the target ``unique_array`` store until a ``UniqueFlushStep`` flushes) and
listener values. Each mapped output becomes an adapter output port named
``"__".join(write_path)``; ``out_wiring()`` gives ``{port: write_path}`` for the
builder. Output port types come from the process's ``outputs()`` schema.

Limits: outputs of the wrapped process other than ``bulk`` and those in
``output_map`` are dropped.
"""

import copy

import numpy as np

from bigraph_schema import deep_merge

from viva_ecoli_core.library.class_stores import BulkIndex, gather
from viva_ecoli_core.library.distilled_step import DistilledStep
from viva_ecoli_core.types.reconcile_store import allocate_draws


def port_name(key) -> str:
    """Port name for a ``(compartment, class)`` store key."""
    return f"{key[0]}__{key[1]}"


_FED = ("bulk", "timestep")


def _leaf_paths(schema, prefix=()):
    """Leaf port paths of a (possibly nested) ``inputs()`` schema."""
    if isinstance(schema, dict) and "_type" not in schema and "_default" not in schema:
        for k, v in schema.items():
            yield from _leaf_paths(v, prefix + (k,))
    else:
        yield prefix, schema


def _set_path(tree, path, value):
    for k in path[:-1]:
        tree = tree.setdefault(k, {})
    tree[path[-1]] = value


class BulkAdapter(DistilledStep):
    """DistilledStep wrapping a flat-``bulk`` process (see module docstring)."""

    def __init__(self, proc, index: BulkIndex, timestep=1, weight=1.0,
                 input_map=None, const_inputs=None, output_map=None,
                 live_bulk_inputs=None):
        super().__init__(parameters={})
        # Input paths fed the LIVE flat bulk view of this tick's snapshot (same
        # array as ``bulk``) -- baseline maps e.g. tf_binding's ``bulk_total`` to
        # ``("bulk",)``. NOT a frozen const copy.
        self.live_bulk_inputs = tuple(tuple(p) for p in (live_bulk_inputs or ()))
        self.output_map = {tuple(k): tuple(v) for k, v in (output_map or {}).items()}
        self.input_map = {tuple(k): tuple(v) for k, v in (input_map or {}).items()}
        self.const_inputs = {tuple(k): v for k, v in (const_inputs or {}).items()}
        self._validate_keys(proc)
        self._validate_outputs(proc)
        self.proc = proc
        self.index = index
        self.timestep = timestep
        self.weight = weight
        self._ports = {port_name(k): k for k in index.keys}

    def inputs(self):
        ports = {p: "reconcile_store" for p in self._ports}
        for read in self.input_map.values():
            ports.setdefault(read[0], "node")
        return ports

    def outputs(self):
        ports = {p: "reconcile_store" for p in self._ports}
        for src, dst in self.output_map.items():
            ports[self._out_port(dst)] = self._out_type(src)
        return ports

    @staticmethod
    def _out_port(write_path) -> str:
        return "__".join(write_path)

    def out_wiring(self) -> dict:
        """``{adapter output port: place-graph write path}`` for mapped outputs."""
        return {self._out_port(d): d for d in self.output_map.values()}

    def _out_type(self, src):
        decl = getattr(self.proc, "outputs", None)
        node = decl() if decl else None
        for k in src:
            if not isinstance(node, dict) or k not in node:
                return "node"
            node = node[k]
        return node if isinstance(node, (str, dict)) else "node"

    def _flat_bulk(self, stores):
        """Flat structured ``bulk`` view (all fields) from the per-class stores."""
        flat = np.empty(self.index.n_total, dtype=self.index.dtype)
        for k in self.index.keys:
            flat[self.index.global_idx[k]] = stores[k]
        return flat

    @staticmethod
    def _declared(proc):
        """``{path: schema}`` of declared non-bulk input leaves ({} if no inputs())."""
        decl = getattr(proc, "inputs", None)
        if decl is None:
            return None
        return {p: sch for p, sch in _leaf_paths(decl())
                if p and p[0] not in _FED and p[0] != "global_time"}

    def _validate_keys(self, proc):
        declared = self._declared(proc)
        for path in (list(self.input_map) + list(self.const_inputs)
                     + list(self.live_bulk_inputs)):
            if not path or path[0] in _FED or path[0] == "global_time":
                raise ValueError(f"input path {path} collides with a fed/clock port")
            if declared is not None and path not in declared:
                raise ValueError(
                    f"input path {path} is not a declared input of "
                    f"{type(proc).__name__}")

    def _validate_outputs(self, proc):
        decl = getattr(proc, "outputs", None)
        seen = {}
        for src, dst in self.output_map.items():
            if not src or src[0] == "bulk":
                raise ValueError(f"output path {src} collides with the bulk output")
            if decl is not None:
                node = decl()
                for k in src:
                    if not isinstance(node, dict) or k not in node:
                        raise ValueError(
                            f"output path {src} is not a declared output of "
                            f"{type(proc).__name__}")
                    node = node[k]
            if dst in seen:
                raise ValueError(
                    f"output_map entries {seen[dst]} and {src} collide on "
                    f"write path {dst}")
            seen[dst] = src

    def _triples(self, proposal):
        # Only bulk ports are reconcile triples; output_map ports (unique
        # update dicts, listener scalars/arrays) are written as-is.
        bulk = {p: v for p, v in (proposal or {}).items() if p in self._ports}
        out = super()._triples(bulk)
        for p, v in (proposal or {}).items():
            if p not in self._ports:
                out[p] = v
        return out

    def _resolve(self, path, snapshot):
        if path in self.input_map:
            read = self.input_map[path]
            if read[0] not in snapshot:
                raise ValueError(
                    f"input {path}: read path {read} not in snapshot "
                    f"(missing {read[0]!r})")
            val = snapshot[read[0]]
            for k in read[1:]:
                if not isinstance(val, dict) or k not in val:
                    raise ValueError(
                        f"input {path}: read path {read} not in snapshot "
                        f"(missing {k!r})")
                val = val[k]
            return val
        if path in self.const_inputs:
            return self.const_inputs[path]
        raise ValueError(
            f"required input {path} of {type(self.proc).__name__} is neither "
            f"in input_map nor const_inputs")

    def _assemble(self, snapshot, stores):
        states = {"bulk": self._flat_bulk(stores), "timestep": self.timestep}
        # global_time: fed only if the process declares it (Metabolism stamps
        # next_update_time from it); the snapshot's clock if given, else 0.0.
        decl = getattr(self.proc, "inputs", None)
        if "global_time" in snapshot or (decl and "global_time" in decl()):
            states["global_time"] = snapshot.get("global_time", 0.0)
        declared = self._declared(self.proc) or {}
        for path in dict.fromkeys(
                list(declared) + list(self.input_map) + list(self.const_inputs)):
            if path in self.live_bulk_inputs:
                _set_path(states, path, states["bulk"])
                continue
            if path in self.input_map or path in self.const_inputs:
                val = self._resolve(path, snapshot)
            elif isinstance(declared.get(path), dict) and "_default" in declared[path]:
                val = declared[path]["_default"]
            else:
                val = self._resolve(path, snapshot)  # raises: required
            _set_path(states, path, copy.deepcopy(val)
                      if path in self.const_inputs or path not in self.input_map
                      else val)
        return states

    def _proposal_from_output(self, out):
        """Re-express a process ``update``/``evolve_state`` output as a proposal.

        Flat ``bulk`` delta list ``[(flat_idx, delta), ...]`` -> per-class
        ``(local_idx, delta)`` triples, one output port per store; mapped
        non-bulk outputs (``output_map``) are attached as-is.
        """
        delta = np.zeros(self.index.n_total, dtype=np.int64)
        for idx, d in out.get("bulk", []):
            np.add.at(delta, np.asarray(idx), np.asarray(d))
        nz = np.flatnonzero(delta)
        proposal = {p: [] for p in self._ports}
        for g in nz:
            key = self.index.keys[self.index.store_of[g]]
            proposal[port_name(key)].append(
                (int(self.index.local_idx[g]), int(delta[g])))
        for src, dst in self.output_map.items():
            val = out
            for k in src:
                if not isinstance(val, dict) or k not in val:
                    val = None
                    break
                val = val[k]
            if val is not None:
                proposal[self._out_port(dst)] = val
        return proposal

    def propose(self, snapshot):
        stores = {k: snapshot[p] for p, k in self._ports.items()}
        out = self.proc.update(self._assemble(snapshot, stores),
                               interval=self.timestep)
        return self._proposal_from_output(out)


def adapt_process(proc, index: BulkIndex, *, input_map=None, const_inputs=None,
                  timestep=1, weight=1.0, output_map=None,
                  live_bulk_inputs=None) -> DistilledStep:
    """Wrap ``proc`` as a DistilledStep over the per-class stores.

    ``input_map``: non-bulk input port path -> snapshot read path (rename bridge).
    ``const_inputs``: non-bulk input port path -> fixed value.
    ``output_map``: process output port path -> place-graph write path.
    ``live_bulk_inputs``: input paths fed the live flat bulk snapshot.
    """
    return BulkAdapter(proc, index, timestep=timestep, weight=weight,
                       input_map=input_map, const_inputs=const_inputs,
                       output_map=output_map, live_bulk_inputs=live_bulk_inputs)


def adapt_bulk_process(proc, index: BulkIndex) -> DistilledStep:
    """Wrap bulk-speaking ``proc`` as a DistilledStep over the per-class stores."""
    return adapt_process(proc, index)


# ===========================================================================
# request -> grant -> evolve: partitioned-consumer reconcile mode
# ===========================================================================
#
# The phantom-polymer bug this fixes
# ----------------------------------
# A ``PartitionedProcess`` run through the combined ``_do_update`` path writes
# its FULL request back into ``states["bulk"]["count"]`` as a self-allocation,
# then ``evolve_state`` builds polymer bounded by that full request. If several
# consumers contend for the same pool, scaling the *draw* down AFTER evolve
# (post-hoc) leaves polymer built > monomers actually consumed -> mass invented.
#
# The fix: a genuine two-phase tick where ``evolve_state`` sees the GRANT.
#   1. request : run ``calculate_request`` -> per-molecule absolute DEMAND.
#   2. grant   : reconcile the summed demands across all contending consumers,
#                weighted-proportional + capped + integer, with the SAME
#                allocator as the reconcile_store (``allocate_draws``).
#   3. evolve  : run ``evolve_state`` with ``states["bulk"]["count"]`` set to the
#                grant -> its polymer length AND its bulk consumption are both
#                bounded by what it received. Consistent, mass-conserved.
#
# How the grant reaches evolve_state (the mechanism)
# --------------------------------------------------
# ``PartitionedBulkAdapter`` splits the wrapped process's own tick into two calls
# that mirror ``PartitionedProcess._do_update`` exactly -- except the bulk count
# fed to ``evolve_state`` is the reconciled grant rather than the raw request:
#
#   * ``request(snapshot)``  assembles the process's input ``states`` (bulk flat
#     view + non-bulk inputs via input_map/const_inputs, as in Rung 1), calls
#     ``calculate_request``, and returns a ``_PartitionRequest`` carrying the flat
#     absolute demand, the assembled ``states`` (so evolve reuses the identical
#     non-bulk view), and the non-bulk request payload for the ``deep_merge`` that
#     ``_do_update`` performs.
#   * ``evolve(request, grant_flat)`` overwrites ONLY ``states["bulk"]["count"]``
#     with the grant (the structured array's id/other fields preserved), replays
#     ``_do_update``'s ``deep_merge`` of the non-bulk request payload, calls
#     ``evolve_state``, and re-expresses the resulting bulk delta as per-class
#     reconcile triples (weight-tagged like the direct-propose path).
#
# Composition with the reconcile layer (for Task 5)
# -------------------------------------------------
# ``reconcile_partitioned_tick`` is the coordinator: run every consumer's
# ``request`` (phase 1), compute per-consumer grants against the shared pool with
# ``allocate_draws`` (phase 2), then every consumer's ``evolve`` against its grant
# (phase 3). Because the grants sum to <= the pool BY CONSTRUCTION, the actual
# consumption each ``evolve`` emits also sums to <= the pool -- so these proposals
# drop straight into the existing single-layer ``reconcile_store`` apply (Phase-0
# direct-propose path) and apply in full, with NO second scaling. In the composite
# this maps to a request layer (phase 1+2, producing grants) feeding an evolve
# layer (phase 3) whose draws land in the ordinary reconcile_store leaf. The
# Phase-0 ``adapt_process`` direct-propose path and the metabolism deriver path
# are untouched.


class _PartitionRequest:
    """One partitioned consumer's request, carried between the two phases.

    * ``demand``   -- flat ``int64`` array (``index.n_total``): the ABSOLUTE bulk
      count the process asked to be allocated per molecule (0 where not requested).
    * ``req_idx``  -- flat indices the process actually requested (``demand`` nonzero
      OR explicitly listed), so a genuine request of 0 is still honoured as a slot.
    * ``states``   -- the assembled input ``states`` dict (reused verbatim by evolve).
    * ``nonbulk``  -- the non-bulk request payload (listeners / extra ports) that
      ``_do_update`` deep-merges into ``states`` before evolve.
    """

    __slots__ = ("demand", "req_idx", "states", "nonbulk")

    def __init__(self, demand, req_idx, states, nonbulk):
        self.demand = demand
        self.req_idx = req_idx
        self.states = states
        self.nonbulk = nonbulk


class PartitionedBulkAdapter(BulkAdapter):
    """Two-phase wrapper around a :class:`PartitionedProcess` (see module section
    "request -> grant -> evolve"). Shares ``BulkAdapter``'s port model, input/
    output mapping and triple output; adds :meth:`request` / :meth:`evolve`."""

    def __init__(self, proc, index: BulkIndex, timestep=1, weight=1.0,
                 input_map=None, const_inputs=None, output_map=None):
        # Lazy import avoids a hard import cycle at module load.
        from viva_ecoli_core.steps.partition import PartitionedProcess
        if not isinstance(proc, PartitionedProcess):
            raise TypeError(
                f"adapt_partitioned_process expects a PartitionedProcess, got "
                f"{type(proc).__name__}; use adapt_process for a plain bulk process")
        super().__init__(proc, index, timestep=timestep, weight=weight,
                         input_map=input_map, const_inputs=const_inputs,
                         output_map=output_map)

    def request(self, snapshot) -> _PartitionRequest:
        """Phase 1: run ``calculate_request`` -> absolute per-molecule demand."""
        stores = {k: snapshot[p] for p, k in self._ports.items()}
        states = self._assemble(snapshot, stores)
        requests = self.proc.calculate_request(self.timestep, states)
        # Mirror the Requester: flag the process so a paired evolve is allowed.
        self.proc.request_set = True
        requests = dict(requests) if requests else {}
        bulk_requests = requests.pop("bulk", []) or []
        demand = np.zeros(self.index.n_total, dtype=np.int64)
        req_idx = []
        for bulk_idx, count in bulk_requests:
            idx = np.asarray(bulk_idx)
            demand[idx] = np.asarray(count)
            req_idx.extend(np.atleast_1d(idx).tolist())
        return _PartitionRequest(
            demand, np.array(sorted(set(req_idx)), dtype=np.int64), states, requests)

    def evolve(self, request: _PartitionRequest, grant_flat) -> dict:
        """Phase 3: run ``evolve_state`` against the GRANT, return a triple proposal.

        ``grant_flat`` is the full flat count vector this consumer evolves against
        (ZERO at unrequested molecules, the grant at requested indices --
        baseline's ``bulk := allocation`` contract). Replays ``_do_update``'s non-bulk ``deep_merge`` so evolve sees
        the same view it would in the combined path, only bulk-bounded by the grant.
        """
        states = request.states
        bulk_copy = states["bulk"].copy()
        bulk_copy["count"] = np.asarray(grant_flat, dtype=bulk_copy["count"].dtype)
        states["bulk"] = bulk_copy
        if request.nonbulk:
            states = deep_merge(states, request.nonbulk)
        update = self.proc.evolve_state(self.timestep, states)
        update = dict(update) if update else {}
        if "listeners" in request.nonbulk and "listeners" in update:
            update["listeners"] = deep_merge(
                update["listeners"], request.nonbulk["listeners"])
        return self._triples(self._proposal_from_output(update))


def adapt_partitioned_process(proc, index: BulkIndex, *, input_map=None,
                              const_inputs=None, output_map=None, timestep=1,
                              weight=1.0) -> PartitionedBulkAdapter:
    """Wrap a :class:`PartitionedProcess` as a two-phase request/grant/evolve
    consumer over the per-class stores.

    The returned adapter exposes :meth:`~PartitionedBulkAdapter.request` and
    :meth:`~PartitionedBulkAdapter.evolve`; drive a set of them through
    :func:`reconcile_partitioned_tick` so ``evolve_state`` sees the reconciled
    grant, never the raw request or the snapshot. ``input_map`` / ``const_inputs``
    / ``output_map`` behave exactly as for :func:`adapt_process`.
    """
    return PartitionedBulkAdapter(
        proc, index, timestep=timestep, weight=weight, input_map=input_map,
        const_inputs=const_inputs, output_map=output_map)


def reconcile_partitioned_tick(adapters, snapshot, index: BulkIndex) -> dict:
    """Run one request -> grant -> evolve tick across contending partitioned consumers.

    Parameters
    ----------
    adapters : list[PartitionedBulkAdapter]
        The contending consumers sharing ``snapshot``'s bulk pool.
    snapshot : dict
        Start-of-tick view keyed by adapter port name (``port_name(key)`` ->
        per-class structured store), i.e. what the composite hands a layer.
    index : BulkIndex

    Returns
    -------
    dict with keys:
        ``proposals`` -- per-adapter triple proposal (actual consumption emitted
            to the reconcile_store, aligned to ``adapters``);
        ``grants``    -- per-adapter flat ``int64`` grant vector (absolute count
            granted per molecule);
        ``demands``   -- per-adapter flat absolute demand vector;
        ``pool``      -- the start-of-tick flat pool counts.

    The grant is weighted-proportional + capped + integer via ``allocate_draws``
    (the reconcile_store allocator) -- order-independent and conserving: under
    contention the granted draws sum to exactly the available pool, never negative.
    """
    stores = {k: snapshot[port_name(k)] for k in index.keys}
    pool = gather(stores, index).astype(np.int64)

    # --- phase 1: requests ------------------------------------------------
    reqs = [a.request(snapshot) for a in adapters]
    demands = [r.demand for r in reqs]

    # --- phase 2: grants --------------------------------------------------
    grants = [d.astype(np.int64).copy() for d in demands]  # uncontested -> full demand
    total_demand = np.zeros(index.n_total, dtype=np.int64)
    for d in demands:
        total_demand += d
    contested = np.flatnonzero((total_demand > pool) & (total_demand > 0))
    for g in contested:
        contributors = [c for c in range(len(adapters)) if demands[c][g] > 0]
        draws = [(-int(demands[c][g]), float(adapters[c].weight))
                 for c in contributors]
        allocs = allocate_draws(int(pool[g]), draws)
        for c, alloc in zip(contributors, allocs):
            grants[c][g] = int(alloc)

    # --- phase 3: evolve against the grant --------------------------------
    proposals = []
    for c, a in enumerate(adapters):
        # Parity-faithful with baseline's ``bulk := allocation`` partition contract:
        # the evolver sees 0 at every UNREQUESTED molecule, the grant at requested.
        grant_flat = np.zeros(index.n_total, dtype=np.int64)
        if len(reqs[c].req_idx):
            grant_flat[reqs[c].req_idx] = grants[c][reqs[c].req_idx]
        proposals.append(a.evolve(reqs[c], grant_flat))

    return {"proposals": proposals, "grants": grants,
            "demands": demands, "pool": pool}
