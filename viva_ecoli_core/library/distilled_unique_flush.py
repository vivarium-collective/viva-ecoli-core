"""UniqueFlushStep: apply accumulated unique-molecule updates, once per layer.

``unique_array`` stores ACCUMULATE ``set``/``add``/``delete`` updates from every
co-writer and only apply them on an ``{'update': True}`` signal, in the fixed
order set -> add -> delete (see ``UniqueNumpyUpdater``). Place this step in the
layer AFTER all co-writers of the stores (mirrors baseline ``UniqueUpdate``);
without it updates silently never apply.

Config: ``stores`` = ``{port_name: unique_array type string}``. Builders wire
each port to the same place-graph path the co-writers write (the updater is
keyed by that path, so the flush must hit the identical path). Inputs mirror
outputs so flow-dependency layering puts the flush after the writers.

Constraint: the updater registry is module-global (keyed by store path, not by
composite). Un-flushed accumulation from an aborted/other composite in the same
process would bleed in, so the composite builder (``ecoli_distilled``) calls
``clear_updater_registry()`` at build; tests building their own composites must
do the same.
"""

from viva_ecoli_core.library.distilled_step import DistilledStep


class UniqueFlushStep(DistilledStep):
    config_schema = {"stores": "map[string]"}

    def initialize(self, config):
        self.stores = dict(config.get("stores") or {})

    def inputs(self):
        return dict(self.stores)

    def outputs(self):
        return dict(self.stores)

    def propose(self, snapshot):
        return {port: {"update": True} for port in self.stores}
