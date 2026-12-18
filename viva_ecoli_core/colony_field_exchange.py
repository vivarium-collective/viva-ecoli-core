"""ColonyFieldExchange — couple colony cells to a shared 2D field.

Why this exists instead of viva-munk's ``CellFieldExchange``: in this
process-bigraph stack a process's update to a ``map[float]`` store (the cells'
``local``/``exchange`` sub-maps) is applied **additively** and only on keys that
already exist. viva-munk's ``CellFieldExchange`` assumes *set* semantics — it
"resets" a cell's exchange by writing ``{mol: 0.0}`` and writes ``local`` as the
absolute sampled value. Under additive application the reset is a no-op (exchange
accumulates, so the field over-depletes) and ``local`` sums every sample.

This step is written for additive stores:

- **deposit** — it differences each cell's *cumulative* ``exchange`` against the
  previous tick to recover the per-tick uptake/secretion, and adds that per-tick
  amount into the field bin (the field is ``map[array]``; additive is exactly
  what diffusion + deposition want). No reset is needed.
- **sample** — it writes ``local`` as the *delta toward* the freshly sampled
  concentration (``sample - last_sample``); additive application then lands
  ``local`` exactly at the current sample, so the whole-cell model senses the
  real local concentration rather than a running sum.

Units match ``bridge.EcoliWCM``: ``exchange`` carries a field amount
(``counts·1e18/N_A``) so ``amount / bin_volume(µm³)`` is a concentration in mM.
The cells' ``local``/``exchange`` keys must be pre-seeded (see
``bridge.colony_cell``) or the additive store drops the writes.
"""
import numpy as np

from process_bigraph import Process


class ColonyFieldExchange(Process):

    config_schema = {
        # (nx, ny) — parity with DiffusionAdvection; field arrays are (ny, nx).
        'n_bins': 'tuple[integer,integer]',
        'bounds': 'tuple[float,float]',               # (xmax, ymax) µm
        'depth': {'_type': 'float', '_default': 1.0},  # bin vertical extent µm
        # {field_name: ecoli exchange key} — only these species are exchanged.
        'field_species': {'_default': {}},
    }

    def initialize(self, config):
        self.nx, self.ny = (int(v) for v in config['n_bins'])
        self.xmax, self.ymax = (float(v) for v in config['bounds'])
        # A falsy depth (0.0 / missing) means "use the schema default" — handle it
        # here rather than relying on process-bigraph's config-fill (newer pbg
        # passes an explicit 0.0 through instead of substituting the default).
        self.depth = float(config.get('depth') or 1.0)
        if self.nx <= 0 or self.ny <= 0 or self.xmax <= 0 or self.ymax <= 0 or self.depth <= 0:
            raise ValueError("n_bins/bounds/depth must be positive")
        self.bin_volume = (self.xmax / self.nx) * (self.ymax / self.ny) * self.depth
        self.species = list(config.get('field_species') or {})
        self._prev_exchange: dict = {}   # per-cell cumulative-exchange baseline
        self._prev_local: dict = {}      # per-cell last-sampled local

    def _field_port(self):
        return {'_type': 'map',
                '_value': {'_type': 'array', '_shape': self.config['n_bins'], '_data': 'float'}}

    def inputs(self):
        return {'agents': 'map[pymunk_agent]', 'fields': self._field_port()}

    def outputs(self):
        return {'agents': 'map[pymunk_agent]', 'fields': self._field_port()}

    def _bin(self, value, hi, n):
        idx = int((float(value) / hi) * n) if hi > 0 else 0
        return min(max(idx, 0), n - 1)

    def update(self, state, interval):
        agents = state.get('agents') or {}
        fields = state.get('fields') or {}
        if not agents or not fields:
            return {'agents': {}, 'fields': {}}

        field_delta = {m: np.zeros((self.ny, self.nx), dtype=float) for m in fields}
        agent_delta = {}

        for aid, cell in agents.items():
            loc = cell.get('location')
            if loc is None:
                continue
            xb = self._bin(loc[0], self.xmax, self.nx)
            yb = self._bin(loc[1], self.ymax, self.ny)

            # Per-tick exchange = cumulative now - cumulative last tick.
            exch = cell.get('exchange') or {}
            prev = self._prev_exchange.setdefault(aid, {})
            for m in self.species:
                if m not in field_delta:
                    continue
                cur = float(exch.get(m, 0.0))
                d = cur - float(prev.get(m, cur))   # first sight of a cell -> 0
                prev[m] = cur
                field_delta[m][yb, xb] += d / self.bin_volume

            # Sample every field; write local as a delta toward the sample so
            # additive application lands local at the current concentration.
            pl = self._prev_local.setdefault(aid, {})
            ld = {}
            for m, arr in fields.items():
                a = np.asarray(arr, dtype=float)
                s = float(a[yb, xb]) if a.ndim == 2 else (float(a[xb]) if a.ndim == 1 else 0.0)
                ld[m] = s - float(pl.get(m, 0.0))
                pl[m] = s
            agent_delta[aid] = {'local': ld}

        return {'agents': agent_delta, 'fields': field_delta}
