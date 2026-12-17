"""Conservation-reconcile store type (the allocator core).

``ReconcileStore`` (registered as type ``reconcile_store``) resolves resource
contention among several processes drawing from, and producing into, the same
``count`` field of a structured numpy array — by *weighted-proportional
conservation*. It is the correctness heart of the distilled-ecoli allocator: a
bug here silently corrupts every downstream parity measurement.

Delta format
------------
Each delta entry is a triple ``(idx, value, weight)``:

* ``idx``    — index into the array's ``count`` field.
* ``value``  — signed change. ``value > 0`` is a *production*; ``value < 0`` is a
  *draw* (consumption).
* ``weight`` — the per-process weight used to split a scarce pool. Optional; a
  2-tuple ``(idx, value)`` is treated as ``weight = 1.0``.

Reconcile
---------
``reconcile`` CONCATENATES every proposer's triple-list from one execution layer
(exactly like ``BulkNumpyUpdate``), so no writer is silently dropped. It receives
ONLY the list of updates, never the state.

Apply (per idx)
---------------
1. Split the idx's entries into productions (``value > 0``) and draws
   (``value < 0``).
2. Apply productions in full.
3. ``available = pool[idx] + Σproductions``. If ``available + Σdraws >= 0`` every
   draw applies in full. Otherwise the draws are scaled down so their total is
   exactly ``available`` — the pool hits 0 and never goes negative — splitting the
   available integer units across draws by **weighted largest-remainder integer
   allocation**:

       target_i = available * (w_i*|value_i|) / Σ_j(w_j*|value_j|)

   floor each target, then hand the leftover integer units to the largest
   fractional remainders, ties broken by a FIXED canonical order. No RNG.
4. Apply the (possibly scaled, integer) draws; raise if any ``count < 0``.

   NOTE: "conserved" here is PER-POOL (sum of draws == available for that
   molecule) plus non-negativity. Only DRAWS are scaled under contention;
   productions are applied in full, so cross-molecule reaction STOICHIOMETRY is
   NOT preserved on a contended tick.

Determinism / order-independence
--------------------------------
The result is a pure function of the *set* of triples: productions are summed,
and the largest-remainder split orders contested draws by an intrinsic canonical
key — ``(-remainder, value, weight)`` — not by arrival order. So a parallel
fan-out of proposers yields exactly the same counts as a sequential one.
"""

import math
from collections import defaultdict
from dataclasses import dataclass


from bigraph_schema.schema import Node
from bigraph_schema.methods.apply import apply
from bigraph_schema.methods.reconcile import reconcile


@dataclass(kw_only=True)
class ReconcileStore(Node):
    pass


def allocate_draws(available, draws):
    """Weighted largest-remainder INTEGER allocation of a scarce pool.

    Parameters
    ----------
    available : int
        Non-negative integer pool to distribute (``pool + Σproductions``).
    draws : list[tuple]
        Draw entries ``(value, weight)`` with ``value < 0``. ``weight`` is the
        per-process weight.

    Returns
    -------
    list[int]
        The non-negative integer magnitude granted to each draw, aligned to
        ``draws``. When the pool covers total demand, each draw gets its full
        ``|value|``; otherwise the magnitudes sum to exactly ``available``, split
        by weight proportion ``w_i / Σw_j`` of the pool but **capped at each
        draw's own request ``|value_i|``** (a process never consumes more than its
        reaction asked for). Capacity freed by a cap is redistributed
        proportionally among the still-uncapped draws (water-filling), repeated
        until no draw exceeds its request or the pool is spent. The final capped
        targets are then rounded by deterministic largest-remainder (ties broken
        by the canonical key ``(value, weight)`` — intrinsic to the entry, so
        order-independent).
    """
    n = len(draws)
    if n == 0:
        return []

    demands = [int(-value) for value, _weight in draws]
    total_demand = sum(demands)

    available = int(available)
    if available <= 0:
        return [0] * n
    if available >= total_demand:
        # Pool covers everyone: each draw applies in full.
        return demands

    weights = [float(weight) for _value, weight in draws]

    # --- water-filling: fractional targets, each capped at its own demand ------
    # Capacity freed by a cap is redistributed proportionally among the draws
    # still below their cap, iterating until the assignment is stable.
    targets = [0.0] * n
    capped = [False] * n
    remaining = float(available)
    while True:
        active = [i for i in range(n) if not capped[i]]
        if not active:
            break
        # Sum weights of the active set in a FIXED canonical order so the float
        # sum is bit-stable under any arrival order (integer weights are already
        # exact; this guards non-integer weights against ULP-level reordering).
        canonical = sorted(active, key=lambda i: (draws[i][0], draws[i][1], i))
        w_sum = math.fsum(weights[i] for i in canonical)
        use_demand = w_sum <= 0.0
        if use_demand:
            # All active weights are zero: fall back to a demand-proportional
            # split so the pool is still fully consumed under contention.
            w_sum = math.fsum(float(demands[i]) for i in canonical)
        if w_sum <= 0.0:
            break
        for i in active:
            w_i = float(demands[i]) if use_demand else weights[i]
            targets[i] = remaining * w_i / w_sum
        exceed = [i for i in active if targets[i] >= demands[i]]
        if not exceed:
            break
        for i in exceed:
            targets[i] = float(demands[i])
            capped[i] = True
            remaining -= demands[i]
        if remaining <= 0.0:
            break

    # --- integer largest-remainder rounding of the capped targets -------------
    floors = [int(math.floor(t)) for t in targets]
    leftover = available - sum(floors)

    # Hand leftover units to the largest fractional remainders. Capped draws have
    # integer targets (remainder 0) so they sort last and are never bumped past
    # their request. Tie-break by a FIXED canonical key intrinsic to the entry
    # (value, then weight), so the result is identical for any arrival order.
    order = sorted(
        range(n),
        key=lambda i: (-(targets[i] - floors[i]), draws[i][0], draws[i][1], i),
    )
    result = list(floors)
    for k in range(int(leftover)):
        result[order[k]] += 1
    return result


@apply.dispatch
def apply(schema: ReconcileStore, state, update, path):
    if update is None or state is None:
        return (state if update is None else update), []

    try:
        state.flags.writeable = True
    except ValueError:
        state = state.copy()
        state.flags.writeable = True

    counts = state["count"]

    # Group every triple by idx; default weight 1.0 for 2-tuple entries.
    by_idx = defaultdict(list)
    for entry in update:
        idx = entry[0]
        value = entry[1]
        weight = entry[2] if len(entry) > 2 else 1.0
        by_idx[idx].append((value, weight))

    for idx, entries in by_idx.items():
        productions = sum(value for value, _w in entries if value > 0)
        draws = [(value, weight) for value, weight in entries if value < 0]

        # Productions apply in full and feed availability.
        if productions:
            counts[idx] += productions

        if not draws:
            continue

        available = int(counts[idx])  # == pool + Σproductions
        total_demand = sum(-value for value, _w in draws)

        if available >= total_demand:
            # Uncontended: every draw applies in full.
            counts[idx] += sum(value for value, _w in draws)
        else:
            # Contested: scale draws to consume exactly `available` -> pool = 0.
            allocs = allocate_draws(available, draws)
            counts[idx] -= sum(allocs)

    # Guardrail (MANDATORY, unconditional -- not an ``assert``, which ``python -O``
    # strips): the reconcile must never drive a count negative.
    _neg = state["count"] < 0
    if _neg.any():
        raise ValueError(
            "reconcile_store drove a count negative at leaf indices "
            f"{[int(i) for i in _neg.nonzero()[0]]}"
        )
    return state, []


@reconcile.dispatch
def reconcile(schema: ReconcileStore, updates: list):
    """Combine every proposer's triple-list from one execution layer by
    CONCATENATION, so ``apply`` sees all draws and productions together and can
    conserve the shared pool across writers.

    Receives ONLY the list of updates (never the state). Mirrors
    ``BulkNumpyUpdate.reconcile``: without it a ``Node`` subclass falls back to
    ``reconcile(Node, ...)`` ("last non-None wins"), which would silently discard
    every contending writer but the last — defeating conservation entirely.
    """
    combined = []
    for update in updates:
        if update is None:
            continue
        combined.extend(update)
    return combined or None
