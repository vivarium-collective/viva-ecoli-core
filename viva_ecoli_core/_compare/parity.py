"""Parity gate for behavior-preserving composite refactors (ported from the reference
engine's ``scripts/parity_check.py``).

Two independent checks, BOTH required (they cover different failure modes):

  1. signature: build with a NULL emitter, run N sim-seconds, emit a deep
     signature (cell_mass, dry_mass, bulk sum, recursive listeners digest,
     per-type unique-molecule _entryState counts) and compare EXACTLY to a
     golden. Catches behavior/math/scheduling drift.

  2. build-check: build with the DEFAULT (real) emitter and assert it constructs.
     Catches emitter-schema *resolve* failures the null emitter hides.

For multi-cell composites (``ecoli_colony``) there is no ``agents/0``; the
signature additionally digests every ``cells/<id>`` entry except its ``ecoli``
process node and non-reproducible physics leaves (location/velocity/angle); each
cell's remaining leaves are recorded individually (the ``colony`` key). The baseline signature is unchanged.

CLI:  python -m viva_ecoli_core._compare.parity --composite ecoli_baseline \
          --seconds 60 --compare tests/goldens/ecoli_baseline.signature.json --build-check
"""
from __future__ import annotations

import argparse
import json
import math
import os
import sys
import warnings
from pathlib import Path

import numpy as np

SIMDATA_CACHE_ENV = "VIVA_ECOLI_SIMDATA_CACHE"
# colony cell keys excluded from the digest: ``ecoli`` is the process node;
# ``location``/``velocity``/``angle`` come from the multibody physics step and are NOT
# run-to-run reproducible even within viva_ecoli_core itself (verified: same engine, same
# seed, differing values). Cell mass/length/volume/etc. are deterministic.
_COLONY_SKIP = ("ecoli", "location", "velocity", "angle")
_META_KEYS = ("meta", "_meta")


def _engine():
    """(build_composite, set_null_emitter_override). Overridable (reference capture)."""
    from viva_ecoli_core import build_composite
    from viva_ecoli_core.composites._helpers import set_null_emitter_override
    return build_composite, set_null_emitter_override


def _num(x):
    """Coerce a leaf to finite float magnitude, else None."""
    try:
        if hasattr(x, "magnitude"):
            x = x.magnitude
        if isinstance(x, bool):
            return None
        if isinstance(x, (int, float)):
            f = float(x)
            return f if math.isfinite(f) else None
    except Exception:
        return None
    return None


def _walk(obj, acc):
    """Recursively accumulate a stable numeric digest of nested state."""
    if isinstance(obj, dict):
        for k in sorted(obj, key=str):
            _walk(obj[k], acc)
    elif isinstance(obj, (list, tuple)):
        for v in obj:
            _walk(v, acc)
    elif isinstance(obj, np.ndarray):
        if obj.dtype.kind in "fiu":
            arr = obj.astype("float64", copy=False)
            arr = arr[np.isfinite(arr)]
            acc["s"] += float(arr.sum())
            acc["n"] += int(arr.size)
    else:
        f = _num(obj)
        if f is not None:
            acc["s"] += f
            acc["n"] += 1


def _leaves(obj, prefix=""):
    """Stable key -> value map of the scalar/array-sum leaves of nested state."""
    out = {}
    if isinstance(obj, dict):
        for k in sorted(obj, key=str):
            out.update(_leaves(obj[k], f"{prefix}{k}."))
    elif isinstance(obj, (list, tuple)):
        for i, v in enumerate(obj):
            out.update(_leaves(v, f"{prefix}{i}."))
    elif isinstance(obj, np.ndarray):
        if obj.dtype.kind in "fiu":
            arr = obj.astype("float64", copy=False)
            out[prefix.rstrip(".")] = float(arr[np.isfinite(arr)].sum())
    else:
        f = _num(obj)
        if f is not None:
            out[prefix.rstrip(".")] = f
    return out


def signature(composite_or_state) -> dict:
    """Deep state signature of a composite (or a raw state dict)."""
    state = getattr(composite_or_state, "state", composite_or_state) or {}
    agent = (state.get("agents") or {}).get("0") or {}
    # Biological store re-layout (I1): bulk/listeners/unique now live under the
    # `cell` group. Read the biological path, falling back to the flat path so a
    # non-relabeled state (older composites, raw cache) still signs identically.
    cell = agent.get("cell") or {}
    listeners = cell.get("observables")
    if listeners is None:
        listeners = agent.get("listeners") or {}
    mass = (listeners or {}).get("mass") or {}

    sig = {"cell_mass": _num(mass.get("cell_mass")),
           "dry_mass": _num(mass.get("dry_mass"))}

    bulk = cell.get("molecules")
    if bulk is None:
        bulk = agent.get("bulk")
    if isinstance(bulk, np.ndarray):
        cn = bulk["count"] if bulk.dtype.names and "count" in bulk.dtype.names else bulk
        sig["bulk_sum"] = float(np.asarray(cn).astype("float64", copy=False).sum())

    acc = {"s": 0.0, "n": 0}
    _walk(listeners or {}, acc)
    sig["listeners_sum"] = acc["s"]
    sig["listeners_n"] = acc["n"]

    # Unique molecules: flat (biological_layout=False) or split per molecule
    # across the biological subsystem groups (I3, cell/<subsystem>/<bio_name>).
    # Reconstruct {original_molecule: array} so the signature keeps the frozen
    # golden's molecule keys and values.
    unique = agent.get("unique")
    if unique is None:
        from viva_ecoli_core.composites.store_groups import UNIQUE_GROUPS_PHASE2
        unique = dict(cell.get("unique_molecules") or {})  # unmapped-molecule fallback
        for mol, grp in UNIQUE_GROUPS_PHASE2.items():
            node = agent
            for seg in grp:
                node = node.get(seg) if isinstance(node, dict) else None
                if node is None:
                    break
            if isinstance(node, np.ndarray):
                unique[mol] = node
    sig["unique"] = {
        k: int(np.asarray(unique[k]["_entryState"]).astype("int64", copy=False).sum())
        for k in sorted(unique)
        if isinstance(unique[k], np.ndarray)
        and unique[k].dtype.names and "_entryState" in unique[k].dtype.names
    }

    cells = state.get("cells")
    if isinstance(cells, dict) and not agent:  # colony composites
        colony = {}
        for cid in sorted(cells, key=str):
            cell = cells[cid]
            if not isinstance(cell, dict):
                continue
            colony[str(cid)] = _leaves(
                {k: v for k, v in cell.items() if k not in _COLONY_SKIP})
        sig["colony"] = colony
    return sig


def run_signature(composite_name, seconds, chunk, cache_dir=None):
    build_composite, set_null = _engine()
    set_null(True)
    try:
        c = _build(build_composite, composite_name, cache_dir)
        t = 0
        while t < seconds:
            c.run(min(chunk, seconds - t))
            t += chunk
            if ((c.state.get("agents") or {}).get("0")) is None and "cells" not in c.state:
                break
        return signature(c)
    finally:
        set_null(False)


def build_check(composite_name, cache_dir=None):
    """Build under the DEFAULT (real) emitter; raise on failure."""
    build_composite, set_null = _engine()
    set_null(False)
    _build(build_composite, composite_name, cache_dir)


def resolve_bundle_dir(cache_dir=None, bundle_path=None) -> Path:
    """Locate the ParCa bundle dir; RuntimeError if absent."""
    raw = bundle_path or cache_dir or os.environ.get(SIMDATA_CACHE_ENV)
    p = Path(raw) if raw else None
    if p is None or not p.is_dir() or not (p / "simData.cPickle").exists():
        raise RuntimeError(
            f"ParCa bundle not found at {p} (need simData.cPickle). Set "
            f"{SIMDATA_CACHE_ENV} or pass cache_dir/bundle_path.")
    return p


def _build(build_composite, name, cache_dir):
    kw = {"cache_dir": str(cache_dir)} if cache_dir is not None else {}
    try:
        return build_composite(name, **kw)
    except (FileNotFoundError, EOFError, ModuleNotFoundError) as e:
        # Narrow on purpose: missing file / truncated pickle / missing module while
        # unpickling. Other errors (AttributeError, ImportError...) propagate as-is.
        raise RuntimeError(f"ParCa bundle at {cache_dir} unloadable: "
                           f"{type(e).__name__}: {e}") from e


def _flatten(d, prefix=""):
    out = {}
    if isinstance(d, dict):
        for k in sorted(d, key=str):
            out.update(_flatten(d[k], f"{prefix}{k}."))
    else:
        out[prefix.rstrip(".")] = d
    return out


def load_golden(path) -> tuple[dict, dict]:
    g = json.loads(Path(path).read_text())
    if "signature" in g:
        return g["signature"], next((g[k] for k in _META_KEYS if k in g), {})
    return g, {}


def diff_signatures(golden: dict, sig: dict) -> list[str]:
    a, b = _flatten(golden), _flatten(sig)
    return [f"  {k}: golden={a.get(k, '<missing>')!r} actual={b.get(k, '<missing>')!r}"
            for k in sorted(set(a) | set(b)) if a.get(k, object) != b.get(k, object)]


def check_parity(composite, golden_path, *, seconds, chunk=10, cache_dir=None,
                 bundle_path=None) -> None:
    """Run ``composite`` for ``seconds`` and assert its signature equals the golden.

    AssertionError (per-leaf diff) on mismatch; RuntimeError if the bundle is
    missing/unloadable.
    """
    bundle = resolve_bundle_dir(cache_dir, bundle_path)
    golden, _ = load_golden(golden_path)
    sig = run_signature(composite, seconds, chunk, bundle)
    diffs = diff_signatures(golden, sig)
    if diffs:
        raise AssertionError(f"parity MISMATCH for {composite} vs {golden_path}:\n"
                             + "\n".join(diffs))


def main(argv=None):
    warnings.filterwarnings("ignore")
    ap = argparse.ArgumentParser()
    ap.add_argument("--composite", default="ecoli_baseline")
    ap.add_argument("--seconds", type=int, default=120)
    ap.add_argument("--chunk", type=int, default=10)
    ap.add_argument("--cache-dir", default=None,
                    help=f"ParCa bundle dir (default ${SIMDATA_CACHE_ENV})")
    ap.add_argument("--out", help="write signature JSON here")
    ap.add_argument("--compare", help="golden JSON to diff against (fail on mismatch)")
    ap.add_argument("--build-check", action="store_true",
                    help="also build under the real emitter (fail on resolve error)")
    ap.add_argument("--legacy-bundle-bypass", action="store_true",
                    help="skip cache-fingerprint verify (legacy reference bundle)")
    args = ap.parse_args(argv)
    if args.legacy_bundle_bypass:
        os.environ["VIVA_ECOLI_CORE_SKIP_CACHE_VERIFY"] = "1"
        os.environ.setdefault("VIVA_ECOLI_CORE_TRUST_DOCUMENT_FILES", "1")  # colony loads the bundle via a doc
    failed = False
    bundle = resolve_bundle_dir(args.cache_dir)

    if args.build_check:
        try:
            build_check(args.composite, bundle)
            print(f"[build-check] {args.composite}: real-emitter build OK")
        except Exception as e:
            print(f"[build-check] {args.composite}: FAILED — {type(e).__name__}: {e}")
            failed = True

    sig = run_signature(args.composite, args.seconds, args.chunk, bundle)
    blob = json.dumps(sig, sort_keys=True)
    if args.out:
        Path(args.out).write_text(blob)
        print(f"[signature] wrote {args.out}")
    print(blob)
    if args.compare:
        golden, _ = load_golden(args.compare)
        diffs = diff_signatures(golden, sig)
        if diffs:
            failed = True
            print(f"[compare] MISMATCH vs {args.compare}:\n" + "\n".join(diffs))
        else:
            print(f"[compare] identical to {args.compare}")
    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main()
