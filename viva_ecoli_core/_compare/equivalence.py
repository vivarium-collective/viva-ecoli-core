"""Statistical-equivalence gate for Tier-B (deviating) optimizations.

The bit-for-bit parity gate (``parity.py``) forbids ANY numeric change, so it
goes red the instant a speedup deviates. Tier-B optimizations (multi-rate
metabolism, looser solver tolerances, solver swaps) deliberately deviate, so
they need a weaker but principled contract: two engine variants are *equivalent*
if their K-seed ENSEMBLES of a biological phenotype vector are statistically
indistinguishable, within a per-observable tolerance.

Because the model is stochastic, even the bit-exact engine has seed-to-seed
spread, so equivalence is inherently distributional (ensembles, not single
trajectories). The tolerances below are CALIBRATED against the reference
ensemble's own spread (8 seeds, measured 2026-12):

    observable          CV @200s   CV @500s     role
    dry_mass              0.02%      0.31%       primary   (growth/biomass integral)
    protein_mass_fraction 0.03%      0.10%       primary   (composition)
    rna_mass_fraction     0.11%      0.54%       primary   (composition)
    instantaneous growth  3.7%       18.7%       advisory  (volatile single-instant)
    ppgpp_conc            2.4%       19.8%       advisory  (volatile single-instant)

PRIMARY observables are tight enough that a 2-3% deviation shows at many sigma;
they alone decide the gate. ADVISORY observables are reported for insight but do
not fail the gate — their single-instant seed spread (up to ~20%) swamps a 2-3%
signal. (A stable growth-rate signal comes from ``dry_mass`` itself, the growth
integral, not the instantaneous listener.)

Workload note: ecoli-core's near-term use is discovery-loop exploration, so the
bar is phenotype trends within ~2-3%, not exact internal counts.
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np

# name -> (observable_group, leaf, rel_tol, role)
PHENOTYPE: dict[str, tuple[str, str, float, str]] = {
    "dry_mass":      ("mass", "dry_mass", 0.03, "primary"),
    "protein_frac":  ("mass", "protein_mass_fraction", 0.03, "primary"),
    "rna_frac":      ("mass", "rna_mass_fraction", 0.03, "primary"),
    "growth_rate":   ("mass", "instantaneous_growth_rate", 0.25, "advisory"),
    "ppgpp_conc":    ("growth_limits", "ppgpp_conc", 0.25, "advisory"),
}

DEFAULT_SECONDS = 350
DEFAULT_SEEDS = tuple(range(8))


def _scalar(v) -> float:
    return float(np.asarray(getattr(v, "magnitude", v)).ravel()[0])


def _engine():
    """(build_composite, set_null_emitter_override). Mirrors parity._engine so the
    gate and the parity gate share one build path."""
    from viva_ecoli_core import build_composite
    from viva_ecoli_core.composites._helpers import set_null_emitter_override
    return build_composite, set_null_emitter_override


def phenotype(cache_dir, seed: int, seconds: int = DEFAULT_SECONDS, chunk: int = 10,
              composite: str = "ecoli_baseline") -> dict[str, float]:
    """Run one seed to ``seconds`` sim-time; return the phenotype vector.

    Uses the null emitter (no RAM emit) and reads the final state leaves directly.
    """
    build_composite, set_null = _engine()
    set_null(True)
    try:
        c = build_composite(composite, seed=seed, cache_dir=str(cache_dir))
        t = 0
        while t < seconds:
            c.run(min(chunk, seconds - t))
            t += chunk
            if ((c.state.get("agents") or {}).get("0")) is None:
                break
        agent = (c.state.get("agents") or {}).get("0")
        if agent is None:
            raise RuntimeError("no agents/0 in final state (divided or unbuilt?)")
        obs = agent["cell"]["observables"]
        return {name: _scalar(obs[grp][leaf]) for name, (grp, leaf, _t, _r) in PHENOTYPE.items()}
    finally:
        set_null(False)


def ensemble(cache_dir, seeds=DEFAULT_SEEDS, seconds: int = DEFAULT_SECONDS,
             chunk: int = 10, composite: str = "ecoli_baseline") -> dict[str, list[float]]:
    """Phenotype vector for each seed -> {observable: [value per seed]}."""
    rows = [phenotype(cache_dir, s, seconds=seconds, chunk=chunk, composite=composite)
            for s in seeds]
    return {name: [r[name] for r in rows] for name in PHENOTYPE}


def summarize(ens: dict[str, list[float]]) -> dict[str, tuple[float, float, int]]:
    """{observable: (mean, population_std, n)}."""
    out = {}
    for name, vals in ens.items():
        n = len(vals)
        m = float(np.mean(vals))
        sd = float(np.std(vals))  # population std
        out[name] = (m, sd, n)
    return out


@dataclass
class _Row:
    name: str
    role: str
    ref_mean: float
    cand_mean: float
    rel_diff: float
    tol: float
    sigma: float  # |cand-ref| in units of ref seed-std (inf if ref std == 0)
    ok: bool


@dataclass
class EquivalenceResult:
    passed: bool
    rows: list[_Row] = field(default_factory=list)

    def report(self) -> str:
        lines = [f"{'observable':14} {'role':8} {'ref':>12} {'cand':>12} "
                 f"{'rel%':>8} {'tol%':>6} {'sigma':>7}  ok"]
        for r in self.rows:
            lines.append(
                f"{r.name:14} {r.role:8} {r.ref_mean:12.5g} {r.cand_mean:12.5g} "
                f"{r.rel_diff*100:8.2f} {r.tol*100:6.1f} "
                f"{('inf' if math.isinf(r.sigma) else f'{r.sigma:7.1f}'):>7}  "
                f"{'OK' if r.ok else 'FAIL'}")
        verdict = "EQUIVALENT" if self.passed else "NOT EQUIVALENT"
        lines.append(f"-> {verdict} (primary observables within tolerance: {self.passed})")
        return "\n".join(lines)


def compare(ref_sum: dict[str, tuple[float, float, int]],
            cand_sum: dict[str, tuple[float, float, int]]) -> EquivalenceResult:
    """Decide equivalence: PASS iff every PRIMARY observable's ensemble-mean
    relative difference is within its tolerance. Advisory observables are
    reported but never fail the gate.
    """
    rows: list[_Row] = []
    passed = True
    for name, (grp, leaf, tol, role) in PHENOTYPE.items():
        ref_m, ref_sd, _ = ref_sum[name]
        cand_m, _, _ = cand_sum[name]
        rel = (cand_m - ref_m) / ref_m if ref_m else float("inf")
        sigma = abs(cand_m - ref_m) / ref_sd if ref_sd else float("inf")
        ok = abs(rel) <= tol
        if role == "primary" and not ok:
            passed = False
        rows.append(_Row(name, role, ref_m, cand_m, rel, tol, sigma, ok))
    return EquivalenceResult(passed=passed, rows=rows)


def assert_equivalent(ref_sum, cand_sum) -> EquivalenceResult:
    """Raise AssertionError (with the full report) if any PRIMARY observable
    is out of tolerance; otherwise return the result."""
    res = compare(ref_sum, cand_sum)
    if not res.passed:
        raise AssertionError("statistical-equivalence gate FAILED:\n" + res.report())
    return res
