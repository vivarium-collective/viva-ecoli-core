"""Machinery tests for the Tier-B statistical-equivalence gate.

These validate the GATE, not any optimization: (1) it does not false-alarm on
pure seed variation of the same engine, and (2) it catches a real phenotype
deviation. Bundle-dependent and stochastic-ensemble-heavy, so opt-in exactly
like the parity gate (skips when VIVA_ECOLI_SIMDATA_CACHE is unset). A real
Tier-B change validates itself by running `equivalence.ensemble` on the
candidate engine and comparing to the reference ensemble with more seeds.
"""
from viva_ecoli_core._compare.equivalence import (
    compare,
    ensemble,
    summarize,
)

# Small config to stay affordable as a committed test; the real gate uses more
# seeds / a longer horizon (equivalence.DEFAULT_SEEDS / DEFAULT_SECONDS).
_SECONDS = 150
_REF_SEEDS = (0, 1, 2)
_CAND_SEEDS = (3, 4, 5)


def test_gate_does_not_false_alarm_on_seed_variation(legacy_cache_dir, legacy_bundle_verify_bypass):
    """Same engine, disjoint seed sets -> EQUIVALENT (primary observables within tol)."""
    ref = summarize(ensemble(legacy_cache_dir, seeds=_REF_SEEDS, seconds=_SECONDS))
    cand = summarize(ensemble(legacy_cache_dir, seeds=_CAND_SEEDS, seconds=_SECONDS))
    res = compare(ref, cand)
    assert res.passed, "gate false-alarmed on pure seed variation:\n" + res.report()


def test_gate_catches_dry_mass_deviation(legacy_cache_dir, legacy_bundle_verify_bypass):
    """A +10% dry-mass shift in the candidate ensemble must fail the gate."""
    ref = summarize(ensemble(legacy_cache_dir, seeds=_REF_SEEDS, seconds=_SECONDS))
    bad = dict(ref)
    m, sd, n = bad["dry_mass"]
    bad["dry_mass"] = (m * 1.10, sd, n)
    res = compare(ref, bad)
    assert not res.passed, "gate missed a +10% dry_mass deviation:\n" + res.report()
    assert any(r.name == "dry_mass" and not r.ok for r in res.rows)


def test_advisory_observables_do_not_fail_gate():
    """Advisory (volatile) observables are reported but never decide the gate."""
    ref = {"dry_mass": (400.0, 1.0, 8), "protein_frac": (0.48, 0.001, 8),
           "rna_frac": (0.13, 0.001, 8), "growth_rate": (2e-4, 1e-5, 8),
           "ppgpp_conc": (45.0, 5.0, 8)}
    cand = dict(ref)
    # blow up both advisory observables by 50%; primaries unchanged
    cand["growth_rate"] = (3e-4, 1e-5, 8)
    cand["ppgpp_conc"] = (67.5, 5.0, 8)
    res = compare(ref, cand)
    assert res.passed, "advisory observables wrongly failed the gate:\n" + res.report()
