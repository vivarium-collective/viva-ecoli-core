"""The model compiler — the step that reads the manifest, uses each candidate
module's ProcessContract to decide which is appropriate to implement the model
definition, and emits a connect-ready plan (address + topology per process).

Bundle-free: contracts and topology are class-level declarations.
"""
from __future__ import annotations

from viva_ecoli_core.declarative.model_compiler import (
    appropriate_modules,
    compile_from_manifest,
    contract_coverage_gaps,
)
from viva_ecoli_core.declarative.model_manifest import generate_manifest

DECLARATIVE = {"ecoli-two-component-system", "ecoli-equilibrium"}


def test_compile_connects_every_process_to_an_executable_module():
    """Every model-dynamics process resolves to an executable module and carries
    its wiring — a connect-ready plan — with a boolean contract verdict."""
    plan = compile_from_manifest()
    procs = [c for c in plan["connections"] if c["kind"] == "process"]
    assert len(procs) == 15
    for c in procs:
        assert c["address"], f"{c['param_db_config']} did not resolve to a module"
        assert c["topology"], f"{c['param_db_config']} has no wiring"
        assert isinstance(c["contract_appropriate"], bool)


def test_declarative_processes_contracts_cover_their_wiring():
    """The processes we state declaratively (TCS, equilibrium) have complete
    contracts — every wired port is declared, and the rate-law surface is present."""
    plan = compile_from_manifest()
    for c in plan["connections"]:
        if c["param_db_config"] in DECLARATIVE:
            assert c["contract_appropriate"] is True, c["notes"]


def test_selection_recovers_the_wired_module_where_the_contract_is_complete():
    """For a process whose contract covers its wiring, the contract-based selector
    — given only the model definition — recovers the module the composite wires."""
    plan = compile_from_manifest()
    for c in plan["connections"]:
        if c["kind"] != "process" or not c["contract_appropriate"]:
            continue
        entry = next(
            e for e in generate_manifest()["processes"]
            if e["param_db_config"] == c["param_db_config"])
        assert entry["address"] in appropriate_modules(entry), (
            f"{c['param_db_config']}: selection did not recover {entry['address']}")


def test_declarative_appropriateness_needs_a_rate_law_contract():
    """A declarative (rate-law) definition is implementable only by a module whose
    contract declares a compiled rate law + stoichiometry. Equilibrium qualifies;
    Metabolism (FBA, bulk/listeners ports but no rate-law surface) does not."""
    eq = next(
        e for e in generate_manifest()["processes"]
        if e["param_db_config"] == "ecoli-equilibrium")
    cands = appropriate_modules(eq)
    assert any(c.endswith(".Equilibrium") for c in cands)
    assert not any(c.endswith(".Metabolism") for c in cands)


def test_contract_coverage_gaps_are_reported_not_hidden():
    """Contract validation surfaces real contract/topology mismatches. The known
    gaps are reported with the ports they omit; the declarative processes are not
    among them."""
    gaps = {g["param_db_config"] for g in contract_coverage_gaps()}
    assert DECLARATIVE.isdisjoint(gaps)
    # the gate must actually be discriminating — it found real gaps, not zero
    assert gaps  # (if contracts are later completed, relax this)


def test_compiled_plan_is_ordered_and_complete():
    manifest = generate_manifest()
    plan = compile_from_manifest(manifest)
    assert [c["param_db_config"] for c in plan["connections"]] == [
        p["param_db_config"] for p in manifest["processes"]]
