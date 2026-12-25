"""Model compiler — the seam from the declarative manifest to executable modules.

``compile_from_manifest`` reads the model manifest and, for each process, resolves
it to the simulation module (a process-bigraph ``Process``/``Step``) that executes
it, using the module's **ProcessContract** to decide whether it is *appropriate* to
implement the model definition, and emits a connect-ready plan (address + topology
per process).

Contract-based appropriateness answers "which processes are appropriate to
implement this model definition":

- **ports** — the module's contract must declare every port the model wires
  (``topology`` ports ⊆ contract inputs ∪ outputs), so the contract accounts for
  every connection the composite makes.
- **rate law** — a *declarative* definition (one with a ``model_file``) is a
  compiled symbolic rate law over a stoichiometry; only a module whose contract
  declares a rate function (``rates_fn`` + ``rates_jac_fn``) and a stoichiometry
  key can execute it.

Today each process has one primary implementation, so "selection" validates that
the wired module is contract-appropriate; the same mechanism is the seam where an
alternative module — a different solver, or another engine's process — would
compete to implement the same declarative definition.
"""
from __future__ import annotations

import importlib
import inspect
import pkgutil

from viva_ecoli_core.declarative.model_manifest import _IMPL_PACKAGES, generate_manifest

# A declarative rate-law definition needs a module whose contract declares a
# compiled rate function and its Jacobian; stoichiometry is matched by name
# (equilibrium: ``stoichMatrix``; TCS: ``stoich_matrix_full``).
_RATE_LAW_KEYS = {"rates_fn", "rates_jac_fn"}


def _impl_classes() -> dict[str, type]:
    """``name -> class`` for every implementation module (Process/Step with a
    ``name``), so a candidate's ProcessContract can be read."""
    import process_bigraph as pb

    classes: dict[str, type] = {}
    for pkgname in _IMPL_PACKAGES:
        try:
            pkg = importlib.import_module(pkgname)
        except Exception:
            continue
        for modinfo in pkgutil.iter_modules(pkg.__path__):
            if modinfo.ispkg:
                continue
            try:
                mod = importlib.import_module(f"{pkgname}.{modinfo.name}")
            except Exception:
                continue
            for _, obj in vars(mod).items():
                if not (inspect.isclass(obj) and obj.__module__ == mod.__name__):
                    continue
                if obj in (pb.Process, pb.Step) or not issubclass(obj, (pb.Process, pb.Step)):
                    continue
                pname = getattr(obj, "name", None)
                if pname and pname not in classes:
                    classes[pname] = obj
    return classes


def _address(cls) -> str:
    """The manifest address form for a class: ``<module-basename>.<QualName>``."""
    return f"{cls.__module__.split('.')[-1]}.{cls.__qualname__}"


def _contract_ports(contract) -> set[str]:
    return set(getattr(contract, "inputs", {}) or {}) | set(
        getattr(contract, "outputs", {}) or {})


def module_satisfies(cls, *, ports, declarative: bool) -> tuple[bool, list[str]]:
    """Does ``cls``'s ProcessContract make it appropriate for a model definition
    that wires ``ports`` and is (or is not) ``declarative``? Returns (ok, reasons)."""
    contract = getattr(cls, "contract", None)
    reasons: list[str] = []
    if contract is None:
        return False, ["no ProcessContract"]
    missing_ports = set(ports) - _contract_ports(contract)
    if missing_ports:
        reasons.append(f"contract omits wired ports {sorted(missing_ports)}")
    if declarative:
        cfg = set(getattr(contract, "config", {}) or {})
        if not _RATE_LAW_KEYS <= cfg:
            reasons.append(f"no rate-law surface (needs {sorted(_RATE_LAW_KEYS)})")
        if not any("stoich" in k.lower() for k in cfg):
            reasons.append("contract declares no stoichiometry key")
    return (not reasons), reasons


def appropriate_modules(entry, *, among=None) -> list[str]:
    """The modules whose contract is appropriate to implement ``entry``'s model
    definition — the contract-based selection. ``among`` restricts the candidate
    pool (default: every registered implementation)."""
    classes = _impl_classes() if among is None else dict(among)
    ports = set((entry.get("topology") or {}).keys())
    declarative = bool(entry.get("model_file"))
    out = []
    for cls in classes.values():
        ok, _ = module_satisfies(cls, ports=ports, declarative=declarative)
        if ok:
            out.append(_address(cls))
    return sorted(out)


def compile_from_manifest(manifest=None) -> dict:
    """Compile the manifest into a connect-ready plan: for each process, the
    executable module, its wiring, and whether its contract covers the model
    definition. Listener/infrastructure entries pass through without a contract
    gate (generic machinery, no declared ProcessContract)."""
    manifest = manifest or generate_manifest()
    classes = _impl_classes()
    connections = []
    for entry in manifest["processes"]:
        kind = entry["kind"]
        conn = {
            "param_db_config": entry["param_db_config"],
            "kind": kind,
            "address": entry["address"],
            "topology": entry["topology"],
            "model_file": entry["model_file"],
            "contract_appropriate": None,
            "candidates": [],
            "notes": [],
        }
        if kind == "process":
            name = entry["param_db_config"]
            cls = classes.get(name)
            if cls is None:
                conn["notes"] = [f"no implementation class named {name!r}"]
                conn["contract_appropriate"] = False
            else:
                ok, reasons = module_satisfies(
                    cls,
                    ports=set((entry.get("topology") or {}).keys()),
                    declarative=bool(entry["model_file"]),
                )
                conn["contract_appropriate"] = ok
                conn["notes"] = reasons
                conn["candidates"] = appropriate_modules(entry)
        connections.append(conn)
    return {"model": manifest["model"], "connections": connections}


def contract_coverage_gaps(manifest=None) -> list[dict]:
    """Process-kind connections whose implementation contract does not cover the
    model definition — the actionable output of contract-based validation (a
    contract that omits a wired port, or a declarative module missing the rate-law
    surface). Empty when every process's contract is complete."""
    plan = compile_from_manifest(manifest)
    return [
        {"param_db_config": c["param_db_config"], "address": c["address"],
         "reasons": c["notes"]}
        for c in plan["connections"]
        if c["kind"] == "process" and not c["contract_appropriate"]
    ]
