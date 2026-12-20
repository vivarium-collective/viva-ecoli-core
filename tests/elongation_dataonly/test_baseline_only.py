"""Task 2 -- the elongation process has ONE behavior (the shipped mechanistic/charging baseline)."""
import inspect

import pytest

SWITCHES = (
    "aa_supply_in_charging",
    "mechanistic_translation_supply",
    "mechanistic_aa_transport",
    "mechanistic_supply",
)


def test_elongation_has_no_mode_switches():
    from viva_ecoli_core.processes import polypeptide_elongation as pe

    schema = pe.BasePolypeptideElongation.config_schema
    for k in SWITCHES:
        assert k not in schema, f"mode switch {k!r} still in config_schema"
    assert "aa_supply_scaling" not in schema
    src = inspect.getsource(pe)
    for k in SWITCHES + ("aa_supply_scaling",):
        assert k not in src, f"{k!r} still referenced in polypeptide_elongation.py"
    assert not hasattr(pe, "TranslationSupplyPolypeptideElongation")
    assert "not self.ppgpp_regulation" not in src


def test_getter_does_not_inject_aa_supply_scaling():
    from viva_ecoli_core.library import sim_data

    cls = next(c for c in vars(sim_data).values()
               if inspect.isclass(c) and hasattr(c, "get_polypeptide_elongation_config"))
    src = inspect.getsource(cls.get_polypeptide_elongation_config)
    for k in ("aa_supply_scaling",) + SWITCHES:
        assert f'"{k}"' not in src, k


def test_amino_acid_supply_still_reached_in_baseline(aa_rich_bundle):
    from viva_ecoli_core.processes.polypeptide_elongation import SteadyStatePolypeptideElongation
    from .conftest import build_aa_rich_elongation

    comp, proc = build_aa_rich_elongation(aa_rich_bundle)
    calls = {"n": 0}
    orig = proc._amino_acid_supply

    def spy(*a, **k):
        calls["n"] += 1
        return orig(*a, **k)

    proc._amino_acid_supply = spy
    comp.run(1)
    assert isinstance(proc, SteadyStatePolypeptideElongation)
    assert calls["n"] >= 1
