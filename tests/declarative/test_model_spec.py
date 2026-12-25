"""Task 1 — model-file schema + loader/validator."""
import textwrap

import pytest

from viva_ecoli_core.declarative.model_spec import load_model_spec, ModelSpec, SpecError


def _write(tmp_path, body: str) -> str:
    p = tmp_path / "m.yaml"
    p.write_text(textwrap.dedent(body))
    return str(p)


VALID = """
name: toy
symbols:
  k_f: {unit: "1/s", description: forward rate}
  k_r: {unit: "1/s", description: reverse rate}
  HK:  {unit: count, description: histidine kinase}
species: [HK, HKp, ATP]
parameters:
  k_f: 1.0
  k_r: 0.5
reactions:
  - id: phosphorylation
    stoichiometry: {HK: -1, HKp: 1, ATP: -1}
    rate: "k_f*HK*ATP - k_r*HKp"
contract:
  math: ["dy/dt = S . r(y)"]
  conserved_moieties:
    total_HK: {HK: 1, HKp: 1}
  requires: ["y0 >= 0"]
  ensures: ["y >= 0"]
"""


def test_loads_valid_spec(tmp_path):
    spec = load_model_spec(_write(tmp_path, VALID))
    assert isinstance(spec, ModelSpec)
    assert spec.species == ["HK", "HKp", "ATP"]
    assert spec.parameters["k_f"] == 1.0
    assert len(spec.reactions) == 1
    r = spec.reactions[0]
    assert r.id == "phosphorylation"
    assert r.stoichiometry == {"HK": -1, "HKp": 1, "ATP": -1}
    assert r.rate == "k_f*HK*ATP - k_r*HKp"
    assert spec.contract["conserved_moieties"]["total_HK"] == {"HK": 1, "HKp": 1}


def test_rate_with_undefined_symbol_raises(tmp_path):
    body = VALID.replace('rate: "k_f*HK*ATP - k_r*HKp"',
                          'rate: "k_f*HK*ATP - k_r*UNDEFINED"')
    with pytest.raises(SpecError):
        load_model_spec(_write(tmp_path, body))


def test_malformed_rate_expression_raises(tmp_path):
    body = VALID.replace('rate: "k_f*HK*ATP - k_r*HKp"', 'rate: "k_f * ("')
    with pytest.raises(SpecError):
        load_model_spec(_write(tmp_path, body))


def test_stoichiometry_species_not_declared_raises(tmp_path):
    body = VALID.replace("{HK: -1, HKp: 1, ATP: -1}", "{HK: -1, NOTASPECIES: 1}")
    with pytest.raises(SpecError):
        load_model_spec(_write(tmp_path, body))
