"""Metabolism has ONE behavior: mechanistic aa-uptake is always applied."""
import inspect


def test_metabolism_has_no_mechanistic_aa_transport_switch():
    from viva_ecoli_core.processes import metabolism as m

    assert "mechanistic_aa_transport" not in m.Metabolism.config_schema
    assert "mechanistic_aa_transport" not in inspect.getsource(m)
