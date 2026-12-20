"""chromosome_replication is pure baseline science: no mechanistic_replisome runtime switch."""
import inspect

from viva_ecoli_core.processes import chromosome_replication as cr


def test_no_mechanistic_replisome_switch():
    assert "mechanistic_replisome" not in inspect.getsource(cr)
    assert "mechanistic_replisome" not in cr.ChromosomeReplication.config_schema
