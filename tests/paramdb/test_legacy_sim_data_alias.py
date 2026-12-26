"""The runtime v2ecoli->viva_ecoli_core unpickle alias must work OUTSIDE pytest.

The legacy/v2ecoli ``simData.cPickle`` names ``v2ecoli.*`` modules, so anything
unpickling it (the differ CLI, a streamlining gate, any plain-python consumer)
needs ``import v2ecoli`` to resolve. conftest installs this at collection for
tests; ``install_v2ecoli_alias()`` is the importable runtime equivalent.

These run the installer in a SUBPROCESS so pytest's conftest finder is absent —
otherwise the negative control would be falsely green.
"""
from __future__ import annotations

import os
import subprocess
import sys

PY = sys.executable
ENV = {**os.environ, "PYTHONPATH": os.getcwd()}


def _run(code: str):
    return subprocess.run([PY, "-c", code], capture_output=True, text=True, env=ENV)


def test_without_install_v2ecoli_is_absent():
    """Negative control: in plain python, importing v2ecoli fails."""
    r = _run("import v2ecoli")
    assert r.returncode != 0
    assert "ModuleNotFoundError" in r.stderr or "No module named 'v2ecoli'" in r.stderr


def test_install_aliases_v2ecoli_to_viva_ecoli_core():
    r = _run(
        "from viva_ecoli_core._compare.legacy_sim_data_alias import install_v2ecoli_alias\n"
        "install_v2ecoli_alias()\n"
        "import v2ecoli\n"
        # a deep submodule the legacy pickle actually names (SimulationDataEcoli lives here)
        "import v2ecoli.processes.parca.reconstruction.ecoli.simulation_data as sd\n"
        "print(v2ecoli.__name__)\n"
        "print(sd.__name__)\n"
    )
    assert r.returncode == 0, r.stderr
    out = r.stdout.split()
    assert out[0].startswith("viva_ecoli_core")
    assert out[1].startswith("viva_ecoli_core")


def test_install_is_idempotent():
    """Calling install twice must not stack duplicate finders."""
    r = _run(
        "import sys\n"
        "from viva_ecoli_core._compare.legacy_sim_data_alias import install_v2ecoli_alias, _AliasFinder\n"
        "install_v2ecoli_alias(); install_v2ecoli_alias()\n"
        "print(sum(isinstance(f, _AliasFinder) for f in sys.meta_path))\n"
    )
    assert r.returncode == 0, r.stderr
    assert r.stdout.strip() == "1"
