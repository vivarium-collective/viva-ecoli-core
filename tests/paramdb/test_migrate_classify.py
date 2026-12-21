from viva_ecoli_core.paramdb import migrate, schema
from viva_ecoli_core.paramdb.overlay import BASE_REF_FILENAME


def _mk(d, *names):
    d.mkdir(parents=True, exist_ok=True)
    for n in names:
        (d / n).write_text("x")
    return d


def test_full(tmp_path):
    d = _mk(tmp_path / "a", schema.DB_FILENAME, "initial_state.json")
    assert migrate.classify_dir(d) == migrate.FULL


def test_thin(tmp_path):
    d = _mk(tmp_path / "a", BASE_REF_FILENAME, schema.DB_FILENAME, "initial_state.json")
    assert migrate.classify_dir(d) == migrate.THIN


def test_base(tmp_path):
    d = _mk(tmp_path / "a", schema.DB_FILENAME, "chassis.pkl", "meta.json")
    assert migrate.classify_dir(d) == migrate.BASE


def test_other(tmp_path):
    assert migrate.classify_dir(_mk(tmp_path / "e")) == migrate.OTHER
    assert migrate.classify_dir(_mk(tmp_path / ".migrate-tmp", "junk")) == migrate.OTHER
