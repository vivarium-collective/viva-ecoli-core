"""FastAPI-free DB queries shared by the live routes and the offline snapshot."""
from __future__ import annotations

from pathlib import Path

from viva_ecoli_core.paramdb_viewer.consumers import CONFIG_CONSUMER


def open_db(db_dir: str | Path):
    """A read-only DuckDB connection to the param DB's ``parameters.duckdb``."""
    import duckdb

    return duckdb.connect(str(Path(db_dir) / "parameters.duckdb"), read_only=True)


def configs_payload(db_dir: str | Path) -> list[dict]:
    """One audit row per cached config bundle (name, counts, arrays, consumer)."""
    con = open_db(db_dir)
    try:
        rows = con.execute(
            """
            select config_name,
                   count(*)                                            as node_count,
                   sum(case when kind = 'scalar' then 1 else 0 end)    as leaf_count,
                   max(case when kind = 'array_ref' then 1 else 0 end) as has_arrays
            from params
            group by config_name
            order by node_count desc
            """
        ).fetchall()
    finally:
        con.close()
    return [
        {
            "name": name,
            "node_count": int(node_count),
            "leaf_count": int(leaf_count or 0),
            "has_arrays": bool(has_arrays),
            "consumer_process": CONFIG_CONSUMER.get(name, ""),
        }
        for name, node_count, leaf_count, has_arrays in rows
    ]
