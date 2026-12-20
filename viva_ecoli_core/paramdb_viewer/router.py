"""FastAPI routes for the param-db-viewer plugin.

Mounted at ``/api/plugins/param-db-viewer/*`` by the plugin loader. All routes are
read-only over the workspace's resolved parameter DB (DuckDB opened read-only);
the whole-config decode goes through ``ParamDBReader`` so units/functions match
what the processes consume.
"""
from __future__ import annotations

from pathlib import Path

from fastapi import APIRouter, Depends
from vivarium_workbench.api.deps import get_workspace

from viva_ecoli_core.paramdb_viewer.consumers import CONFIG_CONSUMER
from viva_ecoli_core.paramdb_viewer.resolve import resolve_workspace_param_db

router = APIRouter()

_NO_DB_NOTICE = (
    "No parameter DB found for this workspace. Build one with "
    "`viva-ecoli-core-parca --mode fast`."
)


def _duckdb(db_dir: Path):
    import duckdb

    return duckdb.connect(str(Path(db_dir) / "parameters.duckdb"), read_only=True)


@router.get("/configs")
def list_configs(ws: Path = Depends(get_workspace)):
    """The audit landing: one row per cached config bundle."""
    db = resolve_workspace_param_db(ws)
    if db is None:
        return {"db": None, "configs": [], "notice": _NO_DB_NOTICE}

    con = _duckdb(db)
    try:
        rows = con.execute(
            """
            select config_name,
                   count(*)                                           as node_count,
                   sum(case when kind = 'scalar' then 1 else 0 end)   as leaf_count,
                   max(case when kind = 'array_ref' then 1 else 0 end) as has_arrays
            from params
            group by config_name
            order by node_count desc
            """
        ).fetchall()
    finally:
        con.close()

    configs = [
        {
            "name": name,
            "node_count": int(node_count),
            "leaf_count": int(leaf_count or 0),
            "has_arrays": bool(has_arrays),
            "consumer_process": CONFIG_CONSUMER.get(name, ""),
        }
        for name, node_count, leaf_count, has_arrays in rows
    ]
    return {"db": str(db), "configs": configs}
