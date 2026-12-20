"""FastAPI routes for the param-db-viewer plugin.

Mounted at ``/api/plugins/param-db-viewer/*`` by the plugin loader. All routes are
read-only over the workspace's resolved parameter DB (DuckDB opened read-only);
the whole-config decode goes through ``ParamDBReader`` so units/functions match
what the processes consume.
"""
from __future__ import annotations

import json
from pathlib import Path

from fastapi import APIRouter, Depends, HTTPException
from vivarium_workbench.api.deps import get_workspace

from viva_ecoli_core.paramdb_viewer.consumers import CONFIG_CONSUMER
from viva_ecoli_core.paramdb_viewer.resolve import resolve_workspace_param_db

router = APIRouter()

_PREVIEW_MAX = 80


def _edge_label(edge: str | None) -> str:
    """Human label for a node from its ``edge`` JSON (dict key / list index / field)."""
    if not edge:
        return "(root)"
    try:
        e = json.loads(edge)
    except (TypeError, ValueError):
        return str(edge)
    if "key" in e:
        k = e["key"]
        return str(k.get("v") if isinstance(k, dict) else k)
    if "i" in e:
        return f"[{e['i']}]"
    if "s" in e:
        return str(e["s"])
    return str(e)


def _json_safe(v):
    try:
        import numpy as np

        if isinstance(v, np.generic):
            return v.item()
    except Exception:  # noqa: BLE001
        pass
    return v


def _preview(kind: str, value: str | None):
    """A short, JSON-safe preview of a leaf value (None for containers)."""
    if kind == "scalar" and value is not None:
        try:
            from viva_ecoli_core.paramdb.reader import _decode_scalar

            dec = _json_safe(_decode_scalar(json.loads(value)))
            s = str(dec)
            return dec if len(s) <= _PREVIEW_MAX else s[:_PREVIEW_MAX] + "…"
        except Exception:  # noqa: BLE001
            return None
    if kind == "quantity_unum" and value is not None:
        try:
            return {"units": json.loads(value).get("unit")}
        except Exception:  # noqa: BLE001
            return None
    if kind == "array_ref":
        return "⟨array⟩"
    return None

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


def _require_db(ws: Path) -> Path:
    db = resolve_workspace_param_db(ws)
    if db is None:
        raise HTTPException(status_code=404, detail=_NO_DB_NOTICE)
    return db


@router.get("/config/{name}/children")
def config_children(name: str, parent: str = "root",
                    ws: Path = Depends(get_workspace)):
    """One tree level: the direct children of ``parent`` (``root`` = NULL-parent)."""
    db = _require_db(ws)
    con = _duckdb(db)
    try:
        if parent == "root":
            # Skip the single NULL-parent wrapper node and return its children
            # (the bundle's top-level entries) directly.
            root_row = con.execute(
                "select node_id from params where config_name = ? "
                "and parent_id is null order by ord limit 1", [name]).fetchone()
            if root_row is None:
                return {"config": name, "parent": "root", "nodes": []}
            where, args = "parent_id = ?", [name, root_row[0]]
        else:
            try:
                args = [name, int(parent)]
            except ValueError:
                raise HTTPException(
                    status_code=400, detail="parent must be an int or 'root'")
            where = "parent_id = ?"
        rows = con.execute(
            f"select node_id, edge, kind, value from params "
            f"where config_name = ? and {where} order by ord",
            args,
        ).fetchall()
        parents = {
            r[0] for r in con.execute(
                "select distinct parent_id from params "
                "where config_name = ? and parent_id is not null", [name]).fetchall()
        }
    finally:
        con.close()

    nodes = [
        {
            "node_id": node_id,
            "label": _edge_label(edge),
            "kind": kind,
            "has_children": node_id in parents,
            "preview": _preview(kind, value),
        }
        for node_id, edge, kind, value in rows
    ]
    return {"config": name, "parent": parent, "nodes": nodes}


@router.get("/config/{name}/search")
def config_search(name: str, q: str, limit: int = 100,
                  ws: Path = Depends(get_workspace)):
    """``key_path`` substring search within one bundle, bounded by ``limit``."""
    limit = max(1, min(int(limit), 1000))
    db = _require_db(ws)
    con = _duckdb(db)
    try:
        rows = con.execute(
            "select node_id, key_path, kind from params "
            "where config_name = ? and key_path like ? order by key_path limit ?",
            [name, f"%{q}%", limit],
        ).fetchall()
    finally:
        con.close()
    matches = [{"node_id": n, "key_path": kp, "kind": k} for n, kp, k in rows]
    return {"config": name, "q": q, "limit": limit,
            "matches": matches, "truncated": len(matches) == limit}


@router.get("/config/{name}/node/{node_id}")
def config_node(name: str, node_id: int, ws: Path = Depends(get_workspace)):
    """A single node's decoded value, kind, units (quantities), and key_path."""
    db = _require_db(ws)
    con = _duckdb(db)
    try:
        row = con.execute(
            "select key_path, kind, value, edge from params "
            "where config_name = ? and node_id = ?", [name, node_id],
        ).fetchone()
    finally:
        con.close()
    if row is None:
        raise HTTPException(status_code=404, detail="node not found")

    key_path, kind, value, edge = row
    out = {
        "node_id": node_id,
        "key_path": key_path,
        "kind": kind,
        "label": _edge_label(edge),
    }
    if kind == "scalar" and value is not None:
        from viva_ecoli_core.paramdb.reader import _decode_scalar

        try:
            out["value"] = _json_safe(_decode_scalar(json.loads(value)))
        except Exception:  # noqa: BLE001
            out["value"] = None
    elif kind == "quantity_unum" and value is not None:
        try:
            out["units"] = json.loads(value).get("unit")
        except Exception:  # noqa: BLE001
            out["units"] = None
    elif kind == "array_ref":
        out["value"] = "⟨array stored in arrays.parquet⟩"
    return out
