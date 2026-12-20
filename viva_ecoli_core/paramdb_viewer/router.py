"""FastAPI routes for the param-db-viewer plugin.

Mounted at ``/api/plugins/param-db-viewer/*`` by the plugin loader. Routes are
added in later tasks; this module exports the router the plugin registers.
"""
from __future__ import annotations

from fastapi import APIRouter

router = APIRouter()
