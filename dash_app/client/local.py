"""Attach the dashboard bundle and local resource readings to the Dash server."""
from __future__ import annotations

import platform

from flask import Response
import psutil

from dash_app.run_tab.state import MAX_RUN_PROCS

from .bundle import local_assets


def register_client(app) -> None:
    """Use the live Dash callback graph for local work and the shared browser UI."""
    version, script, styles = local_assets()
    app.index_string = app.index_string.replace(
        "{%css%}", '{%css%}\n<link rel="stylesheet" href="/port/client.css?v=' + version + '">'
    ).replace(
        "{%renderer%}",
        f'<script id="_dash-renderer" data-workers="{MAX_RUN_PROCS}" data-local src="/port/client.js?v={version}"></script>',
    )

    @app.server.get("/port/client.js")
    def javascript():
        return Response(script, mimetype="application/javascript")

    @app.server.get("/port/client.css")
    def stylesheet():
        return Response(styles, mimetype="text/css")

    @app.server.get("/_clubb-machine")
    def machine():
        memory = psutil.virtual_memory()
        return {
            "cpu": f"{platform.processor() or platform.machine()} · {psutil.cpu_count()} logical CPUs",
            "cpu_percent": psutil.cpu_percent(),
            "memory_mib": memory.total // 2**20,
            "available_mib": memory.available // 2**20,
        }, {"Cache-Control": "no-store"}
