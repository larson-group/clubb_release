"""Attach the dashboard bundle and local resource readings to the Dash server."""
from __future__ import annotations

import platform
import secrets

from flask import Response, request
from itsdangerous import BadData, URLSafeTimedSerializer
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

    @app.server.get("/_clubb-outputs")
    def outputs():
        """List installed runs before the lazy Plots tab is loaded."""
        from dash_app.services.profiles import discover_output_directories

        fields = ("path", "label", "case_names", "modified", "catalog_origin")
        return [
            {field: row[field] for field in fields}
            for row in discover_output_directories() if row["available"]
        ], {"Cache-Control": "no-store"}

    # Confirmation is valid only for this server and this exact folder revision.
    confirmations = URLSafeTimedSerializer(secrets.token_bytes(32), salt="output-delete")

    @app.server.post("/_clubb-outputs/delete")
    def delete_output():
        from dash_app.services.output_removal import inspect_output, remove_output

        if (request.headers.get("Origin", request.host_url.rstrip("/")) != request.host_url.rstrip("/")
                or request.headers.get("Sec-Fetch-Site", "same-origin") != "same-origin"):
            return {"error": "Confirm the deletion in this dashboard."}, 403
        body = request.get_json()
        if not isinstance(body, dict) or not isinstance(body.get("path"), str):
            return {"error": "Choose an output folder."}, 400
        try:
            if "confirmation" not in body:
                summary, version = inspect_output(body["path"])
                return {**summary, "confirmation": confirmations.dumps(version)}, {"Cache-Control": "no-store"}
            version = confirmations.loads(str(body["confirmation"]), max_age=120)
            remove_output(body["path"], version)
            return {"deleted": True}
        except BadData:
            return {"error": "Confirmation expired. Open the folder menu again."}, 409
        except ValueError as exc:
            return {"error": str(exc)}, 409
        except OSError:
            return {"error": "Could not access the output folder. Refresh Outputs and check permissions."}, 409

    @app.server.get("/_clubb-machine")
    def machine():
        memory = psutil.virtual_memory()
        return {
            "cpu": f"{platform.processor() or platform.machine()} · {psutil.cpu_count()} logical CPUs",
            "cpu_percent": psutil.cpu_percent(),
            "memory_mib": memory.total // 2**20,
            "available_mib": memory.available // 2**20,
        }, {"Cache-Control": "no-store"}
