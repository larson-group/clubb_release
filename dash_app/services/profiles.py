"""Discover local output directories and assemble Plot case metadata."""

from __future__ import annotations

from pathlib import Path
from typing import Any

from utilities.output_paths import OUTPUT_ROOT
from dash_app.shared.output_discovery import discover_stats_directories
from dash_app.shared.netcdf import file_signature
from dash_app.plot_tab.plot_types.shared import (
    build_case_data,
    normalize_output_directory,
    scan_output_cases,
)

_MAX_OUTPUT_DIRECTORY_SCAN = 1000
_MAX_DISCOVERED_OUTPUT_DIRECTORIES = 150
_EXCLUDED_DISCOVERY_ROOTS = frozenset({"agent_artifacts", "mcp_runs"})


def normalize_output_directories(output_dirs):
    """Normalize and de-duplicate selection state without pruning missing paths."""
    normalized = []
    seen = set()
    for raw_entry in output_dirs or []:
        candidate = str(raw_entry or "").strip()
        if not candidate:
            continue
        path = normalize_output_directory(candidate)
        if path not in seen:
            normalized.append(path)
            seen.add(path)
    return normalized


def scan_case_outputs(output_dirs: list[str] | None = None) -> dict[str, list[str]]:
    """Discover profile-capable output cases with the same cache as Plot."""
    return scan_output_cases(output_dirs)


def _output_label(path: Path, output_root: Path) -> str:
    try:
        relative = path.relative_to(output_root).as_posix()
    except ValueError:
        return str(path)
    return "output" if not relative else f"output/{relative}"


def discover_output_directories(
    root: Path | None = None,
    selected_dirs: list[str] | None = None,
    *,
    recursive: bool = True,
) -> list[dict[str, Any]]:
    """Find output subdirectories that directly contain readable stats files.

    Discovery is intentionally shallow and bounded enough for an interactive
    Dash refresh: it only examines directories beneath ``output/`` and checks
    a file signature only after finding a plausible ``*_stats.nc`` filename.
    """
    output_root = Path(root or OUTPUT_ROOT).expanduser().resolve()
    records = discover_stats_directories(
        [output_root],
        recursive=recursive,
        max_depth=5,
        exclude_dir_names=_EXCLUDED_DISCOVERY_ROOTS,
        max_directories=_MAX_DISCOVERED_OUTPUT_DIRECTORIES,
        max_scanned_directories=_MAX_OUTPUT_DIRECTORY_SCAN,
    )
    known_paths = {str(record["path"]) for record in records}
    for raw_path in selected_dirs or []:
        selected_path = Path(raw_path).expanduser().resolve()
        selected_text = str(selected_path)
        if selected_text in known_paths:
            continue
        direct_records = discover_stats_directories(
            [selected_path],
            recursive=False,
            max_depth=0,
            max_directories=1,
            max_scanned_directories=1,
        )
        if direct_records:
            record = direct_records[0]
        else:
            record = {
                "path": selected_text,
                "key": selected_text,
                "root": selected_text,
                "relative_path": "",
                "case_names": [],
                "cases": {},
                "case_count": 0,
                "case_fingerprints": {},
                "latest_stats_modified_ns": 0,
                "modified": 0.0,
                "available": False,
            }
        records.append(record)
        known_paths.add(selected_text)

    # Preserve the established Plot-picker label contract beneath output/;
    # advanced external folders retain their full path for clarity.
    for record in records:
        path = Path(str(record["path"])).resolve()
        label = _output_label(path, output_root)
        record["relative_path"] = label
        record["label"] = label
        record["catalog_origin"] = "external" if label.startswith("/") else "output"
    records.sort(key=lambda item: (-float(item.get("modified") or 0.0), str(item["label"])))
    newest_available_assigned = False
    for index, record in enumerate(records):
        record["recency_index"] = index
        record["is_newest"] = bool(record.get("available")) and not newest_available_assigned
        newest_available_assigned = newest_available_assigned or bool(record["is_newest"])
    return records


def stats_file_fingerprints(files: list[str] | None) -> list[dict[str, Any]]:
    """Return ordered, JSON-serializable fingerprints for Plot stats files."""
    fingerprints = []
    for path in files or []:
        signature_path, modified_ns, size_bytes = file_signature(path)
        fingerprints.append(
            {
                "path": str(signature_path),
                "mtime_ns": modified_ns,
                "size_bytes": size_bytes,
            }
        )
    return fingerprints


def build_case_metadata(case_name: str, files: list[str], output_dirs: list[str] | None = None) -> dict[str, Any]:
    """Build the canonical case metadata consumed by Plot controls and export."""
    metadata = build_case_data(case_name, files, output_dirs)
    metadata["stats_fingerprints"] = stats_file_fingerprints(files)
    return metadata
