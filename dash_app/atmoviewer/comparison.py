"""Read one discovered CLUBB column on its original time and height coordinates."""

from contextlib import closing
import json
from pathlib import Path

import numpy as np

from dash_app.plot_tab.plot_types import shared
from dash_app.services import jobs, profiles
from dash_app.shared.netcdf import file_signature
from dash_app.shared.provenance import sha256_file


def _result_path(folder, case):
    """A browser selection identifies a catalogue entry, never an arbitrary file."""
    if isinstance(folder, str) and isinstance(case, str):
        root = Path(profiles.OUTPUT_ROOT).resolve()
        for entry in profiles.discover_output_directories():
            if entry["path"] != folder or case not in entry["cases"]:
                continue
            path = Path(entry["cases"][case])
            if (path.parent == Path(folder) and path.is_relative_to(root)
                    and path.resolve(strict=True) == path and path.is_file()):
                return str(path)
    raise ValueError("Choose a completed case under output/ and refresh Outputs.")


def _job_evidence(path, case):
    """Tie this file to a retained case manifest and its completed batch, if possible."""
    root = jobs.ARTIFACT_ROOT
    if root.is_symlink():
        return None
    digest = None
    for manifest in root.glob("*/manifest.json"):
        try:
            if manifest.resolve() != manifest:
                continue
            job = json.loads(manifest.read_text())
            if (job.get("case") != case or job.get("output_directory") != str(path.parent)
                    or job["inputs"]["case_setup"]["case"] != case):
                continue
            batch_id = job["batch_job_id"]
            summary = root / batch_id / "execution_result.json"
            if summary.parent.parent != root or summary.resolve() != summary:
                continue
            batch = json.loads(summary.read_text())
            if (batch["job_id"] != batch_id or batch["returncode"] != 0
                    or batch["output_directory"] != str(path.parent)):
                continue
            for item in batch["output_checksums"]:
                if item["path"] == path.name and item["bytes"] == path.stat().st_size:
                    digest = digest or sha256_file(path)
                    if digest and item["sha256"] == digest:
                        return {"case": case, "job": manifest.parent.name, "sha256": digest,
                                "setup": job["inputs"]["case_setup"]["sha256"]}
        except (OSError, AttributeError, ValueError, TypeError, KeyError):
            # Retention can remove either document between discovery and use.
            continue
    return None


# Only these native CLUBB diagnostics can supply a profile to the viewer.
_PROFILE_NAMES = frozenset("""
    wp2 wp3 wp4 Skw_zt wm_zt wm rtm thlm rcm cloud_frac rtp2 thlp2 rcp2 rtp3 thlp3
    wprtp wpthlp wprcp rtpthlp rtprcp thlprcp wp2rtp wp2thlp wp2rcp wprtp2 wpthlp2 wprtpthlp
""".split())


def read_profile(folder, case, column, field="wp2", version=None):
    """Read the clock and inventory once, then individual plots from that file revision."""
    if field is not None and (not isinstance(field, str) or field not in _PROFILE_NAMES):
        raise ValueError("Unknown CLUBB profile.")
    path = _result_path(folder, case)
    stamp = file_signature(path)
    revision = f"{stamp[1]}-{stamp[2]}"
    if version is not None and version != revision:
        raise ValueError("The result changed. Select the output again.")
    with closing(shared.DatasetInfo(path)) as source:
        available = {name: info for name, info in source.var_info.items()
                     if name in _PROFILE_NAMES and info["z_dim"] and info["t_dim"]
                     and not info["subcol_dim"]}
        if not available or (field is not None and field not in available):
            raise ValueError("No matching profile in this result. Check the saved statistics in Run.")
        time_unit = (source.time_units or "").lower().split()
        if (source.time_values is None or not time_unit or time_unit[0] not in {
                "s", "sec", "secs", "second", "seconds", "min", "mins", "minute", "minutes",
                "h", "hr", "hrs", "hour", "hours"}):
            raise ValueError("The output needs explicit timestamps in seconds, minutes or hours.")
        columns = source.columns_len
        if column is None:
            if columns > 1:
                return {"columns": columns}
            column = 0
        if type(column) is not int or not 0 <= column < columns:
            raise ValueError("Choose a valid output column.")
        bounds = None
        if source.time_interval_semantics == "(start, end]":
            bounds = shared.time_bounds_seconds(source)
            if bounds is None or not np.isfinite(bounds).all():
                raise ValueError("The saved statistics windows are invalid.")
            bounds = bounds.tolist()
        initial = source.model_time_initial
        if initial is not None and not np.isfinite(initial):
            raise ValueError("The model start time is invalid.")
        runtype = str(getattr(source.ds, "runtype", "")).strip()

        if field is None:
            variables = {name: {"units": info["units"]} for name, info in available.items()}
            times = shared.time_values_seconds(source)
            if times is None or not np.isfinite(times).all():
                raise ValueError("Expected finite model times.")
        else:
            if source.time_len * len(source.ds.dimensions[available[field]["z_dim"]]) > 1_500_000:
                raise ValueError("Choose a shorter result or a longer statistics interval.")
            var = source.ds.variables[field]
            missing = [getattr(var, key, None) for key in ("missing_value", "_FillValue")]

    # Checking a retained run's checksum can read hundreds of MB. Do it once,
    # before the user accepts the selection, never on each added plot.
    evidence = _job_evidence(Path(path), case) if version is None else None
    if file_signature(path) != stamp:
        raise ValueError("The result changed. Select the output again.")
    result = dict(columns=columns, initial=initial, bounds=bounds, runtype=runtype,
                  evidence=evidence, version=revision)
    if field is None:
        return dict(result, variables=variables, times=times.tolist())
    data = shared.extract_time_height_for_path(path, field, col_index=column)
    if data is None:
        raise ValueError("The result changed. Refresh Outputs.")
    times, heights, values, units, _, z_units = data
    if (z_units.strip().lower() not in {"m", "meter", "meters"}
            or not np.isfinite(heights).all() or not np.isfinite(times).all()):
        raise ValueError("Expected finite model times and heights in meters.")
    valid = np.isfinite(values)
    # Some CLUBB writers declare zero as the fill value. Calm levels are valid.
    for marker in missing:
        if marker is not None:
            markers = np.asarray(marker).ravel()
            valid &= ~np.isin(values, markers[markers != 0])
    if file_signature(path) != stamp:
        raise ValueError("The result changed. Select the output again.")
    return dict(result, field=field, times=times.tolist(), z=heights.tolist(),
                units=units, v=np.where(valid, values, None).tolist())
