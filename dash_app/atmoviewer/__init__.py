"""Expose locally installed SAM snapshots through the existing AtmoViewer catalogue."""

from __future__ import annotations

import base64
import json
from dataclasses import dataclass
from pathlib import Path
import re
import stat

from flask import Blueprint, abort, jsonify, request, send_file, send_from_directory

from input.scripts.confirm_les_data import benchmark_roots


# SAM labels its horizontal axes as degrees. Use the run's grid spacing (m)
# and model step (s), not an approximate conversion or the output interval.
_RECENT = "JULY_2017_3D_RECREATIONS"


@dataclass(frozen=True)
class Case:
    key: str
    label: str
    folder: str
    dx: float
    dt: float
    start: int


CASES = (
    Case("arm", "ARM", f"{_RECENT}/arm_3d/OUT_3D", 66.7, 1, 34200),
    Case("bomex", "BOMEX", f"{_RECENT}/bomex_3d/OUT_3D", 100, 1, 10860),
    Case("dycoms-rf01", "DYCOMS RF01", f"{_RECENT}/dycoms_rf01_3d/OUT_3D", 35, .5, 21600),
    Case("dycoms-rf02", "DYCOMS RF02", "DYCOMS_RF02_128x128x96_dr_sed/3D_output", 50, .5, 39600),
    Case("lba", "LBA", f"{_RECENT}/lba_3d/OUT_3D", 1000, 6, 3000),
    Case("lba-r1663", "LBA · r1663", "LBA_r1663_128x128x128_1km_Morrison/3D_output", 1000, 6, 3300),
    Case("rico", "RICO", "RICO_256x256x100_drizzle/3D_output", 100, 1, 255600),
    Case("wangara", "Wangara", f"{_RECENT}/wangara_3d/OUT_3D", 100, 1, 14460),
)
_SNAPSHOT = re.compile(r"(.+)_(\d{10})_micro\.nc")
_VIEWER = Path(__file__).parent / "viewer"
_H5 = _VIEWER.parents[1] / "client" / "node_modules" / "h5wasm"


def _grid_prefix(path: Path, size: int) -> bytes:
    """Read the shared classic NetCDF header and coordinates, excluding pressure and time."""
    import netCDF4

    with netCDF4.Dataset(path) as nc:
        fields = [v for v in nc.variables.values() if v.dimensions == ("time", "z", "y", "x")]
        if (nc.data_model != "NETCDF3_CLASSIC" or len(nc.dimensions["time"]) != 1
                or not fields or fields[0].name != "W" or any(v.dtype != "f4" for v in fields)
                or not nc.dimensions["time"].isunlimited() or nc["time"].units.strip() != "days"
                or nc["p"].dimensions != ("z",) or nc["p"].dtype != "f4" or nc["time"].dtype != "f4"):
            raise ValueError("Unsupported SAM snapshot")
        # A SAM snapshot ends in p(z), time, then the contiguous Float32 volumes.
        length = size - 4 * (len(nc.dimensions["z"]) + 1 + len(fields) * fields[0].size)
    if not 32 < length < 65536:
        raise ValueError("Unexpected SAM record size")
    with path.open("rb") as stream:
        return stream.read(length)


def _sidecar(root: Path, key: str, stem: str) -> dict:
    """Expose only the relevant public metadata from an optional collection sidecar."""
    path = root / "atmoviewer.json"
    try:
        if not path.exists():
            return {}
        if path.is_symlink() or not path.is_file() or path.stat().st_size > 1_000_000:
            raise ValueError
        catalog = json.loads(path.read_text(encoding="utf-8"))
        if catalog["schema_version"] != 1:
            raise ValueError
        candidates = [row for row in catalog["datasets"]
                      if row["viewer_id"] == key and row["sam_stem"] == stem]
        if not candidates:
            return {}
        row, = candidates
        fields = ("dataset_id", "viewer_id", "sam_stem", "label", "grid_xyz")
        candidate = {field: row[field] for field in fields}
        for section, keys in (
            ("clock", ("basis", "seconds_per_step", "step_zero_elapsed_s")),
            ("clubb", ("runtype", "suggested_preset", "reference_time_initial_s", "reason")),
        ):
            candidate[section] = {k: row[section][k] for k in keys}
        json.dumps(candidate, allow_nan=False)
        return {"sidecar": candidate}
    except (OSError, TypeError, ValueError, KeyError):
        return {"sidecar": None}


@dataclass
class Run:
    case: Case
    files: dict[int, Path]
    prefix: bytes
    size: int

    def catalogue_entry(self) -> dict:
        """Use the same step numbers, opening frames and range reader as Carson."""
        steps = sorted(self.files)
        first = self.files[steps[0]]
        stem = first.name.rsplit("_", 2)[0]
        root = first.parents[len(Path(self.case.folder).parts)]
        return dict(id=self.case.key, label=self.case.label, stem=stem,
                    **_sidecar(root, self.case.key, stem),
                    steps=steps, start=min(range(len(steps)), key=lambda i: abs(steps[i] - self.case.start)),
                    dx=self.case.dx, dt=self.case.dt, size=self.size,
                    prefix=base64.b64encode(self.prefix).decode("ascii"))


def _find_run(case: Case) -> Run | None:
    """Pick one installed series without mixing copies or opening every volume."""
    for root in benchmark_roots():
        try:
            directory = root.resolve() / "sam_benchmark_runs" / case.folder
            if not directory.is_dir() or directory.resolve() != directory:
                continue
            groups = {}
            for path in directory.glob("*_micro.nc"):
                match = _SNAPSHOT.fullmatch(path.name)
                if not match:
                    continue
                try:
                    info = path.stat(follow_symlinks=False)
                except OSError:
                    continue
                if stat.S_ISREG(info.st_mode) and info.st_size:
                    stem, step = match.groups()
                    groups.setdefault((stem, info.st_size), {})[int(step)] = path
        except (OSError, RuntimeError):
            continue
        for (_, size), files in sorted(groups.items(), key=lambda item: len(item[1]), reverse=True):
            try:
                prefix = _grid_prefix(files[min(files)], size)
            except (OSError, RuntimeError, ValueError, KeyError, IndexError, AttributeError):
                # Incomplete installations and 2D benchmarks are not usable scenes.
                continue
            return Run(case, files, prefix, size)
    return None


def register_atmoviewer(app) -> None:
    """Register read-only routes on the local Dash server. Scan on first tab visit."""
    viewer = Blueprint("atmoviewer", __name__, url_prefix="/atmoviewer")
    runs: dict[str, Run] = {}

    @viewer.get("/")
    @viewer.get("/<asset>")
    def application(asset="index.html"):
        return send_from_directory(_VIEWER, asset)

    @viewer.get("/vendor/h5wasm/<asset>")
    def hdf5_reader(asset):
        if asset == "LICENSE.txt":
            return send_from_directory(_H5, asset)
        if asset not in ("hdf5_hl.js", "hdf5_util.js"):
            abort(404)
        return send_from_directory(_H5 / "dist" / "esm", asset)

    @viewer.post("/comparison")
    def comparison():
        from .comparison import read_profile

        payload = request.get_json()
        if not isinstance(payload, dict):
            abort(400)
        try:
            result = read_profile(payload.get("path"), payload.get("case"), payload.get("column"),
                                  payload.get("field", "wp2"), payload.get("version"))
        except ValueError as error:
            return jsonify(error=str(error)), 400
        except (OSError, RuntimeError, KeyError, IndexError, TypeError):
            return jsonify(error="Could not read this result. Refresh Outputs and try again."), 400
        return jsonify(result), {"Cache-Control": "no-store"}

    @viewer.get("/examples.json")
    def catalogue():
        nonlocal runs
        runs = {case.key: run for case in CASES if (run := _find_run(case))}
        return jsonify([run.catalogue_entry() for run in runs.values()]), {"Cache-Control": "no-store"}

    @viewer.get("/runs/<key>/<int:step>.nc")
    def snapshot(key, step):
        run = runs.get(key)
        if run is None or step not in run.files:
            abort(404)
        # Require one bounded byte range. No request supplies a filesystem path.
        span = request.range
        if not span or span.units != "bytes" or len(span.ranges) != 1:
            abort(416)
        start, end = span.ranges[0]
        if start < 0 or end is None or end > run.size:
            abort(416)
        path = run.files[step]
        try:
            if path.resolve(strict=True) != path or path.stat().st_size != run.size:
                abort(404)
            # Check the invariant prefix on demand before using the first file's offsets.
            with path.open("rb") as stream:
                if stream.read(len(run.prefix)) != run.prefix:
                    abort(409)
            response = send_file(path, mimetype="application/octet-stream", conditional=True)
            if response.status_code != 206:
                response.close()
                abort(416)
            return response
        except OSError:
            abort(404)

    app.server.register_blueprint(viewer)
