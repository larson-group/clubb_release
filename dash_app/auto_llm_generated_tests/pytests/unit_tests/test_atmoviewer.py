"""Check local AtmoViewer discovery and read-only snapshot access without a benchmark mount."""

import base64
import json
from types import SimpleNamespace

from flask import Flask
from netCDF4 import Dataset
import pytest

from dash_app.atmoviewer import register_atmoviewer
from dash_app.services import jobs, profiles
from dash_app.shared.provenance import sha256_file
from input.scripts import confirm_les_data as benchmarks


@pytest.fixture
def library(tmp_path, monkeypatch):
    """Use a linked input collection and a second search location like a real checkout."""
    root, shared = tmp_path / "local", tmp_path / "shared"
    link = tmp_path / "input"
    root.mkdir()
    link.symlink_to(root, target_is_directory=True)
    monkeypatch.setattr(benchmarks, "INPUT_ROOT", link)
    monkeypatch.setattr(benchmarks, "SHARED_ROOTS", (shared,))
    server = Flask(__name__)
    register_atmoviewer(SimpleNamespace(server=server))
    return server.test_client(), root / "sam_benchmark_runs", shared / "sam_benchmark_runs"


def snapshot(root, step, *, case="bomex", height=5):
    """Write one SAM-style classic record, with pressure immediately before the time."""
    folder = root / "JULY_2017_3D_RECREATIONS" / f"{case}_3d" / "OUT_3D"
    folder.mkdir(parents=True, exist_ok=True)
    path = folder / f"{case}_{step:010d}_micro.nc"
    with Dataset(path, "w", format="NETCDF3_CLASSIC") as nc:
        for name in "xyz":
            nc.createDimension(name, 2)
            axis = nc.createVariable(name, "f4", (name,))
            axis.units = "m"
            axis[:] = [height, height + 10] if name == "z" else [0, 100]
        nc.createDimension("time", None)
        time = nc.createVariable("time", "f4", ("time",))
        time.units = "days"
        nc.createVariable("p", "f4", ("z",))[:] = [1000, 999]
        w = nc.createVariable("W", "f4", ("time", "z", "y", "x"))
        time[0] = step / 86400
        w[0] = step
    return path


def test_missing_or_unusable_data_still_serves_the_file_picker(library):
    client, root, shared = library
    assert client.get("/atmoviewer/").status_code == 200
    assert client.get("/atmoviewer/examples.json").get_json() == []
    assert not shared.exists()
    path = snapshot(root, 60)
    path.write_bytes(b"incomplete")
    path.with_name("other_0000000120_micro.nc").symlink_to(snapshot(shared, 120, case="unlisted"))
    assert client.get("/atmoviewer/examples.json").get_json() == []


def test_catalogue_uses_one_root_per_case_and_reads_only_requested_bytes(library):
    client, root, shared = library
    snapshot(shared, 600)
    snapshot(shared, 21600, case="dycoms_rf01")
    path = snapshot(root, 10860)
    snapshot(root, 60)
    url = "/atmoviewer/runs/bomex/10860.nc"
    headers = {"Range": "bytes=24-79"}
    assert client.get(url, headers=headers).status_code == 404
    listing = client.get("/atmoviewer/examples.json")
    bomex, dycoms = listing.get_json()
    assert "no-store" in listing.cache_control
    assert bomex["steps"] == [60, 10860] and bomex["start"] == 1
    assert dycoms["id"] == "dycoms-rf01" and dycoms["dt"] == .5
    raw = path.read_bytes()
    assert base64.b64decode(bomex["prefix"]) == raw[:-44]  # p(2), time, W(2,2,2)
    with client.get(url, headers=headers) as response:
        assert response.status_code == 206
        assert response.headers["Content-Range"] == f"bytes 24-79/{len(raw)}"
        assert response.data == raw[24:80]
    assert client.get("/atmoviewer/runs/bomex/600.nc", headers=headers).status_code == 404
    for span in ("", "bytes=0-", "bytes=-5", "bytes=0-1,3-5", "bytes=0-9999999"):
        assert client.get(url, headers={"Range": span}).status_code == 416


def test_reject_changed_grid_or_replaced_file(library):
    client, root, shared = library
    snapshot(root, 60)
    path = snapshot(root, 120, height=25)
    client.get("/atmoviewer/examples.json")
    url = "/atmoviewer/runs/bomex/120.nc"
    headers = {"Range": "bytes=0-3"}
    assert client.get(url, headers=headers).status_code == 409
    path.unlink()
    path.symlink_to(snapshot(shared, 120))
    assert client.get(url, headers=headers).status_code == 404


def test_collection_sidecar(library):
    """Accept only this series and keep local paths out of the browser."""
    client, root, _ = library
    snapshot(root, 60)
    row = dict(dataset_id="sam-test", viewer_id="bomex", sam_stem="bomex", label="BOMEX",
               grid_xyz=[2, 2, 2], observed_sources={"local": str(root)},
               clock=dict(basis="sam_model_step", seconds_per_step=1, step_zero_elapsed_s=0),
               clubb=dict(runtype="bomex", suggested_preset="bomex", reference_time_initial_s=0,
                          reason="Test"))
    path = root / "atmoviewer.json"
    path.write_text(json.dumps(dict(schema_version=1, datasets=[row])))
    result = client.get("/atmoviewer/examples.json").get_json()[0]["sidecar"]
    assert result["dataset_id"] == "sam-test"
    assert "observed_sources" not in result
    path.write_text("broken")
    assert client.get("/atmoviewer/examples.json").get_json()[0]["sidecar"] is None


@pytest.fixture
def result(library, tmp_path, monkeypatch):
    """Write a two-column run with irregular levels, a gap and a delayed first sample."""
    client, _, _ = library
    root = tmp_path / "output"
    monkeypatch.setattr(profiles, "OUTPUT_ROOT", root)
    monkeypatch.setattr(jobs, "ARTIFACT_ROOT", root / "agent_artifacts")
    folder = root / "control"
    folder.mkdir(parents=True)
    path = folder / "bomex_stats.nc"
    with Dataset(path, "w") as nc:
        nc.model_time_initial = 3600
        for dim, size in (("time", 3), ("zm", 3), ("col", 2), ("nv", 2)):
            nc.createDimension(dim, size)
        time = nc.createVariable("time", "f8", ("time",))
        time.units, time.bounds = "minutes", "time_bnds"
        time[:] = [62, 63, 65]
        bounds = nc.createVariable("time_bnds", "f8", ("time", "nv"))
        bounds.interval_semantics = "(start, end]"
        bounds[:] = [[61, 62], [62, 63], [64, 65]]
        z = nc.createVariable("zm", "f8", ("zm",))
        z.units = "m"
        z[:] = [0, 40, 135]
        field = nc.createVariable("wp2", "f8", ("time", "zm", "col"), fill_value=0.)
        field.units, field.missing_value = "m^2/s^2", -999.
        field[:, :, 0] = 3.
        field[:, :, 1] = [[0, -999, 1], [1, 2, 3], [2, 3, 4]]

    def request(**selection):
        return client.post("/atmoviewer/comparison",
                           json={"path": str(folder), "case": "bomex", **selection})

    return request, path


def test_single_column_comparison(result):
    """Never implicitly average columns, discard zeros or rebase time."""
    request, _ = result
    assert request().get_json() == {"columns": 2}
    data = request(column=1).get_json()
    assert data["times"] == [3720, 3780, 3900]
    assert data["bounds"] == [[3660, 3720], [3720, 3780], [3840, 3900]]
    assert data["initial"] == 3600
    assert data["z"] == [0, 40, 135]
    assert data["v"][0] == [0, None, 1]
    assert data["evidence"] is None
    assert request(column=0).get_json()["v"][0] == [3, 3, 3]


def test_comparison_requires_discovered_case(result):
    """Reject unlisted paths, ambiguous column numbers and unknown time units."""
    request, path = result
    for choice in (dict(path="/tmp"), dict(case="../bomex"), dict(column=2), dict(column=True)):
        assert request(**choice).status_code == 400
    with Dataset(path, "a") as nc:
        nc["time"].units = "ticks"
    assert request(column=0).status_code == 400


def test_comparison_checks_job_file_identity(result):
    """A retained manifest counts only while its case and completed file agree."""
    request, path = result
    store = jobs.ArtifactStore()
    folder = str(path.parent)
    store.create_manifest("case1", dict(case="bomex", output_directory=folder, batch_job_id="batch",
                                        inputs=dict(case_setup=dict(case="bomex", sha256="setup"))))
    store.create_manifest("batch", {})
    checks = [dict(path=path.name, bytes=path.stat().st_size, sha256=sha256_file(path))]
    store.write_summary("batch", "execution_result.json", dict(
        job_id="batch", returncode=0, output_directory=folder, output_checksums=checks))
    assert request(column=1).get_json()["evidence"]["job"] == "case1"
    with Dataset(path, "a") as nc:
        nc["wp2"][0, 0, 1] = 2.
    assert request(column=1).get_json()["evidence"] is None


def test_comparison_inventory_and_staggered_fields(result):
    """Read only the requested variable, keeping the agreed column, clock and native grid."""
    request, path = result
    with Dataset(path, "a") as nc:
        nc.createDimension("zt", 2)
        z = nc.createVariable("zt", "f8", ("zt",))
        z.units = "m"
        z[:] = [20, 100]
        third = nc.createVariable("wp3", "f8", ("time", "zt", "col"), fill_value=-123.)
        third.units = "m^3/s^3"
        third[:, :, 0] = 10
        third[:, :, 1] = [[-1, 0], [3, -123], [5, 7]]
        nc.createVariable("unrelated", "f8", ("time", "zt"))
    inventory = request(field=None, column=1).get_json()
    assert set(inventory["variables"]) == {"wp2", "wp3"}
    assert "v" not in inventory
    selection = dict(field="wp3", column=1, version=inventory["version"])
    data = request(**selection).get_json()
    assert data["times"] == inventory["times"]
    assert data["bounds"] == inventory["bounds"]
    assert data["z"] == [20, 100]
    assert data["v"] == [[-1, 0], [3, None], [5, 7]]
    for name in ("unrelated", "wprtp", "../wp3", ["wp3"]):
        assert request(field=name, column=0).status_code == 400
    with Dataset(path, "a") as nc:
        nc["wp3"][0, 0, 1] = -7.
    assert request(**selection).status_code == 400
