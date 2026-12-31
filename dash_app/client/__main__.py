"""Build the hosted client with python -m dash_app.client [-site /sites/clubb/].

Run npm ci --prefix dash_app/client first. The local Dash launcher does not use
this tool. The generated dist/ directory contains only public browser assets.
"""

import argparse
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile

from .bundle import CLIENT, bundle

ROOT = CLIENT.parents[1]
SOURCES = (
    "dash_app", "doc", "input", "utilities", "tuner", "pyplotgen", "run_scripts",
    "clubb_python_api", "clubb_jax", "compile.py", "src",
)


def site_path(value: str) -> str:
    """Accept an origin-relative directory such as /sites/clubb/ or /."""
    if not re.fullmatch(r"/(?:[A-Za-z0-9_-][A-Za-z0-9_.-]*/)*", value):
        raise argparse.ArgumentTypeError("Use a path with leading and trailing slashes")
    return value


def snapshot(root: Path, destination: Path) -> None:
    """Keep ignored cases, saved work, private documents and installed builds out of discovery."""
    tracked = subprocess.check_output(["git", "ls-files", "-z", "--", *SOURCES], cwd=root)
    for entry in tracked.split(b"\0"):
        if not entry:
            continue
        path = Path(os.fsdecode(entry))
        source = root / path
        if source.resolve() != source:
            raise ValueError(f"Refusing to follow a link in the build inputs: {path}")
        if not source.is_file():
            continue
        target = destination / path
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(source, target)


def build(site: str) -> None:
    """Publish a complete build only after type checking and layout generation succeed."""
    dist = CLIENT / "dist"
    if dist.exists() and not (dist / ".generated").is_file() and any(dist.iterdir()):
        raise ValueError(f"Move the existing, unmanaged {dist} directory before building")
    subprocess.run(["npm", "run", "check"], cwd=CLIENT, check=True)
    with tempfile.TemporaryDirectory(prefix=".build-", dir=CLIENT) as tmp:
        work = Path(tmp)
        output = work / "dist"
        output.mkdir()
        bundle(output / "client.js")

        # Carson's existing persisted Dash keys include this checkout name.
        source = work / "reference"
        snapshot(ROOT, source)
        home = work / "home"
        home.mkdir()
        env = dict(os.environ, HOME=str(home), MPLCONFIGDIR=str(home / "mpl"),
                   PYTHONPATH="", PYTHONDONTWRITEBYTECODE="1", COLUMNS="80")
        subprocess.run([sys.executable, "-m", "dash_app.client.export", str(output), site + "port/"],
                       cwd=source, env=env, check=True)
        # Ship the same profile renderer in both clients. The large, read-only
        # SAM ranges stay with Carson's existing AtmoViewer installation.
        viewer = output / "atmoviewer"
        shutil.copytree(source / "dash_app/atmoviewer/viewer", viewer)
        index = viewer / "index.html"
        index.write_text(index.read_text().replace('<html lang="en">', '<html lang="en" data-hosted>'))
        vendor = viewer / "vendor/h5wasm"
        vendor.mkdir(parents=True, exist_ok=True)
        package = CLIENT / "node_modules/h5wasm"
        for asset in ("hdf5_hl.js", "hdf5_util.js"):
            shutil.copy2(package / "dist/esm" / asset, vendor)
        shutil.copy2(package / "LICENSE.txt", vendor)
        (output / ".generated").touch()
        if dist.exists():
            dist.rename(work / "previous")
        output.rename(dist)
    print(f"Serve {dist} at {site}port/ with the dashboard API at {site}api?studio")


def main() -> None:
    """Read the serving path and build from the current checkout."""
    parser = argparse.ArgumentParser(description=__doc__, add_help=False, allow_abbrev=False)
    parser.add_argument("-h", "-help", action="help", help="Show this help and exit.")
    parser.add_argument("-site", type=site_path, default="/sites/clubb/",
                        help="Same-origin directory containing port/ and api")
    build(parser.parse_args().site)


if __name__ == "__main__":
    main()
