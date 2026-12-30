"""Build and cache the same browser entry point for both dashboard launchers."""
import hashlib
from pathlib import Path
import shutil
import subprocess
import tempfile

from dash_app.shared.runtime import exclusive_file_lock

CLIENT = Path(__file__).resolve().parent
STYLES = ("hosted.css", "sidebar.css", "warnings.css", "experiments.css")


def bundle(destination: Path) -> None:
    """Bundle the browser code using the project's pinned esbuild."""
    subprocess.run(["npm", "run", "bundle", "--", f"--outfile={destination}"],
                   cwd=CLIENT, check=True)


def _digest(paths) -> str:
    digest = hashlib.sha256()
    for path in paths:
        digest.update(path.name.encode())
        digest.update(path.read_bytes())
    return digest.hexdigest()


def local_assets() -> tuple[str, bytes, str]:
    """Rebuild only on changes. A cached launch never needs npm or the network."""
    cache = CLIENT / ".local"
    target = cache / "client.js"
    stamp = cache / "version"
    with exclusive_file_lock(cache / "build.lock"):
        packages = [CLIENT / name for name in ("package.json", "package-lock.json")]
        source = _digest([Path(__file__), *packages, *sorted((CLIENT / "src").glob("*.ts"))])
        if not (target.is_file() and stamp.is_file() and stamp.read_text() == source):
            if not shutil.which("npm"):
                raise SystemExit("Install Node.js with npm to build the CLUBB dashboard, then launch again.")
            modules = CLIENT / "node_modules"
            installed = modules / ".clubb-packages"
            lock = _digest(packages)
            if not (installed.is_file() and installed.read_text() == lock
                    and (modules / ".bin" / "esbuild").is_file()):
                subprocess.run(["npm", "ci", "--no-audit", "--no-fund"], cwd=CLIENT, check=True)
                installed.write_text(lock)
            with tempfile.TemporaryDirectory(dir=cache) as work:
                built = Path(work) / target.name
                bundle(built)
                built.replace(target)
                stamp.write_text(source)
        css = "\n".join((CLIENT / "src" / name).read_text(encoding="utf-8") for name in STYLES)
        version = hashlib.sha256((source + css).encode()).hexdigest()[:20]
        return version, target.read_bytes(), css


if __name__ == "__main__":
    # Fail here on missing dependencies before the launcher starts supervising Dash.
    local_assets()
