"""Confirmation and deletion for individual, locally discovered run folders."""

import os
from pathlib import Path
import stat

from dash_app.services import profiles
from dash_app.shared.provenance import canonical_hash
from dash_app.shared.runtime import exclusive_file_lock


def inspect_output(raw_path: str):
    """Summarize all the files that would be removed and identify this exact revision."""
    root = Path(profiles.OUTPUT_ROOT).resolve()
    folder = Path(raw_path)
    if (folder.parent != root or folder.name.startswith(".") or folder.is_symlink()
            or folder.resolve(strict=True) != folder):
        raise ValueError("Only direct run folders under output/ can be deleted.")
    record = next((r for r in profiles.discover_output_directories() if r["path"] == raw_path), None)
    if record is None:
        raise ValueError("This run is no longer listed. Refresh Outputs.")
    files = []
    for path in sorted(folder.iterdir()):
        info = path.lstat()
        if not stat.S_ISREG(info.st_mode):
            raise ValueError("This folder contains a subfolder, link or special file. Manage it on disk.")
        files.append((path.name, info.st_ino, info.st_size, info.st_mtime_ns, info.st_ctime_ns))
    info = folder.stat()
    version = canonical_hash([raw_path, info.st_dev, info.st_ino, info.st_ctime_ns, files])
    return {"label": record["label"], "cases": record["case_names"],
            "files": [f[0] for f in files], "bytes": sum(f[2] for f in files)}, version


def remove_output(raw_path: str, version: str) -> None:
    """Exclude new job reservations while rechecking and deleting only the previewed files."""
    from dash_app.shared.actions import _JOB_STORE, _SCM_RESERVED_STATES, _scm_record_output_directory

    with exclusive_file_lock(_JOB_STORE.lock_path):
        for job in _JOB_STORE.list_kind("scm"):
            if (job.get("state") in _SCM_RESERVED_STATES
                    and _scm_record_output_directory(job) in ("", raw_path)):
                raise ValueError("A run is still using this folder. Wait for it to finish.")
        summary, current = inspect_output(raw_path)
        if version != current:
            raise ValueError("The folder changed. Review its contents again before deleting.")
        # Never recurse, even if another process adds a directory after confirmation.
        fd = os.open(raw_path, os.O_RDONLY | os.O_DIRECTORY | os.O_NOFOLLOW)
        try:
            for name in summary["files"]:
                os.unlink(name, dir_fd=fd)
            os.rmdir(raw_path)
        finally:
            os.close(fd)
