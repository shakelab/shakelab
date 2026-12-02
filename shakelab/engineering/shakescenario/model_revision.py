"""Content identity of installed ShakeScenario model bundles.

The identity covers local regular files, not resources outside the
bundle, installed code, or transient runtime state. Local writers must
not modify a bundle while it is being used.
"""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
import shutil
import stat
from typing import Any

from .models import resolve_model_dir, model_paths


def file_sha256(path: Path) -> str:
    """Hash a regular file without reading its entire content into RAM."""
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def read_model_revision(root: Path, model_id: str) -> dict[str, Any]:
    """Return a path-independent identity for all files in a model bundle.

    Reject symlinks and special files. Paths and file digests are sorted
    and encoded canonically; permissions and timestamps are not identity.
    """
    folder = resolve_model_dir(root, model_id)
    if (root.expanduser().resolve() / model_id).is_symlink():
        raise ValueError("Model bundle cannot be a symbolic link.")
    model_paths(root, model_id)
    files = []
    geometry = None
    size_bytes = 0

    def visit(directory: Path) -> None:
        nonlocal geometry, size_bytes
        for path in sorted(directory.iterdir()):
            info = path.lstat()
            if stat.S_ISDIR(info.st_mode):
                visit(path)
            elif stat.S_ISREG(info.st_mode):
                relative = path.relative_to(folder).as_posix()
                digest = file_sha256(path)
                after = path.lstat()
                if (
                    info.st_size != after.st_size
                    or info.st_mtime_ns != after.st_mtime_ns
                    or info.st_ino != after.st_ino
                    or not stat.S_ISREG(after.st_mode)
                ):
                    raise ValueError("Model file changed while hashing.")
                files.append([relative, digest])
                size_bytes += info.st_size
                if relative == "geometry.geojson":
                    geometry = digest
            else:
                raise ValueError(
                    "Model bundles must contain only regular files "
                    "and directories."
                )

    visit(folder)
    encoded = json.dumps(
        sorted(files), ensure_ascii=True, separators=(",", ":"),
    ).encode("utf-8")
    return {
        "model_id": model_id,
        "algorithm": "sha256-bundle-v1",
        "fingerprint": hashlib.sha256(encoded).hexdigest(),
        "scope": "local_bundle_files",
        "file_count": len(files),
        "size_bytes": size_bytes,
        "geometry_sha256": geometry,
    }


def verify_model_revision(
    root: Path, model_id: str, expected: dict[str, Any],
) -> None:
    """Reject model changes rather than silently computing a new revision."""
    if read_model_revision(root, model_id) != expected:
        raise ValueError(
            f"Model {model_id!r} changed since submission. "
            "Submit a new scenario against the intended revision."
        )


def snapshot_model_geometry(
    root: Path, model_id: str, revision: dict[str, Any], target: Path,
) -> None:
    """Copy the optional geometry and check it against the recorded hash."""
    expected = revision["geometry_sha256"]
    if expected is None:
        return
    source = resolve_model_dir(root, model_id) / "geometry.geojson"
    if source.is_symlink() or not source.is_file():
        raise ValueError("Model geometry is unavailable.")
    shutil.copyfile(source, target)
    if file_sha256(target) != expected:
        raise ValueError("Model geometry changed during submission.")
    target.chmod(0o444)
