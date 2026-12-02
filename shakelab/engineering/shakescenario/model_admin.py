"""Bounded model import and reversible archive administration.

This is an administrator-only interface for trusted model authors.
Imported bundles are not a sandbox for arbitrary third-party models.
"""

from __future__ import annotations

import hmac
import json
import os
from pathlib import Path
import stat
import zipfile

from .models import (
    _validate_model_id, describe_model, load_model, model_paths,
)
from .model_revision import read_model_revision
from .product_upload import CHUNK_SIZE, MAX_UNPACKED_BYTES

TOKEN_ENV = "SHAKESCENARIO_MODEL_ADMIN_TOKEN"
MAX_MODEL_ENTRIES = 4096


def administration_enabled() -> bool:
    """Require an explicitly configured, nontrivial shared secret."""
    return 32 <= len(os.environ.get(TOKEN_ENV, "")) <= 1024


def authorized(token: object) -> bool:
    """Compare credentials without including secrets in diagnostics."""
    if not administration_enabled() or not isinstance(token, str):
        return False
    if len(token) > 1024:
        return False
    try:
        return hmac.compare_digest(
            token.encode("utf-8"), os.environ[TOKEN_ENV].encode("utf-8"),
        )
    except UnicodeError:
        return False


def extract_model_zip(archive: Path, destination: Path) -> None:
    """Extract a flat or single-rooted bundle with nested directories."""
    destination.mkdir()
    with zipfile.ZipFile(archive) as source:
        entries = source.infolist()
        if not entries or len(entries) > MAX_MODEL_ENTRIES:
            raise ValueError("Invalid model ZIP entry count.")
        members = []
        seen = set()
        total = 0
        for entry in entries:
            raw = entry.orig_filename
            name = raw[:-1] if entry.is_dir() else raw
            parts = name.split("/")
            mode = stat.S_IFMT(entry.external_attr >> 16)
            if (
                not name or len(parts) > 24 or len(name) > 1024
                or any(not part or part in (".", "..") or
                       part.endswith((" ", ".")) or ":" in part
                       for part in parts)
                or "\\" in name or any(ord(c) < 32 for c in name)
                or entry.flag_bits & 1
                or mode not in (0, stat.S_IFDIR if entry.is_dir()
                                else stat.S_IFREG)
            ):
                raise ValueError("Unsafe model ZIP entry.")
            folded = name.casefold()
            if folded in seen:
                raise ValueError("Duplicate model ZIP entry.")
            seen.add(folded)
            if not entry.is_dir():
                total += entry.file_size
                if total > MAX_UNPACKED_BYTES:
                    raise ValueError("Model ZIP exceeds expanded size limit.")
                if (entry.file_size > 1024 * 1024 and
                        entry.file_size > 200 * max(1, entry.compress_size)):
                    raise ValueError("Excessive ZIP compression ratio.")
            members.append((entry, parts))

        manifests = [
            parts for entry, parts in members if not entry.is_dir()
            and parts[-1] == "manifest.json" and len(parts) <= 2
        ]
        if len(manifests) != 1:
            raise ValueError("Expected one root model manifest.json.")
        prefix = manifests[0][:-1]
        paths = {}
        for entry, parts in members:
            if parts[:len(prefix)] != prefix:
                raise ValueError("ZIP contains files outside model root.")
            parts = parts[len(prefix):]
            if not parts:
                if entry.is_dir():
                    continue
                raise ValueError("Invalid root entry.")
            for i in range(1, len(parts) + 1):
                key = "/".join(parts[:i])
                folded = key.casefold()
                is_dir = i < len(parts) or entry.is_dir()
                previous = paths.get(folded)
                if previous is not None and previous != (key, is_dir):
                    raise ValueError("Conflicting ZIP paths.")
                paths[folded] = (key, is_dir)
            target = destination.joinpath(*parts)
            if entry.is_dir():
                target.mkdir(parents=True, exist_ok=True)
                continue
            target.parent.mkdir(parents=True, exist_ok=True)
            with source.open(entry) as reader, target.open("xb") as writer:
                size = 0
                while True:
                    block = reader.read(CHUNK_SIZE)
                    if not block:
                        break
                    size += len(block)
                    if size > entry.file_size:
                        raise ValueError("ZIP member size mismatch.")
                    writer.write(block)
                if size != entry.file_size:
                    raise ValueError("ZIP member size mismatch.")


def validate_import(root: Path, model_id: str) -> dict:
    """Load scientific components and inspect a self-contained GMPE bundle."""
    paths = model_paths(root, model_id)
    data = json.loads(paths["ground_motion_path"].read_text(encoding="utf-8"))
    providers = data.get("providers") if isinstance(data, dict) else None
    if not isinstance(providers, list) or not providers:
        raise ValueError("Missing ground-motion providers.")
    for provider in providers:
        if not isinstance(provider, dict) or provider.get("provider") != "gmpe":
            raise ValueError(
                "ZIP import currently supports GMPE-only models; "
                "file-backed providers require manual installation."
            )
    # Use the actual model loader and GMPE constructor. This checks
    # components and assignments, not every event or site context.
    load_model(root, model_id)
    describe_model(root, model_id)
    revision = read_model_revision(root, model_id)
    if revision["geometry_sha256"] is not None:
        geometry = json.loads(
            (root / model_id / "geometry.geojson").read_text(
                encoding="utf-8",
            )
        )
        if (not isinstance(geometry, dict) or
                geometry.get("type") != "FeatureCollection" or
                not isinstance(geometry.get("features"), list)):
            raise ValueError("Invalid model geometry FeatureCollection.")
    return revision


def archive_marker(root: Path, model_id: str) -> Path:
    """Resolve the separate archive registry entry."""
    _validate_model_id(model_id)
    return root / ".archived" / model_id


def is_archived(root: Path, model_id: str) -> bool:
    return archive_marker(root, model_id).exists()


def set_archived(root: Path, model_id: str, archived: bool) -> None:
    """Update availability without changing the model bundle itself."""
    model_paths(root, model_id)
    marker = archive_marker(root, model_id)
    if archived:
        marker.parent.mkdir(exist_ok=True)
        marker.touch(exist_ok=True)
    else:
        marker.unlink(missing_ok=True)
