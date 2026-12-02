"""Content identity of installed model bundles."""

import json
import shutil

import pytest

from shakelab.engineering.shakescenario.model_revision import (
    read_model_revision,
    verify_model_revision,
    snapshot_model_geometry,
)
from shakelab.engineering.shakescenario.shakeclient import _build_parser


def make_bundle(root):
    folder = root / "test"
    folder.mkdir(parents=True)
    files = {
        "exposure": "exposure.json",
        "taxonomy_tree": "taxonomy.json",
        "fragility": "fragility.json",
        "ground_motion": "groundmotion.json",
    }
    (folder / "manifest.json").write_text(
        json.dumps({"schema_version": "1.0.0", "files": files}),
        encoding="utf-8",
    )
    for name in files.values():
        (folder / name).write_text("{}", encoding="utf-8")
    extra = folder / "data"
    extra.mkdir()
    (extra / "table.csv").write_text("A,B\n1,2\n", encoding="utf-8")
    (folder / "geometry.geojson").write_text(
        '{"type":"FeatureCollection","features":[]}', encoding="utf-8",
    )
    return folder


def test_bundle_fingerprint_stable_across_locations(tmp_path):
    folder = make_bundle(tmp_path / "first")
    revision = read_model_revision(folder.parent, "test")
    copied = tmp_path / "second/test"
    shutil.copytree(folder, copied)
    assert read_model_revision(copied.parent, "test") == revision
    assert revision["file_count"] == 7
    assert revision["size_bytes"] > 0
    assert len(revision["fingerprint"]) == 64
    (copied / "data/table.csv").write_text("A,B\n1,3\n", encoding="utf-8")
    with pytest.raises(ValueError, match="changed since submission"):
        verify_model_revision(copied.parent, "test", revision)


def test_geometry_snapshot_is_checked(tmp_path):
    folder = make_bundle(tmp_path)
    revision = read_model_revision(tmp_path, "test")
    target = tmp_path / "snapshot.geojson"
    snapshot_model_geometry(tmp_path, "test", revision, target)
    assert target.read_bytes() == (folder / "geometry.geojson").read_bytes()
    (folder / "geometry.geojson").write_text("{}", encoding="utf-8")
    with pytest.raises(ValueError, match="geometry changed"):
        snapshot_model_geometry(
            tmp_path, "test", revision, tmp_path / "changed.geojson",
        )


def test_symbolic_link_rejected(tmp_path):
    folder = make_bundle(tmp_path)
    (folder / "link").symlink_to(folder / "exposure.json")
    with pytest.raises(ValueError, match="regular files"):
        read_model_revision(tmp_path, "test")


def test_inspect_cli_parser():
    args = _build_parser().parse_args(["models", "inspect", "test"])
    assert args.models_cmd == "inspect"
    assert args.model_id == "test"
