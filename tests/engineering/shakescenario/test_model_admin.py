"""Model administration archive and extraction safeguards."""

import json
import stat
import zipfile

import pytest

from shakelab.engineering.shakescenario import model_admin
from shakelab.engineering.shakescenario.models import list_models
from shakelab.engineering.shakescenario.shakeclient import (
    ShakeScenarioClient, _build_parser,
)
from tests.engineering.shakescenario.test_model_revision import make_bundle


@pytest.mark.parametrize("wrapped", [False, True])
def test_model_zip_preserves_nested_layout(tmp_path, wrapped):
    archive = tmp_path / "model.zip"
    prefix = "wrapper/" if wrapped else ""
    with zipfile.ZipFile(archive, "w") as output:
        output.writestr(prefix + "manifest.json", "{}")
        output.writestr(prefix + "data/nested.csv", "A,B\n1,2")
    destination = tmp_path / "bundle"
    model_admin.extract_model_zip(archive, destination)
    assert (destination / "manifest.json").read_text() == "{}"
    assert (destination / "data/nested.csv").read_text() == "A,B\n1,2"


@pytest.mark.parametrize("name", [
    "../escape", "/absolute", "C:/file", "dir/../escape",
    "dir\\file", "dir//file", "./file",
    "MANIFEST.JSON", "manifest.json/child",
])
def test_unsafe_zip_member_rejected(tmp_path, name):
    archive = tmp_path / "model.zip"
    with zipfile.ZipFile(archive, "w") as output:
        output.writestr("manifest.json", "{}")
        output.writestr(name, "{}")
    with pytest.raises(ValueError):
        model_admin.extract_model_zip(archive, tmp_path / "bundle")
    assert not (tmp_path / "escape").exists()


def test_symlink_and_expanded_limit(tmp_path, monkeypatch):
    archive = tmp_path / "model.zip"
    with zipfile.ZipFile(archive, "w") as output:
        output.writestr("manifest.json", "{}")
        link = zipfile.ZipInfo("link")
        link.create_system = 3
        link.external_attr = (stat.S_IFLNK | 0o777) << 16
        output.writestr(link, "/etc/passwd")
    with pytest.raises(ValueError, match="Unsafe"):
        model_admin.extract_model_zip(archive, tmp_path / "bundle")
    with zipfile.ZipFile(archive, "w") as output:
        output.writestr("manifest.json", "{}")
        output.writestr("data", "abcde")
    monkeypatch.setattr(model_admin, "MAX_UNPACKED_BYTES", 4)
    with pytest.raises(ValueError, match="expanded size"):
        model_admin.extract_model_zip(archive, tmp_path / "bundle2")


def test_archive_keeps_bundle_identity(tmp_path):
    folder = make_bundle(tmp_path)
    original = model_admin.read_model_revision(tmp_path, "test")
    model_admin.set_archived(tmp_path, "test", True)
    assert list_models(tmp_path) == []
    assert folder.is_dir()
    assert model_admin.read_model_revision(tmp_path, "test") == original
    model_admin.set_archived(tmp_path, "test", False)
    assert list_models(tmp_path) == ["test"]


def test_file_backed_import_rejected_before_loading(tmp_path):
    folder = make_bundle(tmp_path)
    # The fixture declares groundmotion.json in its manifest.
    (folder / "groundmotion.json").write_text(json.dumps({
        "providers": [{"provider": "imt", "config": {"root_path": "/"}}],
    }), encoding="utf-8")
    with pytest.raises(ValueError, match="GMPE-only"):
        model_admin.validate_import(tmp_path, "test")


def test_remote_client_cannot_send_admin_token():
    client = ShakeScenarioClient("192.0.2.1", 6000)
    with pytest.raises(ValueError, match="loopback"):
        client.models_archive("test", token="a" * 48)


@pytest.mark.parametrize("action", ["archive", "restore"])
def test_admin_cli_parser(action):
    args = _build_parser().parse_args(["models", action, "test"])
    assert args.models_cmd == action
    assert args.model_id == "test"
