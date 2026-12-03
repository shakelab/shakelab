"""HTTP regression tests for the ShakeScenario WebUI API."""

from __future__ import annotations

import json
from pathlib import Path
import socket
from threading import Thread
from types import SimpleNamespace

import pytest

# The WebUI needs the optional "webui" dependencies (Flask): skip the
# module when they are not installed.
pytest.importorskip("flask")

from shakelab.engineering.shakescenario import protocol, shakeserver
from shakelab.engineering.shakescenario.database import JobDatabase
from shakelab.engineering.shakescenario.models import JobStatus
from shakelab.engineering.shakescenario.shakeclient import ShakeScenarioClient
from shakelab.engineering.shakescenario.webui.app import create_app
from shakelab.engineering.shakescenario.webui.backend.config import (
    WebUIConfig,
)


@pytest.fixture
def client(tmp_path: Path, monkeypatch):
    """Create a Flask client backed by an isolated temporary archive."""
    (tmp_path / "runs").mkdir()

    def offline(*args, **kwargs):
        raise ConnectionRefusedError("test server offline")

    monkeypatch.setattr(protocol.socket, "create_connection", offline)
    config = WebUIConfig(
        home=tmp_path,
        server_host="127.0.0.1",
        server_port=6000,
        server_timeout=1.0,
        web_host="127.0.0.1",
        web_port=8000,
        debug=False,
    )
    app = create_app(config)
    app.config["TESTING"] = True
    return app.test_client()


def _mock_model_revision(monkeypatch):
    """Provide deterministic provenance for synthetic model fixtures."""
    monkeypatch.setattr(
        shakeserver, "read_model_revision",
        lambda root, model_id: {
            "model_id": model_id, "algorithm": "sha256-bundle-v1",
            "fingerprint": "a" * 64, "scope": "local_bundle_files",
            "file_count": 0, "size_bytes": 0, "geometry_sha256": None,
        },
    )
    monkeypatch.setattr(
        shakeserver, "verify_model_revision", lambda *args: None,
    )


def _make_run(home: Path, job_id: str, manifest: dict) -> None:
    run_dir = home / "runs" / job_id
    run_dir.mkdir()
    (run_dir / "manifest.json").write_text(
        json.dumps(manifest), encoding="utf-8",
    )


def test_failed_run_error_in_detail(client, tmp_path):
    """The detail endpoint exposes the structured failure message."""
    error = {"type": "ValueError", "message": "Missing rake"}
    _make_run(
        tmp_path, "job_000001",
        {"status": "failed", "error": error},
    )
    response = client.get("/api/v1/runs/job_000001")
    assert response.status_code == 200
    data = response.get_json()
    assert data["status"] == "failed"
    assert data["error"] == error


def test_failed_run_error_in_archive(client, tmp_path):
    """The archive endpoint preserves structured diagnostics."""
    _make_run(
        tmp_path, "job_000002",
        {
            "status": "failed",
            "error": {"type": "RuntimeError", "message": "GMPE failed"},
        },
    )
    response = client.get("/api/v1/runs")
    assert response.status_code == 200
    runs = response.get_json()["runs"]
    assert len(runs) == 1
    assert runs[0]["error"]["message"] == "GMPE failed"


def test_legacy_run_detail_has_null_error(client, tmp_path):
    """Historical runs without structured diagnostics remain readable."""
    _make_run(tmp_path, "job_000003", {"status": "failed"})
    response = client.get("/api/v1/runs/job_000003")
    assert response.status_code == 200
    assert response.get_json()["error"] is None


def test_import_and_factory_do_not_require_runtime_config(tmp_path):
    """Explicit config allows isolated application construction."""
    config = WebUIConfig(
        home=tmp_path,
        server_host="127.0.0.1",
        server_port=6000,
        server_timeout=1.0,
        web_host="127.0.0.1",
        web_port=8000,
        debug=False,
    )
    (tmp_path / "runs").mkdir()
    app = create_app(config)
    assert app.config["WEBUI_CONFIG"] == config


@pytest.fixture
def tcp_server(tmp_path, client, monkeypatch):
    """Connect the real TCP protocol to Flask via local socket pairs."""
    db = JobDatabase(tmp_path / "jobs.db")
    db.initialize()
    server = shakeserver.ShakeScenarioServer(
        "127.0.0.1", 0, db, tmp_path / "runs", SimpleNamespace(),
    )
    threads = []

    def connect(*args, **kwargs):
        receiver, sender = socket.socketpair()
        thread = Thread(
            target=server._handle_connection,
            args=(receiver, ("127.0.0.1", 0)),
            daemon=True,
        )
        threads.append(thread)
        thread.start()
        return sender

    monkeypatch.setattr(protocol.socket, "create_connection", connect)
    try:
        yield server
    finally:
        for thread in threads:
            thread.join(timeout=5)
            assert not thread.is_alive()
        server._executor.shutdown(wait=True)


@pytest.mark.parametrize(
    "status", [JobStatus.COMPLETED, JobStatus.FAILED, JobStatus.CANCELED],
)
@pytest.mark.parametrize("with_directory", [True, False])
def test_delete_terminal_run(client, tcp_server, status, with_directory):
    job_id = tcp_server._db.create_job({})
    tcp_server._db.update_status(job_id, status)
    folder = tcp_server._job_dir(job_id)
    if with_directory:
        folder.mkdir()
        (folder / "request.json").write_text("{}", encoding="utf-8")

    response = client.delete(f"/api/v1/runs/{folder.name}")
    assert response.status_code == 200
    assert response.get_json() == {
        "job_id": folder.name, "deleted": True, "purged": with_directory,
    }
    assert tcp_server._db.get_job(job_id) is None
    assert not folder.exists()


@pytest.mark.parametrize("status", [JobStatus.QUEUED, JobStatus.RUNNING])
def test_delete_active_run(client, tcp_server, status):
    job_id = tcp_server._db.create_job({})
    tcp_server._db.update_status(job_id, status)
    folder = tcp_server._job_dir(job_id)
    folder.mkdir()

    response = client.delete(f"/api/v1/runs/{folder.name}")
    assert response.status_code == 409
    assert response.get_json()["error"] == "job_active"
    assert tcp_server._db.get_job(job_id)["status"] == status.value
    assert folder.exists()


def test_delete_unregistered_run(client, tcp_server, tmp_path):
    _make_run(tmp_path, "job_000001", {"status": "completed"})
    response = client.delete("/api/v1/runs/job_000001")
    assert response.status_code == 404
    assert response.get_json()["error"] == "not_found"
    assert (tmp_path / "runs" / "job_000001").is_dir()


def test_delete_unknown_run(client, tcp_server):
    response = client.delete("/api/v1/runs/job_000999")
    assert response.status_code == 404


@pytest.mark.parametrize("run_id", [
    "1", "job_1", "job_000000", "job_0000001", "job_-00001",
    "job_abc123", "job_9223372036854775808", "job_12345678901234567890",
])
def test_delete_invalid_run(client, monkeypatch, run_id):
    def unexpected(*args, **kwargs):
        pytest.fail("Invalid run ID reached the TCP client.")

    monkeypatch.setattr(ShakeScenarioClient, "delete_job", unexpected)
    response = client.delete(f"/api/v1/runs/{run_id}")
    assert response.status_code == 400
    assert response.get_json()["error"] == "invalid_run"


@pytest.mark.parametrize("error, expected", [
    (ConnectionRefusedError("offline"), 503),
    (TimeoutError("timeout"), 503),
    (EOFError("closed"), 503),
    (protocol.ProtocolError("invalid response"), 502),
    (protocol.RemoteError("SERVER_ERROR", "permission denied"), 502),
])
def test_delete_failure_keeps_files(client, tmp_path, monkeypatch,
                                    error, expected):
    _make_run(tmp_path, "job_000001", {"status": "completed"})

    def fail(*args, **kwargs):
        raise error

    monkeypatch.setattr(ShakeScenarioClient, "delete_job", fail)
    response = client.delete("/api/v1/runs/job_000001")
    assert response.status_code == expected
    assert (tmp_path / "runs" / "job_000001").is_dir()


def test_delete_purge_failure(client, tcp_server, monkeypatch):
    job_id = tcp_server._db.create_job({})
    tcp_server._db.update_status(job_id, JobStatus.COMPLETED)
    folder = tcp_server._job_dir(job_id)
    folder.mkdir()

    def fail(_job_id):
        raise OSError("permission denied")

    monkeypatch.setattr(tcp_server, "_remove_job_dir", fail)
    response = client.delete(f"/api/v1/runs/{folder.name}")
    assert response.status_code == 502
    assert tcp_server._db.get_job(job_id) is not None
    assert folder.exists()


@pytest.mark.parametrize("result", [
    {}, {"job_id": 1, "deleted": False, "purge": True, "purged": False},
    {"job_id": 2, "deleted": True, "purge": True, "purged": True},
    {"job_id": 1, "deleted": True, "purge": False, "purged": False},
])
def test_delete_requires_confirmation(client, monkeypatch, result):
    monkeypatch.setattr(
        ShakeScenarioClient, "delete_job", lambda *args, **kwargs: result,
    )
    response = client.delete("/api/v1/runs/job_000001")
    assert response.status_code == 502


def _assert_legacy_run_detail(detail, summary):
    """Detail adds provenance without changing any archive fields."""
    assert detail == {
        **summary,
        "model_provenance": {
            "geometry_source": "legacy_model",
            "revision": None,
        },
    }


@pytest.mark.parametrize("status", list(JobStatus))
def test_registry_status_overrides_manifest(client, tcp_server, tmp_path,
                                            status):
    job_id = tcp_server._db.create_job({
        "models": {"model_id": "test"},
        "scenario": {"event": {
            "magnitude": 5.2,
            "hypocentre": {
                "longitude": 13.0, "latitude": 46.0, "elevation": -8000,
            },
        }},
    })
    tcp_server._db.update_status(job_id, status)
    name = tcp_server._job_dir(job_id).name
    _make_run(tmp_path, name, {"status": "completed", "model_id": "old"})
    archive = client.get("/api/v1/runs").get_json()
    assert archive["registry_available"] is True
    run = archive["runs"][0]
    assert run["status"] == status.value
    assert run["status_source"] == "server"
    assert run["registered"] is True
    assert run["has_run_directory"] is True
    assert run["model_id"] == "test"
    assert run["event"]["depth_km"] == 8.0
    assert run["created_at"].endswith("+00:00")
    detail = client.get(f"/api/v1/runs/{name}").get_json()
    _assert_legacy_run_detail(detail, run)


def test_registry_only_job(client, tcp_server):
    job_id = tcp_server._db.create_job({"models": {"model_id": "test"}})
    name = tcp_server._job_dir(job_id).name
    run = client.get("/api/v1/runs").get_json()["runs"][0]
    assert run["job_id"] == name
    assert run["status"] == "queued"
    assert run["has_run_directory"] is False
    _assert_legacy_run_detail(
        client.get(f"/api/v1/runs/{name}").get_json(), run,
    )


def test_registered_failure_without_manifest(client, tcp_server):
    job_id = tcp_server._db.create_job({})
    tcp_server._db.update_error(job_id, "missing Vs30")
    tcp_server._db.update_status(job_id, JobStatus.FAILED)
    name = tcp_server._job_dir(job_id).name
    run = client.get(f"/api/v1/runs/{name}").get_json()
    assert run["status"] == "failed"
    assert run["has_error"] is True
    assert run["error"] == {"message": "missing Vs30"}


def test_historical_run_online(client, tcp_server, tmp_path):
    _make_run(tmp_path, "job_000005", {"status": "completed"})
    archive = client.get("/api/v1/runs").get_json()
    assert archive["registry_available"] is True
    run = archive["runs"][0]
    assert run["registered"] is False
    assert run["status_source"] == "manifest"
    assert run["status"] == "completed"
    _assert_legacy_run_detail(
        client.get("/api/v1/runs/job_000005").get_json(), run,
    )


def test_offline_archive(client, tmp_path):
    _make_run(tmp_path, "job_000001", {"status": "completed"})
    (tmp_path / "runs" / "job_000002").mkdir()
    archive = client.get("/api/v1/runs").get_json()
    assert archive["registry_available"] is False
    runs = {run["job_id"]: run for run in archive["runs"]}
    assert runs["job_000001"]["registered"] is None
    assert runs["job_000001"]["status_source"] == "manifest"
    assert runs["job_000002"]["status"] == "unknown"
    assert runs["job_000002"]["status_source"] == "unknown"
    _assert_legacy_run_detail(
        client.get("/api/v1/runs/job_000002").get_json(),
        runs["job_000002"],
    )


def test_corrupt_manifest_does_not_break_archive(client, tmp_path):
    _make_run(tmp_path, "job_000001", {"status": "completed"})
    folder = tmp_path / "runs" / "job_000002"
    folder.mkdir()
    (folder / "manifest.json").write_text("{", encoding="utf-8")
    (tmp_path / "runs" / "job_invalid").mkdir()
    archive = client.get("/api/v1/runs").get_json()
    runs = {run["job_id"]: run for run in archive["runs"]}
    assert len(runs) == 2
    assert runs["job_000002"]["status"] == "unknown"
    assert runs["job_000001"]["status"] == "completed"


def test_missing_detail_online(client, tcp_server):
    assert client.get("/api/v1/runs/job_000001").status_code == 404


def test_missing_detail_offline(client):
    assert client.get("/api/v1/runs/job_000001").status_code == 503
    assert client.get("/api/v1/runs/job_invalid").status_code == 400


def test_registry_pagination(client, tcp_server):
    for _ in range(501):
        tcp_server._db.create_job({})
    archive = client.get("/api/v1/runs").get_json()
    assert archive["registry_available"] is True
    runs = archive["runs"]
    assert len(runs) == 501
    assert runs[0]["job_id"] == "job_000501"
    assert runs[-1]["job_id"] == "job_000001"


def test_registry_partial_failure_falls_back(client, tmp_path, monkeypatch):
    _make_run(tmp_path, "job_000001", {"status": "completed"})

    def list_jobs(self, *, limit, offset):
        if offset:
            raise ConnectionRefusedError("offline")
        return {"jobs": [
            {"id": i, "status": "running"} for i in range(1, 501)
        ]}

    monkeypatch.setattr(ShakeScenarioClient, "list_jobs", list_jobs)
    archive = client.get("/api/v1/runs").get_json()
    assert archive["registry_available"] is False
    assert len(archive["runs"]) == 1
    assert archive["runs"][0]["registered"] is None
    assert archive["runs"][0]["status"] == "completed"


def test_offline_error_log_status(client, tmp_path):
    folder = tmp_path / "runs" / "job_000001"
    folder.mkdir()
    (folder / "error.txt").write_text("Calculation failed", encoding="utf-8")
    run = client.get("/api/v1/runs/job_000001").get_json()
    assert run["status"] == "failed"
    assert run["status_source"] == "error_log"
    assert run["registered"] is None


def test_registered_run_without_manifest(client, tcp_server):
    job_id = tcp_server._db.create_job({})
    folder = tcp_server._job_dir(job_id)
    folder.mkdir()
    for status in (JobStatus.QUEUED, JobStatus.RUNNING, JobStatus.CANCELED):
        tcp_server._db.update_status(job_id, status)
        run = client.get(f"/api/v1/runs/{folder.name}").get_json()
        assert run["status"] == status.value
        assert run["status_source"] == "server"
        assert run["has_run_directory"] is True


def test_historical_manifest_model_precedence(client, tmp_path):
    _make_run(
        tmp_path, "job_000001", {"status": "completed", "model_id": "old"},
    )
    folder = tmp_path / "runs" / "job_000001"
    (folder / "request.json").write_text(
        json.dumps({"models": {"model_id": "request"}}), encoding="utf-8",
    )
    run = client.get("/api/v1/runs/job_000001").get_json()
    assert run["model_id"] == "old"


def test_webui_status_independent_of_calculation_server(client):
    response = client.get("/api/v1/status")
    assert response.status_code == 200
    assert response.get_json()["status"] == "online"

    response = client.get("/api/v1/server")
    assert response.status_code == 503
    assert response.get_json()["status"] == "offline"
    assert "test server offline" not in response.get_json()["error"]


def test_calculation_server_ping(client, tcp_server):
    response = client.get("/api/v1/server")
    assert response.status_code == 200
    data = response.get_json()
    assert data["status"] == "online"
    assert data["capabilities"] == {
        "name": "shakescenario-server",
        "api_version": 1,
        "protocol": "json-tcp-length-prefixed",
    }


@pytest.mark.parametrize("capabilities", [
    {},
    {"name": "other", "api_version": 1,
     "protocol": "json-tcp-length-prefixed"},
    {"name": "shakescenario-server", "api_version": 2,
     "protocol": "json-tcp-length-prefixed"},
    {"name": "shakescenario-server", "api_version": 1,
     "protocol": "other"},
])
def test_unexpected_ping_not_online(client, monkeypatch, capabilities):
    monkeypatch.setattr(
        ShakeScenarioClient, "ping", lambda self: capabilities,
    )
    response = client.get("/api/v1/server")
    assert response.status_code == 503
    assert response.get_json()["status"] == "offline"
    assert client.get("/api/v1/status").get_json()["status"] == "online"


@pytest.mark.parametrize("suffix", [
    "", "/error", "/layers", "/layer/damage", "/impact-assets",
    "/download/json", "/download/geojson", "/download/csv",
    "/impact-summary",
])
def test_all_run_routes_validate_id(client, suffix):
    response = client.get("/api/v1/runs/job_invalid" + suffix)
    assert response.status_code == 400
    assert response.get_json()["error"] == "invalid_run"


@pytest.mark.parametrize("suffix", [
    "/error", "/layers", "/layer/damage", "/impact-assets",
    "/download/json", "/download/geojson", "/download/csv",
    "/impact-summary",
])
def test_missing_run_artifact_routes(client, suffix):
    response = client.get("/api/v1/runs/job_000001" + suffix)
    assert response.status_code == 404
    assert response.get_json()["error"] == "artifact_not_found"


def test_pending_run_has_no_results(client, tmp_path):
    folder = tmp_path / "runs" / "job_000001"
    folder.mkdir()
    base = "/api/v1/runs/job_000001"
    assert client.get(base + "/layers").get_json() == {"layers": []}
    assert client.get(base + "/error").get_json()["error"] is None
    for suffix in ("/impact-assets", "/download/json", "/layer/damage",
                   "/download/geojson", "/layer/nonexistent"):
        assert client.get(base + suffix).status_code == 404


@pytest.mark.parametrize("relative", [
    "../secret.json", "/tmp/secret.json", "C:/secret.json",
    "results/../../secret.json", "results\\secret.json",
])
def test_manifest_artifact_path_rejected(client, tmp_path, relative):
    _make_run(tmp_path, "job_000001", {
        "artifacts": {"impact_assets": relative},
    })
    response = client.get("/api/v1/runs/job_000001/download/json")
    assert response.status_code == 422
    assert response.get_json()["error"] == "invalid_artifact"
    assert relative not in response.get_json()["message"]


def test_manifest_layer_path_rejected(client, tmp_path):
    _make_run(tmp_path, "job_000001", {"artifacts": {"layers": [
        {"name": "damage", "path": "../secret.geojson"},
    ]}})
    for suffix in ("/layers", "/layer/damage", "/download/geojson"):
        assert client.get("/api/v1/runs/job_000001" + suffix).status_code == 422


@pytest.mark.parametrize("kind", ["file", "directory", "manifest", "log"])
def test_symlink_artifact_rejected(client, tmp_path, kind):
    _make_run(tmp_path, "job_000001", {})
    folder = tmp_path / "runs" / "job_000001"
    secret = tmp_path / "secret.json"
    secret.write_text('{"assets": [], "secret": "private"}', encoding="utf-8")
    suffix = "/download/json"
    if kind == "file":
        (folder / "results").mkdir()
        (folder / "results" / "impact_assets.json").symlink_to(secret)
    elif kind == "directory":
        (folder / "results").symlink_to(tmp_path, target_is_directory=True)
    elif kind == "manifest":
        (folder / "manifest.json").unlink()
        (folder / "manifest.json").symlink_to(secret)
    else:
        (folder / "error.txt").symlink_to(secret)
        suffix = "/error"
    response = client.get("/api/v1/runs/job_000001" + suffix)
    assert response.status_code == 422
    assert "private" not in response.get_data(as_text=True)


def _impact_payload(assets):
    return {
        "type": "ShakeScenarioImpactAssets", "schema_version": "3.0.0",
        "damage_scale": {
            "id": "test", "levels": ["none", "slight", "collapse"],
            "no_damage_key": "none", "output": "exceed",
            "expected_counts_convention": "state",
            "probability_weighting": "count",
        },
        "assets": assets,
    }


def _impact_asset(identifier="A", *, aggregated=True, evaluated=True):
    n = 10 if aggregated else 1
    counts = {"none": n * 0.5, "slight": n * 0.3, "collapse": n * 0.2}
    fractions = {"none": 0.5, "slight": 0.3, "collapse": 0.2}
    exceed = {"slight": 0.5, "collapse": 0.2}
    damage = {
        "expected_counts": counts,
        "expected_exceedance_counts": {"slight": n * 0.5, "collapse": n * 0.2},
        "expected_fractions": fractions,
        "expected_exceedance_fractions": exceed,
        "state_probabilities": fractions,
        "exceedance_probabilities": exceed,
    }
    return {
        "id": identifier, "name": "Asset", "aggregated": aggregated,
        "critical": None, "n_units": n,
        "evaluated_units": n if evaluated else 0,
        "coverage_fraction": 1 if evaluated else 0,
        "reference_location": {"longitude": 13.0, "latitude": 46.0},
        "ground_motion": {"PGA": {"median": 0.1, "sigma_ln": None}},
        "damage": damage if evaluated else {key: {} for key in damage},
    }


@pytest.mark.parametrize("content", [
    "{", "null", "{}", '{"assets": [null]}',
    '{"assets": [{"damage": "invalid"}]}',
])
def test_corrupt_impact_artifact(client, tmp_path, content):
    _make_run(tmp_path, "job_000001", {})
    results = tmp_path / "runs" / "job_000001" / "results"
    results.mkdir()
    (results / "impact_assets.json").write_text(content, encoding="utf-8")
    for suffix in ("/download/json", "/impact-assets", "/layer/damage"):
        response = client.get("/api/v1/runs/job_000001" + suffix)
        assert response.status_code == 422


def test_empty_canonical_impact_artifact(client, tmp_path):
    _make_run(tmp_path, "job_000001", {})
    results = tmp_path / "runs" / "job_000001" / "results"
    results.mkdir()
    data = _impact_payload([])
    (results / "impact_assets.json").write_text(json.dumps(data), encoding="utf-8")
    response = client.get("/api/v1/runs/job_000001/download/json")
    assert response.status_code == 200
    assert response.get_json() == data


@pytest.mark.parametrize("content", ['{"assets": []}', "[]"])
def test_obsolete_impact_artifact_rejected(client, tmp_path, content):
    _make_run(tmp_path, "job_000001", {})
    results = tmp_path / "runs" / "job_000001" / "results"
    results.mkdir()
    (results / "impact_assets.json").write_text(content, encoding="utf-8")
    assert client.get("/api/v1/runs/job_000001/download/json").status_code == 422


def test_model_geometry_path_rejected(client, tmp_path):
    _make_run(tmp_path, "job_000001", {"model_id": "../outside"})
    results = tmp_path / "runs" / "job_000001" / "results"
    results.mkdir()
    (results / "impact_assets.json").write_text(
        json.dumps(_impact_payload([])), encoding="utf-8",
    )
    response = client.get("/api/v1/runs/job_000001/layer/damage")
    assert response.status_code == 422


def test_valid_declared_geojson_layer(client, tmp_path):
    _make_run(tmp_path, "job_000001", {"artifacts": {"layers": [
        {"name": "damage", "path": "damage.geojson"},
    ]}})
    folder = tmp_path / "runs" / "job_000001"
    data = {"type": "FeatureCollection", "features": []}
    (folder / "damage.geojson").write_text(json.dumps(data), encoding="utf-8")
    response = client.get("/api/v1/runs/job_000001/layer/damage")
    assert response.status_code == 200
    assert response.get_json() == data
    (folder / "damage.geojson").write_text("{}", encoding="utf-8")
    assert client.get("/api/v1/runs/job_000001/layer/damage").status_code == 422


def test_symlink_run_excluded(client, tmp_path):
    outside = tmp_path / "outside"
    outside.mkdir()
    (outside / "manifest.json").write_text(
        '{"status":"completed"}', encoding="utf-8",
    )
    (tmp_path / "runs" / "job_000001").symlink_to(
        outside, target_is_directory=True,
    )
    assert client.get("/api/v1/runs").get_json()["runs"] == []
    response = client.get("/api/v1/runs/job_000001/download/json")
    assert response.status_code == 422


@pytest.mark.parametrize("value", ["NaN", "Infinity", "1e999"])
def test_nonfinite_json_rejected(client, tmp_path, value):
    _make_run(tmp_path, "job_000001", {})
    results = tmp_path / "runs" / "job_000001" / "results"
    results.mkdir()
    (results / "impact_assets.json").write_text(
        '{"assets": [], "value": ' + value + "}", encoding="utf-8",
    )
    assert client.get("/api/v1/runs/job_000001/download/json").status_code == 422


def test_valid_nonempty_impact_and_point_fallback(client, tmp_path):
    _make_run(tmp_path, "job_000001", {"model_id": "test"})
    folder = tmp_path / "runs" / "job_000001" / "results"
    folder.mkdir()
    data = _impact_payload([_impact_asset()])
    (folder / "impact_assets.json").write_text(
        json.dumps(data), encoding="utf-8",
    )
    base = "/api/v1/runs/job_000001"
    assert client.get(base + "/download/json").get_json() == data
    assets = client.get(base + "/impact-assets").get_json()["assets"]
    assert assets[0]["damage"]["expected_exceedance_counts"]["slight"] == 5
    assert assets[0]["aggregated"] is True
    features = client.get(base + "/layer/damage").get_json()["features"]
    assert features[0]["geometry"]["coordinates"] == [13.0, 46.0]
    assert features[0]["properties"]["damage"] == data["assets"][0]["damage"]
    assert features[0]["properties"]["geometry_source"] == "reference_location"


@pytest.mark.parametrize("depth", [0.0, 8.5, 15.0])
def test_webui_submit_delegates_to_canonical_client(
    client, monkeypatch, depth,
):
    """The REST adapter delegates, including the depth unit contract."""
    calls = []

    def submit(self, **kwargs):
        calls.append(kwargs)
        return {"job_id": 42, "status": "queued"}

    monkeypatch.setattr(ShakeScenarioClient, "submit_scenario", submit)
    form = {
        "tag": "Test scenario",
        "model_id": "test",
        "origin_time": "2026-01-01T12:00:00Z",
        "magnitude": 5.2,
        "longitude": 13.1,
        "latitude": 46.2,
        "depth": depth,
    }
    response = client.post("/api/v1/scenarios", json=form)
    assert response.status_code == 202
    assert response.get_json() == {"job_id": 42, "status": "queued"}
    expected = dict(form)
    expected["depth_km"] = expected.pop("depth")
    assert calls == [expected]


@pytest.mark.parametrize("depth", [0.0, 8.5, "12.5"])
def test_webui_and_python_submit_persist_equivalent_requests(
    client, tcp_server, tmp_path, monkeypatch, depth,
):
    """Exercise Flask, canonical client, TCP, SQLite and run storage."""
    tcp_server._config = SimpleNamespace(
        defaults=SimpleNamespace(model_id="test", impact_config={}),
        paths=SimpleNamespace(model_root=tmp_path / "models"),
    )
    _mock_model_revision(monkeypatch)
    # This fixture exercises request persistence, not scientific loading.
    monkeypatch.setattr(
        shakeserver, "load_model",
        lambda *args: SimpleNamespace(exposure=SimpleNamespace(assets=[])),
    )
    monkeypatch.setattr(
        tcp_server._executor, "submit", lambda *args: None,
    )
    form = {
        "tag": "Test scenario",
        "model_id": "test",
        "origin_time": "2026-01-01T12:00:00Z",
        "magnitude": 5.2,
        "longitude": 13.1,
        "latitude": 46.2,
        "depth": depth,
    }
    response = client.post("/api/v1/scenarios", json=form)
    assert response.status_code == 202
    web_id = response.get_json()["job_id"]

    kwargs = dict(form)
    kwargs["depth_km"] = kwargs.pop("depth")
    direct = ShakeScenarioClient("127.0.0.1", 6000).submit_scenario(
        **kwargs,
    )
    direct_id = direct["job_id"]
    assert direct_id != web_id
    web_job = tcp_server._db.get_job(web_id)
    direct_job = tcp_server._db.get_job(direct_id)
    assert web_job["params"] == direct_job["params"]
    assert web_job["status"] == direct_job["status"] == "queued"
    event = web_job["params"]["scenario"]["event"]
    assert event["hypocentre"]["elevation"] == -1000.0 * float(depth)
    assert event["hypocentre"]["longitude"] == 13.1
    assert event["hypocentre"]["latitude"] == 46.2
    assert event["magnitude"] == 5.2
    assert event["origin_time"] == form["origin_time"]
    assert web_job["tag"] == form["tag"]
    for job_id in (web_id, direct_id):
        request = tcp_server._job_dir(job_id) / "request.json"
        assert json.loads(request.read_text(encoding="utf-8")) == (
            web_job["params"]
        )


def test_webui_submit_missing_field_preserves_http_contract(
    client, monkeypatch,
):
    def unexpected(*args, **kwargs):
        pytest.fail("Incomplete request reached the canonical client.")

    monkeypatch.setattr(
        ShakeScenarioClient, "submit_scenario", unexpected,
    )
    response = client.post("/api/v1/scenarios", json={
        "tag": "Test scenario",
        "model_id": "test",
        "origin_time": "2026-01-01T12:00:00Z",
        "magnitude": 5.2,
        "longitude": 13.1,
        "latitude": 46.2,
    })
    assert response.status_code == 400
    assert response.get_json()["missing"] == ["depth"]


@pytest.fixture
def scenario_form():
    return {
        "model_id": "test", "magnitude": 5.2,
        "longitude": 13.1, "latitude": 46.2, "depth": 0,
    }


@pytest.mark.parametrize("changes, field", [
    ({"magnitude": True}, "magnitude"),
    ({"magnitude": "nan"}, "magnitude"),
    ({"longitude": 181}, "longitude"),
    ({"latitude": -91}, "latitude"),
    ({"depth": ""}, "depth"),
    ({"depth": "1e308"}, "depth"),
    ({"model_id": []}, "model_id"),
    ({"tag": 4}, "tag"),
    ({"event_id": False}, "event_id"),
    ({"origin_time": "2026-02-30T12:00:00Z"}, "origin_time"),
    ({"origin_time": "2026-01-01T12:00:00"}, "origin_time"),
    ({"origin_time": "2026-01-01T12:00:00+01:99"}, "origin_time"),
    ({"source_geometry": "automatic"}, "source_geometry"),
    ({"source_parameters": []}, "source_parameters"),
    ({"source_parameters": {"strike": 361}}, "source_parameters.strike"),
    ({"source_parameters": {"dip": -1}}, "source_parameters.dip"),
    ({"source_parameters": {"rake": 181}}, "source_parameters.rake"),
    ({"source_parameters": {"width": 0}}, "source_parameters.width"),
    ({"source_parameters": {"along_fraction": 2}},
     "source_parameters.along_fraction"),
    ({"source_parameters": {"ztor": -1}}, "source_parameters.ztor"),
    ({"source_parameters": {"rake": True}}, "source_parameters.rake"),
    ({"source_parameters": {"depth": 10}}, "source_parameters.depth"),
    ({"unexpected": 1}, "request"),
])
def test_invalid_scenario_form(client, monkeypatch, scenario_form,
                               changes, field):
    def unexpected(*args, **kwargs):
        pytest.fail("Invalid submission reached the TCP client.")

    monkeypatch.setattr(ShakeScenarioClient, "submit_scenario", unexpected)
    scenario_form.update(changes)
    response = client.post("/api/v1/scenarios", json=scenario_form)
    assert response.status_code == 400
    assert field in response.get_json()["fields"]


@pytest.mark.parametrize("data", [[], "text", 42, None])
def test_scenario_requires_json_object(client, data):
    response = client.post("/api/v1/scenarios", json=data)
    assert response.status_code == 400
    assert "request" in response.get_json()["fields"]


def test_scenario_optional_fields_and_utc(client, scenario_form, monkeypatch):
    calls = []

    def submit(self, **kwargs):
        calls.append(kwargs)
        return {"job_id": 1, "status": "queued"}

    monkeypatch.setattr(ShakeScenarioClient, "submit_scenario", submit)
    response = client.post("/api/v1/scenarios", json=scenario_form)
    assert response.status_code == 202
    assert calls[-1]["depth_km"] == 0
    assert calls[-1]["origin_time"] is None
    assert calls[-1]["tag"] is None
    assert "source_geometry" not in calls[-1]
    assert "source_parameters" not in calls[-1]
    scenario_form.update({
        "origin_time": "2026-11-30T14:00:00+01:00",
        "event_id": " event-42 ",
        "source_geometry": "finite",
        "source_parameters": {"strike": 0, "dip": 35, "rake": 90,
                              "length": 20, "width": 12, "ztor": 0,
                              "along_fraction": 0.5},
    })
    response = client.post("/api/v1/scenarios", json=scenario_form)
    assert response.status_code == 202
    assert calls[-1]["origin_time"] == "2026-11-30T13:00:00Z"
    assert calls[-1]["event_id"] == "event-42"
    assert calls[-1]["source_geometry"] == "finite"
    assert calls[-1]["source_parameters"] == scenario_form["source_parameters"]


def test_source_request_persisted(client, tcp_server, tmp_path,
                                  monkeypatch, scenario_form):
    tcp_server._config = SimpleNamespace(
        defaults=SimpleNamespace(model_id="test", impact_config={}),
        paths=SimpleNamespace(model_root=tmp_path / "models"),
    )
    _mock_model_revision(monkeypatch)
    # This fixture exercises request persistence, not scientific loading.
    monkeypatch.setattr(
        shakeserver, "load_model",
        lambda *args: SimpleNamespace(exposure=SimpleNamespace(assets=[])),
    )
    monkeypatch.setattr(
        tcp_server._executor, "submit", lambda *args: None,
    )
    scenario_form.update({
        "event_id": "event-42", "source_geometry": "point",
        "source_parameters": {"strike": 0, "rake": 0, "dip": 90},
    })
    response = client.post("/api/v1/scenarios", json=scenario_form)
    assert response.status_code == 202
    job_id = response.get_json()["job_id"]
    request = tcp_server._db.get_job(job_id)["params"]
    event = request["scenario"]["event"]
    assert event["event_id"] == "event-42"
    assert event["source_geometry"] == "point"
    assert event["source_parameters"] == scenario_form["source_parameters"]
    assert "origin_time" not in event
    detail = client.get(f"/api/v1/runs/job_{job_id:06d}").get_json()
    assert detail["event"]["depth_km"] == 0
    assert detail["event"]["event_id"] == "event-42"
    assert detail["event"]["source_geometry"] == "point"
    assert detail["event"]["source_parameters"] == event["source_parameters"]


def test_submission_offline(client, scenario_form):
    response = client.post("/api/v1/scenarios", json=scenario_form)
    assert response.status_code == 503
    assert response.get_json()["error"] == "server_unavailable"


def test_fractional_utc_and_signed_depth(client, scenario_form, monkeypatch):
    calls = []

    def submit(self, **kwargs):
        calls.append(kwargs)
        return {"job_id": 1, "status": "queued"}

    monkeypatch.setattr(ShakeScenarioClient, "submit_scenario", submit)
    scenario_form.update({
        "depth": -0.5,
        "origin_time": "2026-01-01T12:00:00.1+01:00",
    })
    response = client.post("/api/v1/scenarios", json=scenario_form)
    assert response.status_code == 202
    assert calls[-1]["depth_km"] == -0.5
    assert calls[-1]["origin_time"] == "2026-01-01T11:00:00.100000Z"


def test_model_capabilities_through_tcp(client, tcp_server, tmp_path,
                                        monkeypatch):
    from shakelab.engineering.shakescenario import models

    config = {
        "type": "ShakeLabGroundMotion", "schema_version": "1.0.0",
        "providers": [{
            "id": "gmpe", "provider": "gmpe", "default": True,
            "config": {
                "gmpe_name": "ChiouYoungs2014",
                "source_geometry": "finite",
                "source_scaling": {"model": "WellsCoppersmith1994"},
                "source_parameters": {"aspect_ratio": 2},
            },
        }],
    }
    path = tmp_path / "groundmotion.json"
    path.write_text(json.dumps(config), encoding="utf-8")
    tcp_server._config = SimpleNamespace(
        paths=SimpleNamespace(model_root=tmp_path),
    )
    monkeypatch.setattr(shakeserver, "list_models",
                        lambda root: ["test", "broken"])

    def model_paths(root, model_id):
        if model_id == "broken":
            raise ValueError("bad model")
        return {"ground_motion_path": path}

    monkeypatch.setattr(models, "model_paths", model_paths)
    direct = ShakeScenarioClient("127.0.0.1", 6000)
    assert direct.models_list() == {"model_ids": ["test", "broken"]}
    response = client.get("/api/v1/models")
    assert response.status_code == 200
    data = response.get_json()
    assert data["model_ids"] == ["test", "broken"]
    p = data["capabilities"]["test"]["providers"][0]
    assert p["spatial_product"] == "field"
    assert "PGA" in p["field_imts"]
    assert p["source_geometry"] == "finite"
    assert p["source_scaling"]["model"] == "WellsCoppersmith1994"
    assert p["source_scaling"]["style"] == "auto"
    assert p["source_parameters"] == {"aspect_ratio": 2}
    assert p["gmpe_name"] == "ChiouYoungs2014"
    assert p["requirements"]["rupture"]["required"] == [
        "dip", "mag", "rake", "ztor",
    ]
    assert p["source_inputs"]["finite"]["missing"] == [
        "dip", "rake", "strike",
    ]
    assert "ztor" in p["source_inputs"]["finite"]["derived"]
    assert p["source_inputs"]["point"]["missing"] == [
        "dip", "rake", "strike", "ztor",
    ]
    assert "error" in data["capabilities"]["broken"]


def test_candidate_source_inputs_for_simple_and_explicit_models():
    """Geometry requirements supplement the GMPE context declaration."""
    from shakelab.engineering.shakescenario.models import (
        _gmpe_source_inputs,
    )

    requirements = {
        "rupture": {"required": ["mag"], "optional": []},
        "distance": {"required": ["repi"], "optional": []},
    }
    native = _gmpe_source_inputs(
        requirements, "native", None, {}, set(),
    )
    assert native["required"] == []
    assert native["optional"] == []

    finite = _gmpe_source_inputs(
        requirements, "finite", None, {"dip": 35}, {"strike"},
    )
    assert finite["missing"] == [
        "along_fraction", "length", "width", "ztor",
    ]
    assert finite["assignment_dependent"] == ["strike"]
    assert finite["derived"] == []


def test_resolved_source_summary(client, tmp_path):
    _make_run(tmp_path, "job_000001", {"status": "completed"})
    folder = tmp_path / "runs" / "job_000001" / "results"
    folder.mkdir()
    vertices = [
        {"longitude": 13, "latitude": 46, "elevation_m": -2000},
        {"longitude": 13.2, "latitude": 46, "elevation_m": -2000},
        {"longitude": 13.2, "latitude": 45.9, "elevation_m": -7000},
        {"longitude": 13, "latitude": 45.9, "elevation_m": -7000},
    ]
    record = {
        "source_geometry": "finite",
        "rupture": {"length_km": 20, "width_km": 10, "area_km2": 200,
                    "ztor_km": 2, "strike": 90, "dip": 35,
                    "vertices": vertices},
        "scaling": {"used_model": "WellsCoppersmith1994",
                    "used_style": "reverse"},
        "builder_origins": {"area": "scaling"},
    }
    trace = {
        "type": "ShakeScenarioSourceTrace", "providers": {
            "gmpe": {"evaluations": [
                dict(record, imt="PGA"), dict(record, imt="SA(1.0)"),
                dict(record, rupture=dict(record["rupture"], length_km=21)),
                dict(record, rupture=dict(record["rupture"], vertices=[
                    dict(point, longitude=point["longitude"] + 0.1)
                    for point in vertices
                ])),
            ]},
        },
    }
    path = folder / "source_trace.json"
    path.write_text(json.dumps(trace), encoding="utf-8")
    detail = client.get("/api/v1/runs/job_000001").get_json()
    resolved = detail["resolved_sources"]
    assert len(resolved) == 3
    assert resolved[0]["evaluation_count"] == 2
    assert resolved[0]["rupture"]["vertices"] == vertices
    assert resolved[2]["rupture"]["vertices"] != vertices
    assert resolved[0]["rupture"]["length_km"] == 20
    assert resolved[0]["scaling"]["used_model"] == "WellsCoppersmith1994"
    assert "resolved_sources" not in client.get(
        "/api/v1/runs"
    ).get_json()["runs"][0]
    path.write_text("{", encoding="utf-8")
    detail = client.get("/api/v1/runs/job_000001").get_json()
    assert detail["status"] == "completed"
    assert "source_trace_error" in detail


@pytest.mark.parametrize("expert", [False, True])
def test_model_default_resolves_scaled_or_explicit_source(
    client, tcp_server, tmp_path, monkeypatch, expert,
):
    from shakelab.groundmotion.providers import GroundMotionProvider

    tcp_server._config = SimpleNamespace(
        defaults=SimpleNamespace(model_id="test", impact_config={}),
        paths=SimpleNamespace(model_root=tmp_path / "models"),
    )
    _mock_model_revision(monkeypatch)
    # This fixture exercises request persistence, not scientific loading.
    monkeypatch.setattr(
        shakeserver, "load_model",
        lambda *args: SimpleNamespace(exposure=SimpleNamespace(assets=[])),
    )
    monkeypatch.setattr(
        tcp_server._executor, "submit", lambda *args: None,
    )
    form = {
        "model_id": "test", "magnitude": 6.2, "longitude": 13,
        "latitude": 46, "depth": 7,
        "source_parameters": {"strike": 120, "dip": 35, "rake": 90},
    }
    if expert:
        # The WebUI supplies the consistent area and ratio with L and W.
        form["source_parameters"].update({
            "length": 20, "width": 8, "area": 160, "aspect_ratio": 2.5,
        })
    response = client.post("/api/v1/scenarios", json=form)
    assert response.status_code == 202
    job_id = response.get_json()["job_id"]
    request = tcp_server._db.get_job(job_id)["params"]
    data = request["scenario"]["event"]
    assert "source_geometry" not in data
    event = shakeserver._build_scenario_event(data)
    provider = GroundMotionProvider.gmpe(
        "AbrahamsonEtAl2014",
        config={
            "source_geometry": "finite",
            "source_scaling": {"model": "WellsCoppersmith1994"},
            "source_parameters": {
                "aspect_ratio": 2, "lower_seismogenic_depth": 15,
            },
        },
    )
    source = provider.resolve_source(event)
    assert source.geometry == "finite"
    if expert:
        assert source.rupture.length == pytest.approx(20)
        assert source.rupture.width == pytest.approx(8)
        assert source.build_result.scaling_estimate is None
    else:
        assert source.build_result.scaling_model == "WellsCoppersmith1994"
        assert source.build_result.parameter_origins["area"] == "scaling"

@pytest.mark.parametrize("kind", ["imt_file", "shakemap"])
def test_multipart_product_delegates_and_cleans_up(
    client, monkeypatch, scenario_form, kind,
):
    from io import BytesIO
    import zipfile

    product = BytesIO()
    if kind == "shakemap":
        with zipfile.ZipFile(product, "w") as archive:
            archive.writestr("grid.xml", "<grid/>")
        filename = "event.zip"
    else:
        product.write(b'{"schema": "test"}')
        filename = "event.json"
    content = product.getvalue()
    product.seek(0)
    staged = []

    def submit(self, **kwargs):
        path = kwargs.pop(kind)
        staged.append(path)
        assert path.name == filename
        assert path.read_bytes() == content
        assert kwargs["depth_km"] == 0
        assert kwargs["model_id"] == "test"
        return {"job_id": 42, "status": "queued"}

    monkeypatch.setattr(ShakeScenarioClient, "submit_scenario", submit)
    response = client.post("/api/v1/scenarios", data={
        "scenario": json.dumps(scenario_form),
        kind: (product, filename),
    })
    assert response.status_code == 202
    assert response.get_json()["job_id"] == 42
    assert len(staged) == 1
    assert not staged[0].exists()
    assert not staged[0].parent.exists()


@pytest.mark.parametrize("kind,filename,content", [
    ("imt_file", "event.json", b""),
    ("imt_file", "event.zip", b"{}"),
    ("shakemap", "event.zip", b"not a zip"),
    ("unknown", "event.json", b"{}"),
])
def test_multipart_invalid_product(
    client, monkeypatch, scenario_form, kind, filename, content,
):
    from io import BytesIO

    def unexpected(*args, **kwargs):
        pytest.fail("Invalid attachment reached canonical client.")

    monkeypatch.setattr(ShakeScenarioClient, "submit_scenario", unexpected)
    response = client.post("/api/v1/scenarios", data={
        "scenario": json.dumps(scenario_form),
        kind: (BytesIO(content), filename),
    })
    assert response.status_code == 400
    assert "product" in response.get_json()["fields"]


def test_multipart_rejects_multiple_products(client, scenario_form):
    from io import BytesIO

    response = client.post("/api/v1/scenarios", data={
        "scenario": json.dumps(scenario_form),
        "imt_file": (BytesIO(b"{}"), "event.json"),
        "shakemap": (BytesIO(b"zip"), "event.zip"),
    })
    assert response.status_code == 400


def test_multipart_product_limit(client, monkeypatch, scenario_form):
    from io import BytesIO
    from shakelab.engineering.shakescenario.webui.backend import submission

    monkeypatch.setattr(submission, "MAX_ATTACHMENT_BYTES", 4)
    response = client.post("/api/v1/scenarios", data={
        "scenario": json.dumps(scenario_form),
        "imt_file": (BytesIO(b"12345"), "event.json"),
    })
    assert response.status_code == 400
    assert "product" in response.get_json()["fields"]


def test_multipart_http_body_limit(client, scenario_form):
    from io import BytesIO

    client.application.config["MAX_CONTENT_LENGTH"] = 128
    response = client.post("/api/v1/scenarios", data={
        "scenario": json.dumps(scenario_form),
        "imt_file": (BytesIO(b"{}"), "event.json"),
    })
    assert response.status_code == 413
    assert response.get_json()["error"] == "request_too_large"


def test_multipart_cleanup_after_connection_failure(
    client, scenario_form, monkeypatch,
):
    from io import BytesIO

    staged = []

    def fail(self, **kwargs):
        staged.append(kwargs["imt_file"])
        raise TimeoutError("test timeout")

    monkeypatch.setattr(ShakeScenarioClient, "submit_scenario", fail)
    response = client.post("/api/v1/scenarios", data={
        "scenario": json.dumps(scenario_form),
        "imt_file": (BytesIO(b"{}"), "event.json"),
    })
    assert response.status_code == 503
    assert "could not be confirmed" in response.get_json()["message"]
    assert len(staged) == 1
    assert not staged[0].parent.exists()

@pytest.mark.parametrize("kind", ["imt", "shakemap"])
def test_webui_upload_through_real_tcp(
    client, tcp_server, tmp_path, monkeypatch, scenario_form, kind,
):
    from io import BytesIO
    import zipfile
    from shakelab.engineering.gmdata.associator import (
        GroundMotionModel, GroundMotionProviderConfig,
    )

    tcp_server._config = SimpleNamespace(
        defaults=SimpleNamespace(model_id="test", impact_config={}),
        paths=SimpleNamespace(model_root=tmp_path / "models"),
    )
    provider = GroundMotionProviderConfig(
        id="uploaded", provider=kind,
        config={"root_path": str(tmp_path)},
    )
    ground_motion = GroundMotionModel(
        type="ShakeLabGroundMotion", schema_version="1.0.0",
        providers=[provider],
    )
    _mock_model_revision(monkeypatch)
    monkeypatch.setattr(
        shakeserver, "load_model",
        lambda *args: SimpleNamespace(
            ground_motion=ground_motion, exposure=SimpleNamespace(assets=[]),
        ),
    )
    monkeypatch.setattr(tcp_server._executor, "submit", lambda *args: None)

    if kind == "imt":
        content = json.dumps({
            "type": "ShakeScenarioIMT", "schema_version": "1.0.0",
            "imts": {"PGA": {"units": "g"}},
            "stations": [{"station_code": "A", "values": {"PGA": 0.1}}],
        }).encode("utf-8")
        name, field = "event.json", "imt_file"
    else:
        from tests.groundmotion.test_shakemap_provider import GRID_XML

        buffer = BytesIO()
        with zipfile.ZipFile(buffer, "w") as archive:
            archive.writestr("grid.xml", GRID_XML)
        content = buffer.getvalue()
        name, field = "event.zip", "shakemap"

    response = client.post("/api/v1/scenarios", data={
        "scenario": json.dumps(scenario_form),
        field: (BytesIO(content), name),
    })
    assert response.status_code == 202, response.get_json()
    job_id = response.get_json()["job_id"]
    assert tcp_server._db.get_job(job_id)["status"] == "queued"
    folder = tcp_server._job_dir(job_id)
    request = json.loads((folder / "request.json").read_text())
    assert request["_product"]["provider_id"] == "uploaded"
    if kind == "imt":
        assert (folder / "inputs/imt/groundmotion.json").read_bytes() == content
    else:
        assert (folder / "inputs/shakemap/grid.xml").is_file()
    assert not list((tmp_path / "runs").glob(".upload_*"))


def _source_preflight_model(*, with_imt=False, extra_assignment=False):
    """Two active providers, one unused provider and an asset override."""
    from shakelab.engineering.gmdata.associator import (
        GroundMotionAssignment, GroundMotionModel,
        GroundMotionProviderConfig,
    )

    regional = GroundMotionProviderConfig(
        id="regional", provider="gmpe", default=True,
        config={"gmpe_name": "BragatoSlejko2005"},
    )
    assignments = [GroundMotionAssignment(
        assets=("B",), parameters={"rupture_parameters": {"dip": 35}},
    )]
    if extra_assignment:
        assignments.append(GroundMotionAssignment(
            assets=("D",), parameters={"rupture_parameters": {"dip": 95}},
        ))
    finite = GroundMotionProviderConfig(
        id="finite", provider="gmpe",
        config={
            "gmpe_name": "ChiouYoungs2014",
            "source_geometry": "finite",
            "source_scaling": {"model": "WellsCoppersmith1994"},
            "source_parameters": {"aspect_ratio": 2},
        },
        assignments=tuple(assignments),
    )
    unused = GroundMotionProviderConfig(
        id="unused", provider="gmpe",
        config={"gmpe_name": "ChiouYoungs2014"},
    )
    providers = [regional, finite, unused]
    names = ["A", "B"]
    if with_imt:
        providers.append(GroundMotionProviderConfig(
            id="uploaded", provider="imt",
            assignments=(GroundMotionAssignment(
                assets=("C",), parameters={"station_code": "A"},
            ),),
        ))
        names.append("C")
    if extra_assignment:
        names.append("D")
    ground_motion = GroundMotionModel(
        type="ShakeLabGroundMotion", schema_version="1.0.0",
        providers=providers,
    )
    assets = [
        SimpleNamespace(
            id=name, reference_location={
                "longitude": 13.1, "latitude": 46.2, "elevation": 0,
            },
        )
        for name in names
    ]
    return SimpleNamespace(
        ground_motion=ground_motion, exposure=SimpleNamespace(assets=assets),
    )


def test_source_preflight_rejects_before_job_publication(
    client, tcp_server, tmp_path, monkeypatch,
):
    """Invalid finite-source input is a confirmed rejection, not a job."""
    tcp_server._config = SimpleNamespace(
        defaults=SimpleNamespace(model_id="test", impact_config={}),
        paths=SimpleNamespace(model_root=tmp_path / "models"),
    )
    model = _source_preflight_model()
    monkeypatch.setattr(shakeserver, "load_model", lambda *args: model)
    _mock_model_revision(monkeypatch)
    monkeypatch.setattr(tcp_server._executor, "submit", lambda *args: None)

    form = {
        "model_id": "test", "magnitude": 6.2, "longitude": 13,
        "latitude": 46, "depth": 7,
    }
    response = client.post("/api/v1/scenarios", json=form)
    assert response.status_code == 422
    error = response.get_json()
    assert error["error"] == "source_validation_failed"
    assert "finite" in error["message"]
    assert "strike" in error["message"]
    assert tcp_server._db.list_jobs() == []
    assert not list((tmp_path / "runs").glob("job_*"))

    with pytest.raises(protocol.RemoteError) as exc:
        ShakeScenarioClient("127.0.0.1", 6000).submit_scenario(
            model_id="test", magnitude=6.2, longitude=13,
            latitude=46, depth_km=7,
        )
    assert exc.value.code == "SOURCE_VALIDATION_FAILED"

    # Dip is supplied by the actual assignment, not by the event.
    form["source_parameters"] = {"strike": 120, "rake": 90}
    response = client.post("/api/v1/scenarios", json=form)
    assert response.status_code == 202, response.get_json()
    job = tcp_server._db.get_job(response.get_json()["job_id"])
    assert job["status"] == "queued"
    assert job["params"]["scenario"]["event"]["source_parameters"] == {
        "strike": 120, "rake": 90,
    }


def test_source_preflight_point_distance_needs_strike():
    """Point-source Rx requires strike even when absent from the GMPE's
    rupture declaration.
    """
    from shakelab.groundmotion.providers import (
        GroundMotionProvider, ScenarioEvent,
    )

    provider = GroundMotionProvider.gmpe(
        "ChiouYoungs2014", config={"source_geometry": "point"},
    )
    event = ScenarioEvent.from_lonlat_depth(
        5.5, 13, 46, 7,
        source_parameters={"dip": 35, "rake": 90, "ztor": 2},
    )
    with pytest.raises(ValueError, match="requires strike"):
        provider.validate_source_context(event, event.epicentre)

    provider.validate_source_context(
        event, event.epicentre, distances={"rx": 0},
    )


def test_source_preflight_checks_distinct_assignment_overrides():
    """A later assignment cannot bypass checking after a valid one."""
    from shakelab.groundmotion.providers import ScenarioEvent

    model = _source_preflight_model(extra_assignment=True)
    event = ScenarioEvent.from_lonlat_depth(
        6.2, 13, 46, 7,
        source_parameters={"strike": 120, "rake": 90},
    )
    with pytest.raises(ValueError, match="asset 'D'.*dip"):
        shakeserver._validate_model_source(model, event)


def test_mixed_upload_source_rejection_cleans_staging(
    client, tcp_server, tmp_path, monkeypatch,
):
    """Even a valid uploaded IMT cannot bypass GMPE source preflight."""
    from io import BytesIO

    tcp_server._config = SimpleNamespace(
        defaults=SimpleNamespace(model_id="test", impact_config={}),
        paths=SimpleNamespace(model_root=tmp_path / "models"),
    )
    model = _source_preflight_model(with_imt=True)
    monkeypatch.setattr(shakeserver, "load_model", lambda *args: model)
    _mock_model_revision(monkeypatch)
    monkeypatch.setattr(tcp_server._executor, "submit", lambda *args: None)

    form = {
        "model_id": "test", "magnitude": 6.2, "longitude": 13,
        "latitude": 46, "depth": 7,
    }
    product = json.dumps({
        "type": "ShakeScenarioIMT", "schema_version": "1.0.0",
        "imts": {"PGA": {"units": "g"}},
        "stations": [{"station_code": "A", "values": {"PGA": 0.1}}],
    }).encode("utf-8")
    response = client.post("/api/v1/scenarios", data={
        "scenario": json.dumps(form),
        "imt_file": (BytesIO(product), "event.json"),
    })
    assert response.status_code == 422, response.get_json()
    assert response.get_json()["error"] == "source_validation_failed"
    assert tcp_server._db.list_jobs() == []
    assert not list((tmp_path / "runs").glob("job_*"))
    assert not list((tmp_path / "runs").glob(".upload_*"))
    assert tcp_server._active_uploads == 0


def test_aggregate_summary_preserves_model_damage_scale(client, tmp_path):
    _make_run(tmp_path, "job_000001", {"status": "completed"})
    results = tmp_path / "runs/job_000001/results"
    results.mkdir()
    metrics = {
        "expected_counts": {"none": 75.5, "slight": 20, "collapse": 4.5},
        "expected_exceedance_counts": {"slight": 24.5, "collapse": 4.5},
        "expected_fractions": {"none": .755, "slight": .2, "collapse": .045},
        "expected_exceedance_fractions": {"slight": .245, "collapse": .045},
    }
    group = {"asset_count": 12, "total_units": 100, "evaluated_units": 100,
             "coverage_fraction": 1, **metrics}
    data = {
        "type": "ShakeScenarioImpactSummary", "schema_version": "3.0.0",
        **group, "damage_scale": _impact_payload([])["damage_scale"],
        "groups": {
            "aggregated": group,
            "individual": {"asset_count": 0, "total_units": 0,
                           "evaluated_units": 0, "coverage_fraction": None,
                           **{key: {} for key in metrics}},
        },
    }
    path = results / "impact_summary.json"
    path.write_text(json.dumps(data), encoding="utf-8")
    url = "/api/v1/runs/job_000001/impact-summary"
    assert client.get(url).get_json() == data
    data["expected_counts"]["collapse"] = -1
    path.write_text(json.dumps(data), encoding="utf-8")
    assert client.get(url).status_code == 422


def test_csv_exports_all_assets_and_native_imts(client, tmp_path):
    import csv
    import io

    _make_run(tmp_path, "job_000001", {})
    results = tmp_path / "runs/job_000001/results"
    results.mkdir()
    assets = [_impact_asset(f"{i:04d}") for i in range(12)]
    for asset in assets:
        asset["name"] = '=HYPERLINK("bad")'
        asset["reference_location"]["longitude"] = -13
        asset["ground_motion"] = {"SA(0.3)": {
            "median": 0.1, "sigma_ln": 0.5, "provider_id": "gmpe",
        }}
    assets[0]["ground_motion"]["PGA"] = {"median": 0.0, "sigma_ln": None}
    (results / "impact_assets.json").write_text(
        json.dumps(_impact_payload(assets)), encoding="utf-8",
    )
    response = client.get("/api/v1/runs/job_000001/download/csv")
    assert response.status_code == 200
    assert response.mimetype == "text/csv"
    rows = list(csv.DictReader(io.StringIO(response.get_data(as_text=True))))
    assert len(rows) == 12
    assert rows[0]["asset_id"] == "0000"
    assert rows[0]["name"].startswith("'=")
    assert rows[0]["longitude_deg"] == "-13"
    assert rows[0]["expected_state_none"] == "5.0"
    assert rows[0]["expected_state_collapse"] == "2.0"
    assert rows[0]["prob_ge_slight"] == "0.5"
    assert rows[0]["aggregated"] == "true"
    assert rows[0]["evaluated_units"] == "10"
    assert rows[0]["imt_SA(0.3)_sigma_ln"] == "0.5"
    assert rows[0]["imt_SA(0.3)_unit"] == ""
    assert rows[0]["imt_PGA_median"] == "0.0"
    assert rows[1]["imt_PGA_median"] == ""


@pytest.mark.parametrize("suffix", ["/impact-summary", "/download/csv"])
def test_new_result_routes_reject_unsafe_paths(client, tmp_path, suffix):
    key = "impact_summary" if suffix == "/impact-summary" else "impact_assets"
    _make_run(tmp_path, "job_000001", {
        "artifacts": {key: "../secret.json"},
    })
    response = client.get("/api/v1/runs/job_000001" + suffix)
    assert response.status_code == 422


def _make_revision_bundle(root, *, geometry=True):
    """Create a manifest-valid bundle for identity and inspection tests."""
    folder = root / "test"
    folder.mkdir(parents=True)
    files = {
        "exposure": "exposure.json",
        "taxonomy_tree": "taxonomy.json",
        "fragility": ["fragility.json"],
        "ground_motion": "groundmotion.json",
    }
    (folder / "manifest.json").write_text(json.dumps({
        "schema_version": "1.0.0", "files": files,
    }), encoding="utf-8")
    for name in ("exposure.json", "taxonomy.json", "fragility.json"):
        (folder / name).write_text("{}", encoding="utf-8")
    (folder / "groundmotion.json").write_text(json.dumps({
        "type": "ShakeLabGroundMotion", "schema_version": "1.0.0",
        "providers": [{
            "id": "regional", "provider": "gmpe", "default": True,
            "config": {"gmpe_name": "BragatoSlejko2005"},
        }],
    }), encoding="utf-8")
    if geometry:
        (folder / "geometry.geojson").write_text(json.dumps({
            "type": "FeatureCollection", "features": [{
                "type": "Feature",
                "properties": {"asset_id": "A", "name": "Original"},
                "geometry": {"type": "Point", "coordinates": [13, 46]},
            }],
        }), encoding="utf-8")
    return folder


def test_model_inspection_through_tcp(client, tcp_server, tmp_path):
    root = tmp_path / "models"
    _make_revision_bundle(root)
    tcp_server._config = SimpleNamespace(
        paths=SimpleNamespace(model_root=root),
    )
    direct = ShakeScenarioClient("127.0.0.1", 6000)
    info = direct.models_inspect("test")
    assert info["revision"]["file_count"] == 6
    assert len(info["revision"]["fingerprint"]) == 64
    assert info["providers"][0]["gmpe_name"] == "BragatoSlejko2005"
    assert client.get("/api/v1/models/test").get_json() == info
    assert client.get("/api/v1/models/missing").status_code == 422


def test_submission_pins_model_revision_and_rejects_later_change(
    client, tcp_server, tmp_path, monkeypatch, scenario_form,
):
    root = tmp_path / "models"
    folder = _make_revision_bundle(root)
    tcp_server._config = SimpleNamespace(
        defaults=SimpleNamespace(model_id="test", impact_config={}),
        paths=SimpleNamespace(model_root=root),
    )
    monkeypatch.setattr(shakeserver, "load_model", lambda *args:
                        SimpleNamespace(exposure=SimpleNamespace(assets=[])))
    monkeypatch.setattr(tcp_server._executor, "submit", lambda *args: None)
    response = client.post("/api/v1/scenarios", json=scenario_form)
    assert response.status_code == 202, response.get_json()
    job_id = response.get_json()["job_id"]
    job = tcp_server._db.get_job(job_id)
    params = job["params"]
    revision = params["_model_revision"]
    run = tcp_server._job_dir(job_id)
    assert (run / "model_geometry.geojson").read_bytes() == (
        folder / "geometry.geojson"
    ).read_bytes()
    detail = client.get(f"/api/v1/runs/{run.name}").get_json()
    assert detail["model_provenance"]["revision"] == revision

    (folder / "exposure.json").write_text('{"changed": true}',
                                          encoding="utf-8")

    def unexpected_load(*args):
        pytest.fail("Changed revision must be rejected before model loading.")

    monkeypatch.setattr(shakeserver, "load_model", unexpected_load)
    tcp_server._run_job(job_id, params, run, tcp_server._job_generation)
    assert tcp_server._db.get_job(job_id)["status"] == "failed"
    manifest = json.loads((run / "manifest.json").read_text())
    assert manifest["model_revision"] == revision
    assert "changed since submission" in manifest["error"]["message"]


@pytest.mark.parametrize("with_geometry", [True, False])
def test_new_run_geometry_never_uses_replaced_model(
    client, tmp_path, with_geometry,
):
    import shutil
    from shakelab.engineering.shakescenario.model_revision import (
        read_model_revision, snapshot_model_geometry,
    )

    root = tmp_path / "models"
    folder = _make_revision_bundle(root, geometry=with_geometry)
    revision = read_model_revision(root, "test")
    _make_run(tmp_path, "job_000001", {
        "model_id": "test", "status": "completed",
        "model_revision": revision,
    })
    run = tmp_path / "runs/job_000001"
    snapshot = run / "model_geometry.geojson"
    snapshot_model_geometry(root, "test", revision, snapshot)
    results = run / "results"
    results.mkdir()
    asset = _impact_asset(aggregated=False)
    asset["reference_location"] = {"longitude": 14, "latitude": 45}
    (results / "impact_assets.json").write_text(
        json.dumps(_impact_payload([asset])), encoding="utf-8",
    )
    shutil.rmtree(folder)
    replacement = _make_revision_bundle(root)
    (replacement / "geometry.geojson").write_text(json.dumps({
        "type": "FeatureCollection", "features": [{
            "type": "Feature", "properties": {"asset_id": "A"},
            "geometry": {"type": "Point", "coordinates": [1, 2]},
        }],
    }), encoding="utf-8")
    url = "/api/v1/runs/job_000001/layer/damage"
    response = client.get(url)
    assert response.status_code == 200
    feature = response.get_json()["features"][0]
    assert feature["geometry"]["coordinates"] == (
        [13, 46] if with_geometry else [14, 45]
    )
    if with_geometry:
        snapshot.chmod(0o644)
        snapshot.write_text("{}", encoding="utf-8")
        assert client.get(url).status_code == 422


def _valid_admin_zip(tmp_path, *, wrapped=True):
    """Use real exposure, fragility and taxonomy serializers."""
    import zipfile
    from tests.engineering.test_impact_integration import _inputs

    _, exposure, tree, collection = _inputs(0.35)
    folder = tmp_path / "source_model"
    folder.mkdir()
    exposure.to_json(folder / "exposure.json")
    tree.to_json(folder / "taxonomy.json")
    collection.to_json(folder / "fragility.json")
    (folder / "manifest.json").write_text(json.dumps({
        "schema_version": "1.0.0",
        "files": {
            "exposure": "exposure.json", "taxonomy_tree": "taxonomy.json",
            "fragility": ["fragility.json"],
            "ground_motion": "groundmotion.json",
        },
    }), encoding="utf-8")
    (folder / "groundmotion.json").write_text(json.dumps({
        "type": "ShakeLabGroundMotion", "schema_version": "1.0.0",
        "providers": [{
            "id": "regional", "provider": "gmpe", "default": True,
            "config": {"gmpe_name": "BragatoSlejko2005"},
        }],
    }), encoding="utf-8")
    (folder / "geometry.geojson").write_text(json.dumps({
        "type": "FeatureCollection", "features": [],
    }), encoding="utf-8")
    path = tmp_path / "model.zip"
    with zipfile.ZipFile(path, "w") as archive:
        for member in folder.iterdir():
            archive.write(
                member, ("model/" if wrapped else "") + member.name,
            )
    return path


def test_model_admin_disabled_and_requires_token(client, monkeypatch):
    from shakelab.engineering.shakescenario.model_admin import TOKEN_ENV

    monkeypatch.delenv(TOKEN_ENV, raising=False)
    assert client.post("/api/v1/models/test/archive").status_code == 403
    monkeypatch.setenv(TOKEN_ENV, "a" * 48)
    assert client.post("/api/v1/models/import").status_code == 403
    response = client.post(
        "/api/v1/models/test/restore",
        headers={"X-ShakeScenario-Admin": "wrong"},
    )
    assert response.status_code == 403
    response = client.post(
        "/api/v1/models/test/archive",
        headers={"X-ShakeScenario-Admin": "a" * 48},
        base_url="http://example.test",
    )
    assert response.status_code == 403


def test_model_import_archive_restore_through_webui_and_tcp(
    client, tcp_server, tmp_path, monkeypatch, scenario_form,
):
    from io import BytesIO
    from shakelab.engineering.shakescenario.model_admin import TOKEN_ENV

    token = "a" * 48
    monkeypatch.setenv(TOKEN_ENV, token)
    root = tmp_path / "models"
    root.mkdir()
    tcp_server._config = SimpleNamespace(
        defaults=SimpleNamespace(model_id="default", impact_config={}),
        paths=SimpleNamespace(model_root=root),
    )
    path = _valid_admin_zip(tmp_path)
    headers = {"X-ShakeScenario-Admin": token}
    direct = ShakeScenarioClient("127.0.0.1", 6000)
    assert client.get("/api/v1/model-catalog").get_json()[
        "administration_enabled"
    ] is True

    def upload():
        return client.post("/api/v1/models/import", data={
            "model_id": "test",
            "model_zip": (BytesIO(path.read_bytes()), "model.zip"),
        }, headers=headers)

    response = upload()
    assert response.status_code == 201, response.get_json()
    revision = response.get_json()["revision"]
    assert direct.models_inspect("test")["revision"] == revision
    assert direct.models_list()["model_ids"] == ["test"]
    duplicate = upload()
    assert duplicate.status_code == 422, duplicate.get_json()
    assert duplicate.get_json()["error"] == "model_invalid"
    assert "already exists" in duplicate.get_json()["message"]
    with pytest.raises(protocol.RemoteError) as exc:
        direct.models_import("another", path, token="wrong")
    assert exc.value.code == "ADMIN_FORBIDDEN"
    assert not (root / "another").exists()
    assert direct.models_inspect("test")["revision"] == revision
    assert not list(root.glob(".model_import_*"))

    monkeypatch.setattr(tcp_server._executor, "submit", lambda *args: None)
    response = client.post("/api/v1/scenarios", json=scenario_form)
    assert response.status_code == 202, response.get_json()
    job = tcp_server._db.get_job(response.get_json()["job_id"])
    assert job["params"]["_model_revision"] == revision
    assert token not in json.dumps(job)
    assert client.post("/api/v1/models/test/archive",
                       headers=headers).status_code == 200
    catalog = direct.models_list(include_archived=True)
    assert catalog["model_ids"] == []
    assert catalog["archived_ids"] == ["test"]
    assert direct.models_inspect("test")["revision"] == revision
    assert (root / "test" / "manifest.json").is_file()
    assert client.post("/api/v1/scenarios",
                       json=scenario_form).status_code == 422
    assert len(tcp_server._db.list_jobs()) == 1

    with pytest.raises(protocol.RemoteError) as exc:
        direct.models_archive("test", token="wrong", archived=False)
    assert exc.value.code == "ADMIN_FORBIDDEN"
    assert direct.models_archive("test", token=token, archived=False) == {
        "model_id": "test", "archived": False,
    }
    assert direct.models_list()["model_ids"] == ["test"]
    tcp_server._config.defaults.model_id = "test"
    response = client.post("/api/v1/models/test/archive", headers=headers)
    assert response.status_code == 422
    assert "default model" in response.get_json()["message"]
    assert direct.models_list()["model_ids"] == ["test"]


def test_admin_tcp_rejects_nonloopback_peer(tcp_server, monkeypatch):
    from shakelab.engineering.shakescenario.model_admin import TOKEN_ENV

    monkeypatch.setenv(TOKEN_ENV, "a" * 48)
    receiver, sender = socket.socketpair()
    thread = Thread(
        target=tcp_server._handle_connection,
        args=(receiver, ("192.0.2.1", 12345)),
        daemon=True,
    )
    thread.start()
    try:
        with sender:
            sender.settimeout(2)
            protocol.send_message(sender, {
                "v": 1, "op": "models.archive", "req_id": "test",
                "payload": {"model_id": "test", "admin_token": "a" * 48},
            })
            response = protocol.recv_message(sender)
            assert response["ok"] is False
            assert response["error"]["code"] == "ADMIN_FORBIDDEN"
    finally:
        thread.join(timeout=5)
        assert not thread.is_alive()


def test_failed_model_import_is_not_published(
    client, tcp_server, tmp_path, monkeypatch,
):
    from io import BytesIO
    import zipfile
    from shakelab.engineering.shakescenario.model_admin import TOKEN_ENV

    monkeypatch.setenv(TOKEN_ENV, "a" * 48)
    root = tmp_path / "models"
    root.mkdir()
    tcp_server._config = SimpleNamespace(
        paths=SimpleNamespace(model_root=root),
    )
    buffer = BytesIO()
    with zipfile.ZipFile(buffer, "w") as archive:
        archive.writestr("manifest.json", "{}")
        archive.writestr("../outside.json", "{}")
    buffer.seek(0)
    response = client.post("/api/v1/models/import", data={
        "model_id": "test", "model_zip": (buffer, "model.zip"),
    }, headers={"X-ShakeScenario-Admin": "a" * 48})
    assert response.status_code == 422
    assert not list(root.iterdir())


def test_model_import_header_rejected_before_binary_transfer(
    tcp_server, tmp_path, monkeypatch,
):
    """A duplicate ID is rejected without sending any ZIP bytes."""
    from shakelab.engineering.shakescenario.model_admin import TOKEN_ENV

    token = "a" * 48
    monkeypatch.setenv(TOKEN_ENV, token)
    root = tmp_path / "models"
    root.mkdir()
    (root / "existing").mkdir()
    tcp_server._config = SimpleNamespace(
        paths=SimpleNamespace(model_root=root),
    )
    header = {
        "v": 1, "op": "models.import", "req_id": "duplicate",
        "payload": {"model_id": "existing", "admin_token": token},
        "attachment": {
            "kind": "model", "format": "zip",
            "size": 128 * 1024 * 1024,
            "sha256": "a" * 64, "filename": "model.zip",
        },
    }
    with socket.create_connection(("127.0.0.1", 6000), 2) as sock:
        protocol.send_message(sock, header)
        response = protocol.recv_message(sock)
        assert response["req_id"] == "duplicate"
        assert response["ok"] is False
        assert response["error"]["code"] == "MODEL_INVALID"
        assert "already exists" in response["error"]["message"]
    assert sorted(p.name for p in root.iterdir()) == ["existing"]


def test_mixed_geometry_preserves_every_asset(client, tmp_path):
    _make_run(tmp_path, "job_000001", {"model_id": "test"})
    folder = tmp_path / "runs/job_000001/results"
    folder.mkdir()
    assets = [_impact_asset(), _impact_asset("B", aggregated=False),
              _impact_asset("C", evaluated=False)]
    data = _impact_payload(assets)
    (folder / "impact_assets.json").write_text(
        json.dumps(data), encoding="utf-8",
    )
    geometry = tmp_path / "models/test"
    geometry.mkdir(parents=True, exist_ok=True)
    polygon = {"type": "Polygon", "coordinates": [
        [[13, 46], [14, 46], [14, 47], [13, 46]],
    ]}
    layer = {"type": "FeatureCollection", "features": [
        {"type": "Feature", "properties": {"id": "A"}, "geometry": polygon},
    ]}
    path = geometry / "geometry.geojson"
    path.write_text(json.dumps(layer), encoding="utf-8")
    url = "/api/v1/runs/job_000001"
    response = client.get(url + "/layer/damage")
    assert response.status_code == 200
    result = response.get_json()
    assert result["damage_scale"] == data["damage_scale"]
    features = {feature["id"]: feature for feature in result["features"]}
    assert set(features) == {"A", "B", "C"}
    assert features["A"]["geometry"] == polygon
    assert features["B"]["geometry"]["type"] == "Point"
    assert features["B"]["properties"]["aggregated"] is False
    assert features["C"]["properties"]["damage"]["expected_counts"] == {}
    assert client.get(url + "/download/geojson").get_json() == result
    assert client.get(url + "/impact-assets").get_json()["assets"] == assets
    layer["features"][0]["geometry"]["coordinates"] = []
    path.write_text(json.dumps(layer), encoding="utf-8")
    assert client.get(url + "/layer/damage").status_code == 422


def test_canonical_damage_and_additional_layers_coexist(client, tmp_path):
    _make_run(tmp_path, "job_000001", {"model_id": "test"})
    folder = tmp_path / "runs/job_000001"
    results = folder / "results"
    results.mkdir()
    data = _impact_payload([_impact_asset()])
    (results / "impact_assets.json").write_text(
        json.dumps(data), encoding="utf-8",
    )
    empty = {"type": "FeatureCollection", "features": []}
    (folder / "model_geometry.geojson").write_text(
        json.dumps(empty), encoding="utf-8",
    )
    (folder / "additional.geojson").write_text(
        json.dumps(empty), encoding="utf-8",
    )
    url = "/api/v1/runs/job_000001"
    response = client.get(url + "/layers")
    assert response.status_code == 200
    layers = response.get_json()["layers"]
    assert {layer["name"] for layer in layers} == {"damage", "additional"}
    assert client.get(url + "/layer/additional").get_json() == empty
    damage = client.get(url + "/layer/damage").get_json()
    assert damage["features"][0]["properties"]["id"] == "A"


def test_ground_motion_archive_api(client, tmp_path):
    import numpy as np

    from shakelab.groundmotion.field import GroundMotionField
    from shakelab.groundmotion.fieldio import save_field, save_observations
    from shakelab.groundmotion.observations import (
        GroundMotionObservations, ObservationLayer,
    )
    from shakelab.groundmotion.providers import ScenarioEvent
    from shakelab.groundmotion.results import GroundMotionLayer
    from shakelab.libutils.geodeticN import WgsMesh
    from shakelab.site import SiteCollection
    from shakelab.engineering.shakescenario.model_revision import file_sha256

    job = "job_000901"
    catalog = "results/ground_motion/catalog.json"
    _make_run(tmp_path, job, {
        "status": "completed", "artifacts": {"ground_motion_catalog": catalog},
    })
    folder = (tmp_path / "runs" / job / catalog).parent
    folder.mkdir(parents=True)
    event = ScenarioEvent.from_lonlat_depth(5., 13., 46., 8.)
    mesh = WgsMesh.from_arrays(
        [[13., 14.], [13., 14.]], [[46., 46.], [47., 47.]],
    )
    field = GroundMotionField(
        event, SiteCollection(mesh),
        {"PGA": GroundMotionLayer("PGA", "g", [[.1, np.nan], [.3, .4]],
                                  [[.5, .5], [.5, .5]])},
        {"uncertainty_kind": "gmpe_aleatory_ln"},
    )
    save_field(field, folder / "field.npz")
    observations = GroundMotionObservations(
        event, WgsMesh.from_lonlat([(13., 46.), (14., 47.)]),
        ["A", "B"], {"PGA": ObservationLayer("PGA", "g", [0., np.nan])},
        {"uncertainty_kind": "not_provided"},
    )
    save_observations(observations, folder / "stations.npz")
    entries = []
    for key, kind, origin, shape, quantities, uncertainty in (
        ("field", "field", "gmpe", [2, 2], ["median", "sigma_ln"],
         "gmpe_aleatory_ln"),
        ("stations", "observations", "imt", [2], ["values"],
         "not_provided"),
    ):
        entries.append({
            "id": key, "kind": kind, "origin": origin, "provider_id": key,
            "shape": shape, "file": key + ".npz",
            "sha256": file_sha256(folder / (key + ".npz")),
            "imts": {"PGA": {"unit": "g", "quantities": quantities}},
            "uncertainty_kind": uncertainty,
        })
    (folder / "catalog.json").write_text(json.dumps({
        "type": "ShakeScenarioGroundMotionCatalog",
        "schema_version": "1.0.0", "products": entries,
    }))
    base = f"/api/v1/runs/{job}/ground_motion"
    assert client.get(base).get_json()["products"] == entries
    assert client.get(base + "/field").get_json() == entries[0]
    response = client.get(base + "/field/data?imt=PGA&quantity=median")
    assert response.status_code == 200
    data = response.get_json()
    assert data["type"] == "regular_grid"
    assert data["longitude"] == [13., 14.]
    assert data["latitude"] == [46., 47.]
    assert data["values"] == [.1, None, .3, .4]
    sigma = client.get(base + "/field/data?imt=PGA&quantity=sigma_ln")
    assert sigma.get_json()["unit"] == "ln(IM)"
    points = client.get(base + "/stations/geojson?imt=PGA&quantity=values")
    assert points.status_code == 200
    features = points.get_json()["features"]
    assert features[0]["properties"]["station_code"] == "A"
    assert features[0]["properties"]["value"] == 0.
    assert features[1]["properties"]["value"] is None
    assert client.get(base + "/stations/data?imt=PGA&quantity=median"
                      ).status_code == 404
    response = client.get(base + "/field/download")
    assert response.status_code == 200
    assert response.data == (folder / "field.npz").read_bytes()
    response.close()
    (folder / "field.npz").write_bytes(b"damaged")
    assert client.get(base + "/field/download").status_code == 422
    entries[0]["file"] = "../impact_assets.json"
    (folder / "catalog.json").write_text(json.dumps({
        "type": "ShakeScenarioGroundMotionCatalog",
        "schema_version": "1.0.0", "products": entries,
    }))
    assert client.get(base).status_code == 422


def test_ground_motion_empty_catalog(client, tmp_path):
    _make_run(tmp_path, "job_000902", {"status": "completed"})
    response = client.get("/api/v1/runs/job_000902/ground_motion")
    assert response.status_code == 200
    assert response.get_json()["products"] == []


def test_ground_motion_submission_parser():
    from shakelab.engineering.shakescenario.webui.backend.submission import (
        parse_scenario, SubmissionError,
    )

    payload = {"model_id": "model", "magnitude": 5., "longitude": 13.,
               "latitude": 46., "depth": 8.}
    products = [{"id": "a", "provider_id": "b", "imts": ["PGA"]}]
    assert parse_scenario({**payload, "ground_motion": products})[
        "ground_motion"] == products
    with pytest.raises(SubmissionError):
        parse_scenario({**payload, "ground_motion": "invalid"})
