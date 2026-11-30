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
def client(tmp_path: Path):
    """Create a Flask client backed by an isolated temporary archive."""
    (tmp_path / "runs").mkdir()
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
            args=(receiver, None),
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
