"""Regression tests for server job lifecycle operations."""

from threading import Event
from types import SimpleNamespace

import pytest

from shakelab.engineering.shakescenario import shakeserver
from shakelab.engineering.shakescenario.database import JobDatabase
from shakelab.engineering.shakescenario.models import JobStatus


@pytest.fixture
def server(tmp_path):
    db = JobDatabase(tmp_path / "jobs.db")
    db.initialize()
    config = SimpleNamespace(
        paths=SimpleNamespace(model_root=tmp_path),
    )
    service = shakeserver.ShakeScenarioServer(
        "127.0.0.1", 0, db, tmp_path / "runs", config, workers=1,
    )
    try:
        yield service
    finally:
        service._executor.shutdown(wait=True)


def make_job(server):
    params = {"models": {"model_id": "test"}, "scenario": {}}
    job_id = server._db.create_job(params)
    folder = server._job_dir(job_id)
    folder.mkdir()
    return job_id, params, folder


@pytest.mark.parametrize("status", [JobStatus.QUEUED, JobStatus.RUNNING])
@pytest.mark.parametrize("purge", [False, True])
def test_delete_rejects_active_job(server, status, purge):
    job_id, _, folder = make_job(server)
    server._db.update_status(job_id, status)
    with pytest.raises(ValueError, match="active job"):
        server._op_delete({"job_id": job_id, "purge": purge})
    assert server._db.get_job(job_id)["status"] == status.value
    assert folder.is_dir()


@pytest.mark.parametrize(
    "status", [JobStatus.COMPLETED, JobStatus.FAILED, JobStatus.CANCELED],
)
@pytest.mark.parametrize("purge", [False, True])
def test_delete_terminal_job(server, status, purge):
    job_id, _, folder = make_job(server)
    server._db.update_status(job_id, status)
    result = server._op_delete({"job_id": job_id, "purge": purge})
    assert result["deleted"] is True
    assert result["purged"] is purge
    assert server._db.get_job(job_id) is None
    assert folder.exists() is not purge


def test_purge_failure_retains_database_record(server, monkeypatch):
    job_id, _, folder = make_job(server)
    server._db.update_status(job_id, JobStatus.COMPLETED)

    def fail(_job_id):
        raise OSError("permission denied")

    monkeypatch.setattr(server, "_remove_job_dir", fail)
    with pytest.raises(OSError, match="permission denied"):
        server._op_delete({"job_id": job_id, "purge": True})
    assert server._db.get_job(job_id)["status"] == "completed"
    assert folder.exists()


@pytest.mark.parametrize("status", [JobStatus.QUEUED, JobStatus.RUNNING])
@pytest.mark.parametrize("purge", [False, True])
def test_reset_rejects_active_jobs(server, status, purge):
    job_id, _, folder = make_job(server)
    server._db.update_status(job_id, status)
    with pytest.raises(ValueError, match="jobs are active"):
        server._op_reset({"confirm": True, "purge": purge})
    assert server._db.get_job(job_id)["status"] == status.value
    assert folder.exists()


def test_cancel_before_worker_claim(server):
    job_id, params, folder = make_job(server)
    result = server._op_cancel({"job_id": job_id})
    assert result["status"] == "canceled"
    server._run_job(job_id, params, folder, server._job_generation)
    assert server._db.get_job(job_id)["status"] == "canceled"
    assert not list(folder.iterdir())


def test_running_worker_blocks_delete_and_reset(server, monkeypatch):
    job_id, params, folder = make_job(server)
    started = Event()
    release = Event()

    def fail_after_release(*args):
        started.set()
        if not release.wait(5):
            raise RuntimeError("test worker timed out")
        raise ValueError("test calculation failure")

    monkeypatch.setattr(shakeserver, "load_model", fail_after_release)
    future = server._executor.submit(
        server._run_job, job_id, params, folder, server._job_generation,
    )
    try:
        assert started.wait(5)
        assert server._op_cancel({"job_id": job_id})["status"] == "running"
        with pytest.raises(ValueError, match="active job"):
            server._op_delete({"job_id": job_id, "purge": True})
        with pytest.raises(ValueError, match="jobs are active"):
            server._op_reset({"confirm": True, "purge": True})
        assert folder.exists()
    finally:
        release.set()
        future.result(timeout=5)

    job = server._db.get_job(job_id)
    assert job["status"] == "failed"
    assert job["error"] == "test calculation failure"
    assert (folder / "manifest.json").is_file()
    assert server._op_delete({"job_id": job_id, "purge": True})["purged"]


def test_stale_worker_cannot_claim_reused_id(server):
    old_id, old_params, old_folder = make_job(server)
    generation = server._job_generation
    server._op_cancel({"job_id": old_id})
    server._op_reset({"confirm": True, "purge": True})
    new_id, _, new_folder = make_job(server)
    assert old_id == new_id
    server._run_job(old_id, old_params, old_folder, generation)
    assert server._db.get_job(new_id)["status"] == "queued"
    assert not list(new_folder.iterdir())
