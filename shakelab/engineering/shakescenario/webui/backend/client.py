# ****************************************************************************
# Copyright (C) 2019-2026, ShakeLab Developers.
# ****************************************************************************
"""
ShakeScenario client wrapper.

This module provides a lightweight adapter between the WebUI backend and the
ShakeScenario client library.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

from shakelab.engineering.shakescenario.shakeclient import ShakeScenarioClient

from .config import WebUIConfig


class Client:
    """Wrapper around the ShakeScenario client."""

    def __init__(self, config: WebUIConfig) -> None:
        self._client = ShakeScenarioClient(
            host=config.server_host,
            port=config.server_port,
            timeout=config.server_timeout,
        )

    def ping(self) -> dict[str, Any]:
        """Ping the ShakeScenario server."""
        return self._client.ping()

    def list_models(self) -> dict[str, Any]:
        """Return the registered exposure models."""
        return self._client.models_list(include_capabilities=True)

    def model_catalog(self) -> dict[str, Any]:
        return self._client.models_list(include_archived=True)

    def import_model(self, model_id: str, path: Path, token: str):
        return self._client.models_import(model_id, path, token=token)

    def archive_model(self, model_id: str, token: str, *, archived: bool):
        return self._client.models_archive(
            model_id, token=token, archived=archived,
        )

    def inspect_model(self, model_id: str) -> dict[str, Any]:
        """Inspect a model through the calculation service."""
        return self._client.models_inspect(model_id)

    def list_jobs(self) -> dict[int, dict[str, Any]]:
        """Fetch all job records using the existing paginated TCP API."""
        jobs = {}
        limit = 500
        offset = 0
        while True:
            result = self._client.list_jobs(limit=limit, offset=offset)
            page = result.get("jobs")
            if not isinstance(page, list) or len(page) > limit:
                raise ValueError("Invalid job list response.")
            for job in page:
                job_id = job.get("id") if isinstance(job, dict) else None
                if type(job_id) is not int or not 0 < job_id <= 2**63 - 1:
                    raise ValueError("Invalid job ID in list response.")
                jobs[job_id] = job
            if len(page) < limit:
                return jobs
            offset += len(page)

    def get_job(self, job_id: int) -> dict[str, Any]:
        """Retrieve one job from the TCP service."""
        job = self._client.get_job(job_id)
        if job.get("id") != job_id:
            raise ValueError("Unexpected job ID in server response.")
        return job

    def delete_job(self, job_id: int) -> dict[str, Any]:
        """Delete a terminal job and its artifacts through the server."""
        return self._client.delete_job(job_id, purge=True)

    def submit(
        self,
        *,
        model_id: str,
        magnitude: float,
        longitude: float,
        latitude: float,
        depth: float,
        tag: str | None = None,
        origin_time: str | None = None,
        event_id: str | None = None,
        source_geometry: str | None = None,
        source_parameters: dict[str, float] | None = None,
        shakemap: Path | None = None,
        imt_file: Path | None = None,
        ground_motion: list[dict[str, Any]] | None = None,
    ) -> dict[str, Any]:
        """Submit a scenario; depth is in km, positive downward."""
        optional = {
            "event_id": event_id,
            "source_geometry": source_geometry,
            "source_parameters": source_parameters,
            "shakemap": shakemap,
            "imt_file": imt_file,
            "ground_motion": ground_motion,
        }
        return self._client.submit_scenario(
            tag=tag,
            model_id=model_id,
            origin_time=origin_time,
            magnitude=magnitude,
            longitude=longitude,
            latitude=latitude,
            depth_km=depth,
            **{key: value for key, value in optional.items()
               if value is not None},
        )
