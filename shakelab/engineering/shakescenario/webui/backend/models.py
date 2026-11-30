"""Data models for the ShakeScenario WebUI backend."""

from __future__ import annotations

import re
from dataclasses import dataclass, field
from typing import Any


JsonDict = dict[str, Any]


def parse_run_id(run_id: str) -> int:
    """Convert a canonical run directory name to a SQLite job ID."""
    if not re.fullmatch(r"job_[0-9]{6,19}", run_id):
        raise ValueError("Invalid run identifier.")
    job_id = int(run_id[4:])
    if not 0 < job_id <= 2**63 - 1 or run_id != f"job_{job_id:06d}":
        raise ValueError("Invalid run identifier.")
    return job_id


@dataclass(frozen=True)
class EventInfo:
    """Earthquake source information associated with a scenario run."""

    origin_time: str | None = None
    magnitude: float | None = None
    depth_km: float | None = None
    latitude: float | None = None
    longitude: float | None = None
    place: str | None = None
    event_id: str | None = None
    source_geometry: str | None = None
    source_parameters: JsonDict = field(default_factory=dict)

    def to_dict(self) -> JsonDict:
        """Return a JSON-serializable representation."""
        return {
            "origin_time": self.origin_time,
            "magnitude": self.magnitude,
            "depth_km": self.depth_km,
            "latitude": self.latitude,
            "longitude": self.longitude,
            "place": self.place,
            "event_id": self.event_id,
            "source_geometry": self.source_geometry,
            "source_parameters": self.source_parameters,
        }


@dataclass(frozen=True)
class ScenarioRun:
    """Summary information for a calculated ShakeScenario run."""

    job_id: str
    status: str = "unknown"
    model_id: str | None = None
    event: EventInfo = field(default_factory=EventInfo)
    created_at: str | None = None
    completed_at: str | None = None
    has_error: bool = False
    error: JsonDict | None = None
    status_source: str = "unknown"
    registered: bool | None = None
    has_run_directory: bool = False

    def to_dict(self) -> JsonDict:
        """Return a JSON-serializable representation."""
        return {
            "job_id": self.job_id,
            "status": self.status,
            "model_id": self.model_id,
            "event": self.event.to_dict(),
            "created_at": self.created_at,
            "completed_at": self.completed_at,
            "has_error": self.has_error,
            "error": self.error,
            "status_source": self.status_source,
            "registered": self.registered,
            "has_run_directory": self.has_run_directory,
        }


@dataclass(frozen=True)
class ResultLayer:
    """Description of an available result layer."""

    name: str
    layer_type: str = "geojson"
    path: str | None = None
    title: str | None = None

    def to_dict(self) -> JsonDict:
        """Return a JSON-serializable representation."""
        return {
            "name": self.name,
            "type": self.layer_type,
            "path": self.path,
            "title": self.title,
        }


@dataclass(frozen=True)
class AssetImpact:
    """Asset-level impact summary."""

    name: str | None = None
    asset_id: str | None = None
    damaged_buildings: float | int | None = None
    d4_d5: float | int | None = None
    pga: float | None = None
    intensity: str | float | None = None
    raw: JsonDict = field(default_factory=dict)

    def to_dict(self) -> JsonDict:
        """Return a JSON-serializable representation."""
        data = dict(self.raw)

        data.update({
            "name": self.name,
            "asset_id": self.asset_id,
            "damaged_buildings": self.damaged_buildings,
            "d4_d5": self.d4_d5,
            "pga": self.pga,
            "intensity": self.intensity,
        })

        return data