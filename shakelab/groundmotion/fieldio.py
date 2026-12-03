"""Versioned NPZ persistence for standalone ground-motion products."""

from __future__ import annotations

from collections.abc import Mapping
from datetime import datetime
import json
import math
import os
from pathlib import Path
from tempfile import NamedTemporaryFile

import numpy as np

from shakelab import __version__
from shakelab.groundmotion.field import GroundMotionField
from shakelab.groundmotion.observations import (
    GroundMotionObservations, ObservationLayer,
)
from shakelab.groundmotion.providers import ScenarioEvent
from shakelab.groundmotion.results import GroundMotionLayer
from shakelab.libutils.geodeticN import WgsMesh, WgsPoint
from shakelab.libutils.timeN import Date
from shakelab.site import SiteCollection


SCHEMA = "ShakeLabGroundMotion"
SCHEMA_VERSION = "1.0.0"


def _encode(value, arrays):
    """Encode metadata without pickle or nonstandard JSON numbers."""
    if isinstance(value, np.ndarray):
        if value.dtype.kind not in "biufU":
            raise TypeError(f"Unsupported array dtype: {value.dtype}.")
        name = f"array_{len(arrays):06d}"
        arrays[name] = np.array(value, copy=True, order="C")
        return {"type": "array", "value": name}
    if isinstance(value, np.generic):
        return _encode(value.item(), arrays)
    if value is None or isinstance(value, (str, bool, int)):
        return value
    if isinstance(value, float):
        if math.isfinite(value):
            return value
        return {"type": "float", "value": str(value)}
    if isinstance(value, Date):
        return {"type": "date", "value": value.to_iso8601(precision=9)}
    if isinstance(value, datetime):
        return {"type": "datetime", "value": value.isoformat()}
    if isinstance(value, Mapping):
        if not all(isinstance(key, str) for key in value):
            raise TypeError("Metadata mapping keys must be strings.")
        return {"type": "mapping", "value": {
            key: _encode(item, arrays) for key, item in value.items()
        }}
    if isinstance(value, (list, tuple)):
        return {
            "type": "tuple" if isinstance(value, tuple) else "list",
            "value": [_encode(item, arrays) for item in value],
        }
    raise TypeError(f"Unsupported metadata type: {type(value).__name__}.")


def _decode(value, archive, used):
    """Decode only explicitly supported value types."""
    if not isinstance(value, dict):
        if value is None or isinstance(value, (str, bool, int, float)):
            return value
        raise ValueError("Invalid archive metadata value.")
    kind = value["type"]
    payload = value["value"]
    if kind == "array":
        if payload == "metadata" or payload in used:
            raise ValueError("Invalid or repeated array reference.")
        array = archive[payload]
        if array.dtype.kind not in "biufU":
            raise ValueError("Unsupported archive array dtype.")
        used.add(payload)
        return array
    if kind == "float":
        if payload not in {"nan", "inf", "-inf"}:
            raise ValueError("Invalid special floating-point value.")
        return float(payload)
    if kind == "date":
        return Date.from_iso8601(payload)
    if kind == "datetime":
        return datetime.fromisoformat(payload)
    if kind == "mapping":
        return {
            key: _decode(item, archive, used)
            for key, item in payload.items()
        }
    if kind in {"list", "tuple"}:
        items = [_decode(item, archive, used) for item in payload]
        return tuple(items) if kind == "tuple" else items
    raise ValueError(f"Unknown metadata type: {kind!r}.")


def _event_data(event):
    return {
        "magnitude": event.magnitude,
        "hypocentre": (
            event.longitude, event.latitude, event.hypocentre.elevation,
        ),
        "origin_time": event.origin_time,
        "source_parameters": event.source_parameters,
        "event_id": event.event_id,
        "magnitude_type": event.magnitude_type,
        "source_geometry": event.source_geometry,
    }


def _restore_event(data):
    data = dict(data)
    data["hypocentre"] = WgsPoint(*data["hypocentre"])
    return ScenarioEvent(**data)


def _write(path, kind, payload, *, overwrite):
    path = Path(path)
    if path.suffix.lower() != ".npz":
        raise ValueError("Ground-motion archive must have an .npz suffix.")
    arrays = {}
    document = {
        "schema": SCHEMA, "schema_version": SCHEMA_VERSION,
        "kind": kind, "shakelab_version": __version__,
        "payload": _encode(payload, arrays),
    }
    encoded = json.dumps(
        document, ensure_ascii=False, allow_nan=False, separators=(",", ":"),
    ).encode("utf-8")
    arrays["metadata"] = np.frombuffer(encoded, dtype=np.uint8)
    # Write a complete temporary archive before publishing it.
    tmp = None
    try:
        with NamedTemporaryFile(
            dir=path.parent, prefix=f".{path.name}.", delete=False,
        ) as stream:
            tmp = Path(stream.name)
            np.savez_compressed(stream, **arrays)
        if overwrite:
            os.replace(tmp, path)
        else:
            # Atomically reject an existing destination.
            os.link(tmp, path)
    finally:
        if tmp is not None:
            tmp.unlink(missing_ok=True)
    return path


def _read(path, expected_kind):
    with np.load(path, allow_pickle=False) as archive:
        if len(set(archive.files)) != len(archive.files):
            raise ValueError("Duplicate archive entries.")
        raw = archive["metadata"]
        if raw.dtype != np.uint8 or raw.ndim != 1:
            raise ValueError("Invalid archive metadata encoding.")
        document = json.loads(raw.tobytes().decode("utf-8"))
        if document.get("schema") != SCHEMA:
            raise ValueError("Unsupported ground-motion archive schema.")
        if document.get("schema_version") != SCHEMA_VERSION:
            raise ValueError("Unsupported ground-motion archive version.")
        if document.get("kind") != expected_kind:
            raise ValueError(f"Expected a {expected_kind} archive.")
        used = {"metadata"}
        payload = _decode(document["payload"], archive, used)
        if used != set(archive.files):
            raise ValueError("Archive contains unreferenced arrays.")
    return payload


def save_field(field: GroundMotionField, path, *, overwrite=False):
    """Save a field to a self-contained, versioned compressed NPZ archive.

    Coordinates, site parameters, IMT layers and provenance retain their
    shapes and types. Existing files are not overwritten by default.
    """
    if not isinstance(field, GroundMotionField):
        raise TypeError("Expected a GroundMotionField.")
    return _write(path, "field", {
        "event": _event_data(field.event),
        "coordinates": field.mesh.to_arrays(),
        "shape": field.mesh.shape,
        "site_parameters": field.sites.to_parameters(),
        "layers": [
            {
                "imt": layer.imt, "unit": layer.unit,
                "median": layer.median, "sigma_ln": layer.sigma_ln,
                "tau_ln": layer.tau_ln, "phi_ln": layer.phi_ln,
            }
            for layer in field.layers.values()
        ],
        "provenance": field.provenance,
    }, overwrite=overwrite)


def _restore_mesh(payload):
    mesh = WgsMesh.from_arrays(*payload["coordinates"])
    if mesh.shape != tuple(payload["shape"]):
        raise ValueError("Archive mesh shape is inconsistent.")
    return mesh


def load_field(path) -> GroundMotionField:
    """Load a field archive without executing arbitrary Python objects."""
    payload = _read(path, "field")
    mesh = _restore_mesh(payload)
    layers = {}
    for item in payload["layers"]:
        layer = GroundMotionLayer(**item)
        if layer.imt in layers:
            raise ValueError("Duplicate IMT layer in archive.")
        layers[layer.imt] = layer
    return GroundMotionField(
        _restore_event(payload["event"]),
        SiteCollection(mesh, payload["site_parameters"]),
        layers, payload["provenance"],
    )


def save_observations(
    observations: GroundMotionObservations, path, *, overwrite=False,
):
    """Save station values separately from probabilistic field medians."""
    if not isinstance(observations, GroundMotionObservations):
        raise TypeError("Expected GroundMotionObservations.")
    return _write(path, "observations", {
        "event": _event_data(observations.event),
        "coordinates": observations.mesh.to_arrays(),
        "shape": observations.mesh.shape,
        "station_codes": observations.station_codes,
        "layers": [
            {"imt": layer.imt, "unit": layer.unit, "values": layer.values}
            for layer in observations.layers.values()
        ],
        "provenance": observations.provenance,
    }, overwrite=overwrite)


def load_observations(path) -> GroundMotionObservations:
    """Load a station IMT archive, retaining station identity and order."""
    payload = _read(path, "observations")
    layers = {}
    for item in payload["layers"]:
        layer = ObservationLayer(**item)
        if layer.imt in layers:
            raise ValueError("Duplicate observation layer in archive.")
        layers[layer.imt] = layer
    return GroundMotionObservations(
        _restore_event(payload["event"]), _restore_mesh(payload),
        payload["station_codes"], layers, payload["provenance"],
    )
