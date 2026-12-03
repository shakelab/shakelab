"""Read published scientific products for the REST presentation layer."""

from __future__ import annotations

import re
from pathlib import Path
from zipfile import BadZipFile

from shakelab.engineering.shakescenario.ground_motion_products import CATALOG
from shakelab.engineering.shakescenario.model_revision import file_sha256

from .errors import confined_path, invalid_artifact, missing_artifact

_ID = re.compile(r"[A-Za-z0-9][A-Za-z0-9_-]{0,63}")
_SHA = re.compile(r"[a-f0-9]{64}")
_TYPE = "ShakeScenarioGroundMotionCatalog"
_FIELD_QUANTITIES = {"median", "sigma_ln", "tau_ln", "phi_ln"}


def read_catalog(repository, job_id: str) -> dict:
    """Return a lightweight catalog from a completed run, or an empty list."""
    root = repository._require_run_dir(job_id)
    manifest = repository._read_manifest(root)
    empty = {"type": _TYPE, "schema_version": "1.0.0", "products": []}
    if manifest.get("status") != "completed":
        return empty
    artifacts = manifest.get("artifacts", {})
    if not isinstance(artifacts, dict):
        raise invalid_artifact()
    if "ground_motion_catalog" not in artifacts:
        return empty
    # Products have one canonical location; never follow arbitrary paths.
    if artifacts["ground_motion_catalog"] != CATALOG:
        raise invalid_artifact()
    catalog = repository._read_json(confined_path(root, CATALOG))
    if (not isinstance(catalog, dict) or catalog.get("type") != _TYPE
            or catalog.get("schema_version") != "1.0.0"
            or not isinstance(catalog.get("products"), list)):
        raise invalid_artifact()
    seen = set()
    for entry in catalog["products"]:
        if not isinstance(entry, dict):
            raise invalid_artifact()
        key = entry.get("id")
        if (not isinstance(key, str) or not _ID.fullmatch(key)
                or key.casefold() in seen
                or entry.get("file") != key + ".npz"):
            raise invalid_artifact()
        seen.add(key.casefold())
        digest = entry.get("sha256")
        if not isinstance(digest, str) or not _SHA.fullmatch(digest):
            raise invalid_artifact()
        kind, origin = entry.get("kind"), entry.get("origin")
        expected = {"gmpe": "field", "shakemap": "field",
                    "imt": "observations"}
        if not isinstance(origin, str) or expected.get(origin) != kind:
            raise invalid_artifact()
        if kind not in ("field", "observations"):
            raise invalid_artifact()
        provider = entry.get("provider_id")
        if not isinstance(provider, str) or not provider:
            raise invalid_artifact()
        shape = entry.get("shape")
        if (not isinstance(shape, list) or not shape
                or any(type(n) is not int or n <= 0 for n in shape)):
            raise invalid_artifact()
        uncertainty = entry.get("uncertainty_kind")
        expected_uncertainty = {
            "gmpe": "gmpe_aleatory_ln", "shakemap": "shakemap_product_ln",
            "imt": "not_provided",
        }
        if uncertainty != expected_uncertainty[origin]:
            raise invalid_artifact()
        definitions = entry.get("imts")
        if not isinstance(definitions, dict) or not definitions:
            raise invalid_artifact()
        for imt, info in definitions.items():
            if (not isinstance(imt, str) or not imt
                    or not isinstance(info, dict)):
                raise invalid_artifact()
            unit = info.get("unit")
            if "unit" not in info or not isinstance(unit, str) or not unit:
                raise invalid_artifact()
            quantities = info.get("quantities")
            allowed = _FIELD_QUANTITIES if kind == "field" else {"values"}
            if (not isinstance(quantities, list) or not quantities
                    or any(not isinstance(q, str) or q not in allowed
                           for q in quantities)
                    or len(set(quantities)) != len(quantities)
                    or ("median" if kind == "field" else "values")
                    not in quantities):
                raise invalid_artifact()
        confined_path(root, str(Path(CATALOG).parent / entry["file"]))
    return catalog


def product_entry(repository, job_id, product_id):
    """Select an entry by its published ID, never by a supplied filename."""
    for entry in read_catalog(repository, job_id)["products"]:
        if entry["id"] == product_id:
            return entry
    raise missing_artifact()


def product_path(repository, job_id, entry):
    """Check archive confinement, presence and recorded content identity."""
    root = repository._require_run_dir(job_id)
    path = confined_path(root, str(Path(CATALOG).parent / entry["file"]))
    if not path.exists():
        raise missing_artifact()
    if not path.is_file():
        raise invalid_artifact()
    try:
        if file_sha256(path) != entry["sha256"]:
            raise invalid_artifact()
    except OSError as exc:
        raise invalid_artifact() from exc
    return path


def _load_product(repository, job_id, entry):
    from shakelab.groundmotion.fieldio import load_field, load_observations

    path = product_path(repository, job_id, entry)
    loader = load_field if entry["kind"] == "field" else load_observations
    try:
        product = loader(path)
        if (list(product.mesh.shape) != entry["shape"]
                or set(product.imts) != set(entry["imts"])
                or product.provenance.get("uncertainty_kind")
                != entry.get("uncertainty_kind")):
            raise invalid_artifact()
        for imt in product.imts:
            if product[imt].unit != entry["imts"][imt]["unit"]:
                raise invalid_artifact()
        return product
    except (OSError, ValueError, TypeError, KeyError, IndexError,
            EOFError, BadZipFile, OverflowError, AttributeError) as exc:
        raise invalid_artifact() from exc


def _json_values(array):
    """Convert C-order numeric arrays to strict JSON with null for NaN."""
    import numpy as np

    return [float(v) if np.isfinite(v) else None for v in array.ravel()]


def read_data(repository, job_id, product_id, imt, quantity):
    """Return one quantity, preserving node order and scientific units."""
    import numpy as np

    entry = product_entry(repository, job_id, product_id)
    if imt not in entry["imts"]:
        raise missing_artifact()
    definition = entry["imts"][imt]
    if quantity not in definition["quantities"]:
        raise missing_artifact()
    product = _load_product(repository, job_id, entry)
    values = getattr(product[imt], quantity, None)
    if values is None or values.shape != product.mesh.shape:
        raise invalid_artifact()
    lon, lat, _ = product.mesh.to_arrays()
    result = {
        "id": product_id, "kind": entry["kind"], "origin": entry["origin"],
        "provider_id": entry["provider_id"], "imt": imt,
        "quantity": quantity, "shape": entry["shape"], "order": "C",
        "unit": ("ln(IM)" if quantity in {"sigma_ln", "tau_ln", "phi_ln"}
                 else definition["unit"]),
        "uncertainty_kind": entry["uncertainty_kind"],
        "values": _json_values(values),
    }
    if entry["origin"] == "gmpe":
        provenance = product.provenance
        vertices = provenance.get("rupture_vertices")
        if vertices is not None:
            try:
                vertices = np.asarray(vertices, dtype=float)
                if (vertices.shape != (4, 3)
                        or not np.isfinite(vertices).all()):
                    raise invalid_artifact()
                vertices = vertices.tolist()
            except (TypeError, ValueError, OverflowError) as exc:
                raise invalid_artifact() from exc
        result["source_geometry"] = provenance.get("source_geometry")
        result["rupture_vertices"] = vertices
    if entry["kind"] == "observations":
        result["type"] = "station_points"
        result["station_codes"] = list(product.station_codes)
    elif (lon.ndim == 2 and np.array_equal(
        lon, np.broadcast_to(lon[0, :], lon.shape)
    ) and np.array_equal(lat, np.broadcast_to(lat[:, :1], lat.shape))
            and np.all(np.diff(lon[0, :]) > 0)
            and np.all(np.diff(lat[:, 0]) > 0)):
        result.update({
            "type": "regular_grid",
            "longitude": _json_values(lon[0, :]),
            "latitude": _json_values(lat[:, 0]),
        })
        return result
    else:
        result["type"] = "field_points"
    result.update({
        "longitude": _json_values(lon),
        "latitude": _json_values(lat),
    })
    return result


def point_geojson(data):
    """Export station observations or scattered field nodes as points."""
    if data["type"] not in ("station_points", "field_points"):
        raise missing_artifact()
    features = []
    stations = data.get("station_codes")
    for index, (lon, lat, value) in enumerate(zip(
        data["longitude"], data["latitude"], data["values"],
    )):
        properties = {
            "value": value, "imt": data["imt"], "unit": data["unit"],
            "quantity": data["quantity"], "provider_id": data["provider_id"],
            "kind": data["kind"], "origin": data["origin"],
            "uncertainty_kind": data["uncertainty_kind"],
            "node_index": index,
        }
        if stations is not None:
            properties["station_code"] = stations[index]
        features.append({
            "type": "Feature",
            "geometry": {"type": "Point", "coordinates": [lon, lat]},
            "properties": properties,
        })
    return {"type": "FeatureCollection", "features": features}
