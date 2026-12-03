"""Optional scientific ground-motion products for scenario runs."""

from __future__ import annotations

import json
import math
import re
from pathlib import Path
from typing import Any

from shakelab.engineering.shakescenario.model_revision import file_sha256

CATALOG = "results/ground_motion/catalog.json"
_ID = re.compile(r"[A-Za-z0-9][A-Za-z0-9_-]{0,63}")
_DEFAULT_LIMITS = {
    "max_products": 8,
    "max_imts": 16,
    "max_nodes": 250_000,
    "max_node_imts": 1_000_000,
}


def product_limits(server: dict) -> dict:
    """Resolve positive integer server limits for optional products."""
    configured = server.get("ground_motion_limits", {})
    if not isinstance(configured, dict):
        raise ValueError("ground_motion_limits must be an object.")
    if set(configured) - set(_DEFAULT_LIMITS):
        raise ValueError("Unknown ground_motion_limits key.")
    limits = {**_DEFAULT_LIMITS, **configured}
    for key, value in limits.items():
        if type(value) is not int or value <= 0:
            raise ValueError(f"{key} must be a positive integer.")
    return limits


def _object(value, allowed, name):
    if not isinstance(value, dict) or set(value) - set(allowed):
        raise ValueError(f"Invalid {name} object or unknown key.")
    return value


def _number(value, name):
    if type(value) not in (int, float):
        raise ValueError(f"{name} must be a finite number.")
    try:
        number = float(value)
    except OverflowError as exc:
        raise ValueError(f"{name} must be a finite number.") from exc
    if not math.isfinite(number):
        raise ValueError(f"{name} must be a finite number.")
    return number


def _bounds(mesh, exposure):
    if "bounds" in mesh:
        if "domain" in mesh or "margin_deg" in mesh:
            raise ValueError("Explicit bounds cannot have domain/margin.")
        raw = mesh["bounds"]
        if not isinstance(raw, list) or len(raw) != 4:
            raise ValueError("bounds must be [west, south, east, north].")
        bounds = [_number(value, "bounds") for value in raw]
    elif mesh.get("domain") == "model_extent":
        margin = _number(mesh.get("margin_deg", 0), "margin_deg")
        if margin < 0:
            raise ValueError("margin_deg must be nonnegative.")
        locations = [asset.reference_location for asset in exposure.assets]
        if not locations:
            raise ValueError("Cannot derive bounds from empty exposure.")
        lon = [_number(p["longitude"], "longitude") for p in locations]
        lat = [_number(p["latitude"], "latitude") for p in locations]
        bounds = [min(lon) - margin, min(lat) - margin,
                  max(lon) + margin, max(lat) + margin]
    else:
        raise ValueError("Specify bounds or domain='model_extent'.")
    west, south, east, north = bounds
    if not (-180 <= west < east <= 180 and -90 <= south < north <= 90):
        raise ValueError("Invalid regional bounds (no antimeridian).")
    if east - west > 180:
        raise ValueError("Regional longitude span must not exceed 180 degrees.")
    return bounds


def _node_bound(bounds, spacing, maximum):
    """Conservative pre-allocation bound, including endpoint tolerance."""
    west, south, east, north = bounds
    spans = ((east - west) / spacing, (north - south) / spacing)
    if any(not math.isfinite(n) or n > maximum for n in spans):
        raise ValueError("Ground-motion grid exceeds max_nodes.")
    nx, ny = (math.ceil(n + 1e-9) + 1 for n in spans)
    if nx * ny > maximum:
        raise ValueError("Ground-motion grid exceeds max_nodes.")
    return nx * ny


def normalize_products(output: Any, model, limits: dict) -> list[dict]:
    """Validate requests and resolve regional domains before allocation.

    The selected model owns all scientific provider configurations.
    Native product availability and scientific evaluation are checked
    during the job using the existing provider APIs.
    """
    if not isinstance(output, dict):
        raise ValueError("output must be an object.")
    requests = output.get("ground_motion", [])
    if not isinstance(requests, list):
        raise ValueError("output.ground_motion must be a list.")
    if len(requests) > limits["max_products"]:
        raise ValueError("Too many ground-motion products.")
    normalized = []
    ids = set()
    budget = 0
    for request in requests:
        item = _object(request, {
            "id", "provider_id", "imts", "mesh", "site",
        }, "ground-motion product")
        key = item.get("id")
        if not isinstance(key, str) or not _ID.fullmatch(key):
            raise ValueError("Invalid ground-motion product id.")
        if key.casefold() in ids:
            raise ValueError("Duplicate ground-motion product id.")
        ids.add(key.casefold())
        provider_id = item.get("provider_id")
        if not isinstance(provider_id, str) or not provider_id:
            raise ValueError("provider_id must be a nonempty string.")
        try:
            config = model.ground_motion.provider_config(provider_id)
        except KeyError as exc:
            raise ValueError(f"Unknown provider {provider_id!r}.") from exc
        imts = item.get("imts")
        if (not isinstance(imts, list) or not imts
                or len(imts) > limits["max_imts"]
                or any(not isinstance(i, str) or not i.strip()
                       or len(i) > 64 for i in imts)):
            raise ValueError("Invalid or excessive ground-motion IMTs.")
        if len(set(imts)) != len(imts):
            raise ValueError("Duplicate ground-motion IMTs.")
        result = {"id": key, "provider_id": provider_id, "imts": imts}
        if config.provider == "gmpe":
            mesh = _object(item.get("mesh"), {
                "type", "bounds", "domain", "margin_deg", "spacing_deg",
            }, "mesh")
            if mesh.get("type") != "regular":
                raise ValueError("Only regular geographic meshes supported.")
            bounds = _bounds(mesh, model.exposure)
            spacing = _number(mesh.get("spacing_deg"), "spacing_deg")
            if spacing <= 0:
                raise ValueError("spacing_deg must be positive.")
            nodes = _node_bound(bounds, spacing, limits["max_nodes"])
            budget += nodes * len(imts)
            if budget > limits["max_node_imts"]:
                raise ValueError("Ground-motion request exceeds node budget.")
            site = _object(item.get("site", {"type": "constant"}), {
                "type", "parameters", "elevation_m",
            }, "site")
            if site.get("type") != "constant":
                raise ValueError("Only constant site parameters supported.")
            parameters = _object(site.get("parameters", {}), {
                "vs30", "vs30measured", "is_measured", "z1pt0", "z2pt5",
            }, "site parameters")
            if "is_measured" in parameters and "vs30measured" in parameters:
                raise ValueError("Duplicate Vs30 measurement flag.")
            for name, value in parameters.items():
                if name in ("is_measured", "vs30measured"):
                    if type(value) is not bool:
                        raise ValueError(f"{name} must be boolean.")
                    continue
                number = _number(value, name)
                if number < 0 or (name == "vs30" and number == 0):
                    raise ValueError(f"Invalid site parameter {name}.")
            elevation = _number(site.get("elevation_m", 0), "elevation_m")
            result["mesh"] = {
                "type": "regular", "bounds": bounds, "spacing_deg": spacing,
            }
            result["site"] = {
                "type": "constant", "parameters": dict(parameters),
                "elevation_m": elevation,
            }
        elif config.provider in ("shakemap", "imt"):
            if "mesh" in item or "site" in item:
                raise ValueError("Imported products use native sites.")
            if config.provider == "shakemap" and any(
                i.strip().upper() == "MMI" for i in imts
            ):
                raise ValueError("MMI is not a lognormal field.")
        else:
            raise ValueError(f"Unsupported field provider {config.provider!r}.")
        normalized.append(result)
    return normalized


def generate_products(requests, runtime, job_dir: Path, limits: dict) -> str:
    """Archive requested products; return the run-relative catalog path.

    No catalog is published until every requested product succeeds.
    Native imported products reuse the impact provider and its cache.
    """
    import numpy as np

    from shakelab.groundmotion.field import compute_field, field_from_shakemap
    from shakelab.groundmotion.fieldio import save_field, save_observations
    from shakelab.groundmotion.observations import read_imt_points
    from shakelab.groundmotion.providers import GroundMotionProvider
    from shakelab.libutils.geodeticN import WgsMesh, mesh_cartesian
    from shakelab.site import SiteCollection

    catalog_path = job_dir / CATALOG
    catalog_path.parent.mkdir(exist_ok=False)
    entries = []
    gmpe_providers = {}
    total = 0
    for request in requests:
        key = request["id"]
        provider_id = request["provider_id"]
        config = runtime.model.provider_config(provider_id)
        imts = request["imts"]
        backend = config.provider
        if backend == "gmpe":
            # Keep impact traces separate and avoid per-node trace records.
            if provider_id not in gmpe_providers:
                options = dict(config.config)
                options["record_source_trace"] = False
                gmpe_providers[provider_id] = GroundMotionProvider.from_id(
                    "gmpe", config=options,
                )
            mesh_cfg = request["mesh"]
            west, south, east, north = mesh_cfg["bounds"]
            step = mesh_cfg["spacing_deg"]
            remaining = min(limits["max_nodes"],
                            (limits["max_node_imts"] - total) // len(imts))
            _node_bound(mesh_cfg["bounds"], step, remaining)
            mesh = mesh_cartesian(west, east, south, north, step, step)
            site = request["site"]
            lon, lat, _ = mesh.to_arrays()
            mesh = WgsMesh.from_arrays(lon, lat, site["elevation_m"])
            parameters = runtime.field_site_parameters(
                provider_id, site["parameters"],
            )
            if "vs30" in parameters and _number(
                parameters["vs30"], "vs30",
            ) <= 0:
                raise ValueError("vs30 must be positive.")
            for name, value in parameters.items():
                if type(value) not in (int, float, bool, str):
                    raise ValueError(f"Nonconstant site parameter {name}.")
            product = compute_field(
                runtime.event, SiteCollection(mesh, parameters),
                gmpe_providers[provider_id], imts,
            )
        elif backend == "shakemap":
            product = field_from_shakemap(
                runtime.event, runtime.provider(provider_id), imts,
            )
        elif backend == "imt":
            product = read_imt_points(
                runtime.event, runtime.provider(provider_id), imts,
            )
        else:
            raise ValueError(f"Unsupported field provider {backend!r}.")

        nodes = product.mesh.size
        total += nodes * len(product.imts)
        if nodes > limits["max_nodes"] or total > limits["max_node_imts"]:
            raise ValueError("Ground-motion product exceeds node budget.")
        filename = key + ".npz"
        path = catalog_path.parent / filename
        if backend == "imt":
            save_observations(product, path)
            kind = "observations"
        else:
            save_field(product, path)
            kind = "field"
        definitions = {}
        for imt in product.imts:
            layer = product[imt]
            if kind == "observations":
                quantities = ["values"]
            else:
                quantities = ["median"]
                if layer.sigma_valid.any():
                    quantities.append("sigma_ln")
                for name in ("tau_ln", "phi_ln"):
                    value = getattr(layer, name)
                    if value is not None and np.isfinite(value).any():
                        quantities.append(name)
            definitions[imt] = {"unit": layer.unit, "quantities": quantities}
        entries.append({
            "id": key,
            "kind": kind,
            "origin": backend,
            "provider_id": provider_id,
            "file": filename,
            "sha256": file_sha256(path),
            "shape": list(product.mesh.shape),
            "imts": definitions,
            "uncertainty_kind": product.provenance["uncertainty_kind"],
        })
    catalog = {
        "type": "ShakeScenarioGroundMotionCatalog",
        "schema_version": "1.0.0",
        "products": entries,
    }
    catalog_path.write_text(
        json.dumps(catalog, indent=2, allow_nan=False), encoding="utf-8",
    )
    return CATALOG
