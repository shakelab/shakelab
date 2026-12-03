# ****************************************************************************
# Copyright (C) 2019-2026, ShakeLab Developers.
# This file is part of ShakeLab.
#
# ShakeLab is free software: you can redistribute it and/or modify
# it under the terms of the GNU Lesser General Public License as
# published by the Free Software Foundation, either version 3 of the
# License, or (at your option) any later version.
#
# ShakeLab is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
# GNU Lesser General Public License for more details.
#
# You should have received a copy of the GNU Lesser General Public License
# with this download. If not, see <http://www.gnu.org/licenses/>
# ****************************************************************************
"""Build application GeoJSON from canonical impact results."""

from __future__ import annotations

from copy import deepcopy
from math import isfinite
from typing import Any


def _number(value: Any) -> bool:
    try:
        return type(value) in (float, int) and isfinite(value)
    except OverflowError:
        return False


def _position(value: Any) -> bool:
    return (
        isinstance(value, (list, tuple)) and len(value) in (2, 3)
        and all(_number(coordinate) for coordinate in value)
        and -180 <= value[0] <= 180 and -90 <= value[1] <= 90
    )


def _polygon(value: Any) -> bool:
    return isinstance(value, list) and bool(value) and all(
        isinstance(ring, list) and len(ring) >= 4
        and all(_position(point) for point in ring)
        and ring[0] == ring[-1] for ring in value
    )


def _validate_geometry(geometry: Any) -> None:
    if not isinstance(geometry, dict):
        raise ValueError("Invalid asset geometry.")
    kind = geometry.get("type")
    coordinates = geometry.get("coordinates")
    valid = (
        (kind == "Point" and _position(coordinates))
        or (kind == "Polygon" and _polygon(coordinates))
        or (kind == "MultiPolygon" and isinstance(coordinates, list)
            and bool(coordinates) and all(_polygon(p) for p in coordinates))
    )
    if not valid:
        raise ValueError("Invalid asset geometry coordinates or type.")


def asset_properties(
    asset: dict[str, Any], *, include_typologies: bool = True,
) -> dict[str, Any]:
    """Keep canonical scientific fields without flattened damage aliases."""
    return deepcopy({
        key: value for key, value in asset.items()
        if include_typologies or key != "typologies"
    })


def _geometry_index(
    collection: dict[str, Any], keys: tuple[str, ...],
) -> dict[str, dict[str, Any]]:
    if (not isinstance(collection, dict)
            or collection.get("type") != "FeatureCollection"
            or not isinstance(collection.get("features"), list)):
        raise ValueError("Invalid geometry FeatureCollection.")
    index = {}
    for feature in collection["features"]:
        if not isinstance(feature, dict) or feature.get("type") != "Feature":
            raise ValueError("Invalid geometry feature.")
        props = feature.get("properties")
        if props is not None and not isinstance(props, dict):
            raise ValueError("Invalid geometry properties.")
        props = props or {}
        identifier = next(
            (props[key] for key in keys if props.get(key) is not None),
            feature.get("id"),
        )
        if identifier is None:
            raise ValueError("Geometry without an asset identifier.")
        if isinstance(identifier, float) and identifier.is_integer():
            identifier = int(identifier)
        key = str(identifier)
        if key in index:
            raise ValueError(f"Duplicate geometry for asset {key!r}.")
        if feature.get("geometry") is not None:
            _validate_geometry(feature["geometry"])
        index[key] = feature
    return index


def build_impact_geojson(
    impact_assets: dict[str, Any],
    geometry_geojson: dict[str, Any],
    geometry_id_keys: tuple[str, ...] = ("id", "asset_id"),
) -> dict[str, Any]:
    """Join every asset, using its reference point only if geometry is absent.

    Malformed supplied geometry is an error, not a reason to discard the
    polygon layer. Validation is structural, not a full topology check.
    """
    if not isinstance(impact_assets.get("assets"), list):
        raise ValueError("Invalid impact asset list.")
    index = _geometry_index(geometry_geojson, geometry_id_keys)
    features = []
    identifiers = set()
    for asset in impact_assets["assets"]:
        identifier = asset["id"]
        if identifier in identifiers:
            raise ValueError(f"Duplicate impact asset {identifier!r}.")
        identifiers.add(identifier)
        feature = index.get(identifier, {})
        geometry = feature.get("geometry")
        properties = asset_properties(asset)
        if geometry is None:
            location = asset["reference_location"]
            geometry = {
                "type": "Point",
                "coordinates": [location["longitude"], location["latitude"]],
            }
            properties["geometry_source"] = "reference_location"
        else:
            properties["geometry_source"] = "model_geometry"
            properties["geometry_properties"] = deepcopy(
                feature.get("properties") or {},
            )
        _validate_geometry(geometry)
        features.append({
            "type": "Feature",
            "id": identifier,
            "geometry": deepcopy(geometry),
            "properties": properties,
        })
    return {
        "type": "FeatureCollection",
        "damage_scale": deepcopy(impact_assets["damage_scale"]),
        "features": features,
    }
