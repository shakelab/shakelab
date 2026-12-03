"""Standalone spatial ground-motion evaluation, independent of exposure."""

from __future__ import annotations

from copy import deepcopy
from dataclasses import replace
from types import MappingProxyType
from typing import Any, Mapping, Sequence
import warnings

import numpy as np
from scipy.interpolate import RegularGridInterpolator

from shakelab.groundmotion.providers import (
    ScenarioEvent, _convert_shakemap_value, _normalize_imt,
)
from shakelab.groundmotion.results import GroundMotionLayer
from shakelab.libutils.geodeticN import WgsMesh
from shakelab.site.collection import SiteCollection


class GroundMotionField:
    """One provider's IMT layers on a shared geographic site domain."""

    def __init__(
        self, event: ScenarioEvent, sites: SiteCollection,
        layers: Mapping[str, GroundMotionLayer],
        provenance: Mapping[str, Any],
    ) -> None:
        if not layers:
            raise ValueError("A field requires at least one IMT layer.")
        for name, layer in layers.items():
            if name != layer.imt or layer.shape != sites.shape:
                raise ValueError("Layer IMT and shape must match the field.")
            if layer.unit is None:
                raise ValueError(f"No declared output unit for {name!r}.")
        self._event = replace(
            event, source_parameters=deepcopy(dict(
                event.source_parameters or {},
            )), origin_time=deepcopy(event.origin_time),
        )
        self._sites = sites
        self._layers = MappingProxyType(dict(layers))
        self._provenance = deepcopy(dict(provenance))

    @property
    def event(self) -> ScenarioEvent:
        """Return an independent event snapshot."""
        return deepcopy(self._event)

    @property
    def sites(self) -> SiteCollection:
        """Input site characterization (provider defaults in provenance)."""
        return self._sites

    @property
    def mesh(self) -> WgsMesh:
        """Geographic domain shared by all layers."""
        return self.sites.mesh

    @property
    def imts(self) -> tuple[str, ...]:
        """IMT identifiers in evaluation order."""
        return tuple(self._layers)

    @property
    def layers(self) -> Mapping[str, GroundMotionLayer]:
        """Mapping of IMT identifiers to shape-preserving results."""
        return self._layers

    @property
    def provenance(self) -> dict[str, Any]:
        """Independent snapshot of effective provider inputs."""
        return deepcopy(self._provenance)

    def __getitem__(self, imt: str) -> GroundMotionLayer:
        return self.layers[imt]


def compute_field(
    event: ScenarioEvent,
    sites: SiteCollection | WgsMesh,
    provider,
    imts: str | Sequence[str],
    *,
    rupture_parameters: Mapping[str, Any] | None = None,
    distances: Mapping[str, Any] | None = None,
) -> GroundMotionField:
    """
    Evaluate one spatially meaningful provider on arbitrary sites.

    Parameters
    ----------
    event : ScenarioEvent
        Earthquake source.
    sites : SiteCollection or WgsMesh
        Input geographic domain and optional physical properties.
    provider
        GMPE provider supporting shared-context multi-IMT evaluation.
    imts : str or sequence of str
        Model IMT identifiers or equivalent SA(period) aliases.
    rupture_parameters : mapping, optional
        Explicit runtime source overrides.
    distances : mapping, optional
        Explicit distances in km, as scalars or arrays of the site shape.

    Notes
    -----
    Site arrays are flattened in C order for numerical evaluation, then
    returned in their original shape. No interpolation, raster sampling
    or automatic site characterization is performed. A known mismatch
    in magnitude scales is warned about, not converted.
    """
    if not isinstance(event, ScenarioEvent):
        raise TypeError("event must be a ScenarioEvent.")
    if isinstance(sites, WgsMesh):
        sites = SiteCollection(sites)
    if not isinstance(sites, SiteCollection):
        raise TypeError("sites must be WgsMesh or SiteCollection.")
    if not sites.size:
        raise ValueError("Cannot compute a field on an empty mesh.")
    if not getattr(provider, "supports_field", False):
        raise TypeError("Provider does not support spatial field evaluation.")
    if distances is not None and not isinstance(distances, Mapping):
        raise TypeError("distances must be a mapping.")
    flat_distances = {
        name: sites.align(value, name=name).ravel()
        for name, value in (distances or {}).items() if value is not None
    }

    batch = provider.evaluate_many(
        imts, sites.mesh, event,
        site_parameters=sites.to_parameters(flat=True),
        rupture_parameters=rupture_parameters,
        distances=flat_distances,
    )
    provenance = dict(batch.provenance)
    expected = provenance.get("model_magnitude_type")
    actual = event.magnitude_type
    if expected and actual and expected.casefold() != actual.casefold():
        warnings.warn(
            f"Model expects {expected}, event specifies {actual}; "
            "numerical magnitude used without conversion.",
            UserWarning, stacklevel=2,
        )
    provenance["uncertainty_kind"] = "gmpe_aleatory_ln"
    provenance["node_order"] = "C"
    provenance["site_shape"] = sites.shape
    for category in ("site_parameters", "distances_km"):
        if category in provenance:
            provenance[category] = {
                key: value.reshape(sites.shape)
                for key, value in provenance[category].items()
            }
    layers = {
        key: layer.reshape(sites.shape) for key, layer in batch.layers.items()
    }
    return GroundMotionField(event, sites, layers, provenance)

def field_from_shakemap(
    event: ScenarioEvent, provider, imts: str | Sequence[str],
) -> GroundMotionField:
    """
    Import one ShakeMap on its native nodes, without interpolation.

    Acceleration is converted to g and velocity to m/s. Log-space
    uncertainty is retained only when explicitly declared. MMI is
    excluded because its uncertainty is not logarithmic.
    """
    reader = getattr(provider, "load_product", None)
    mapping = getattr(provider, "_field_mapping", None)
    if not callable(reader) or not callable(mapping):
        raise TypeError("A ShakeMap provider is required.")
    product = reader(event)
    if product.gm_data is None:
        raise ValueError("ShakeMap product has no grid data.")
    if (event.event_id is not None and product.event_id != "N/A"
            and product.event_id != event.event_id):
        raise ValueError("ShakeMap metadata event_id does not match event.")
    gm = product.gm_data
    keys = (imts,) if isinstance(imts, str) else tuple(imts)
    keys = tuple(_normalize_imt(key) for key in keys)
    if not keys or len(set(keys)) != len(keys):
        raise ValueError("Select distinct, nonempty IMTs.")
    definitions = {}
    parameters = []
    units = product.units
    for key in keys:
        name, sigma, quantity = mapping(key)
        if quantity == "intensity":
            raise ValueError("MMI is not a lognormal ground-motion field.")
        if name not in gm.field_names:
            raise KeyError(f"ShakeMap grid field {name!r} is unavailable.")
        native_unit = units.get(name, "")
        if not native_unit:
            raise ValueError(f"Missing native unit for ShakeMap {name}.")
        has_sigma = gm.has_param(sigma)
        if has_sigma:
            sigma_unit = units.get(sigma, "")
            normalized = sigma_unit.strip().lower().replace(" ", "")
            if not (normalized == "ln" or (
                normalized.startswith("ln(") and normalized.endswith(")")
            )):
                raise ValueError(
                    f"Unsupported uncertainty unit {sigma_unit!r} "
                    f"for {sigma}; expected natural-log units."
                )
            parameters.append(sigma)
        elif provider.require_uncertainty:
            raise KeyError(f"ShakeMap uncertainty field {sigma!r} missing.")
        parameters.append(name)
        definitions[key] = (name, sigma, quantity, native_unit, has_sigma)

    arrays = gm.native_arrays(parameters)
    mesh = WgsMesh.from_arrays(arrays["LON"], arrays["LAT"])
    layers = {}
    for key, (name, sigma, quantity, unit, has_sigma) in definitions.items():
        factor = _convert_shakemap_value(
            1.0, quantity=quantity, native_unit=unit,
            acceleration_unit="g", velocity_unit="m/s",
        )
        median = arrays[name] * factor
        uncertainty = arrays[sigma] if has_sigma else np.full(
            mesh.shape, np.nan,
        )
        layer = GroundMotionLayer(
            key, "g" if quantity == "acceleration" else "m/s",
            median, uncertainty,
        )
        if provider.require_uncertainty and np.any(
            layer.valid & ~layer.sigma_valid
        ):
            raise ValueError(f"Missing uncertainty at valid {key} nodes.")
        layers[key] = layer

    return GroundMotionField(
        event, SiteCollection(mesh), layers, {
            "provider": "shakemap",
            "product_path": (
                None if product.folder is None else str(product.folder)
            ),
            "product_event_id": product.event_id,
            "product_info": deepcopy(product.info),
            "grid_sha256": gm.grid_product.source_sha256,
            "uncertainty_sha256": (
                None if gm.uncertainty_product is None
                else gm.uncertainty_product.source_sha256
            ),
            "native_units": {name: units.get(name) for name in parameters},
            "native_fields": {
                key: (value[0], value[1] if value[4] else None)
                for key, value in definitions.items()
            },
            "uncertainty_kind": "shakemap_product_ln",
            "elevation_known": False,
            "node_order": "C",
            "site_shape": mesh.shape,
            "resampling": None,
        },
    )


def resample_field(
    field: GroundMotionField, mesh: WgsMesh, *,
    method: str, median_space: str, outside: str = "nan",
) -> GroundMotionField:
    """
    Sample a regional rectilinear field on new geographic nodes.

    Choose nearest or linear interpolation and linear or log median
    space explicitly. Uncertainty interpolation is a marginal
    approximation, not propagation of a spatial random field.
    No extrapolation or interpolation across missing support.
    """
    if method not in {"nearest", "linear"}:
        raise ValueError("method must be nearest or linear.")
    if median_space not in {"linear", "log"}:
        raise ValueError("median_space must be linear or log.")
    if outside not in {"nan", "raise"}:
        raise ValueError("outside must be nan or raise.")
    if not isinstance(mesh, WgsMesh) or not mesh.size:
        raise ValueError("Target must be a nonempty WgsMesh.")
    lon, lat, _ = field.mesh.to_arrays()
    if lon.ndim != 2 or not lon.size:
        raise ValueError("Resampling requires a rectilinear source mesh.")
    x, y = lon[0, :], lat[:, 0]
    if (not np.all(lon == x[None, :])
            or not np.all(lat == y[:, None])
            or not np.all(np.diff(x) > 0)
            or not np.all(np.diff(y) > 0)
            or np.ptp(x) > 180.0):
        raise ValueError("Source must have ascending regional grid axes.")
    if method == "linear" and (len(x) < 2 or len(y) < 2):
        raise ValueError("Linear resampling requires two nodes per axis.")
    tx, ty, _ = mesh.to_arrays(flat=True)
    xi = np.column_stack((ty, tx))
    covered = (
        (tx >= x[0]) & (tx <= x[-1]) & (ty >= y[0]) & (ty <= y[-1])
    )
    if outside == "raise" and not covered.all():
        raise ValueError("Target lies outside source field coverage.")

    def sample(values, logarithmic=False):
        if values is None:
            return None
        valid = np.isfinite(values)
        clean = np.zeros_like(values)
        clean[valid] = (
            np.log(values[valid]) if logarithmic else values[valid]
        )

        def interpolate(array):
            return RegularGridInterpolator(
                (y, x), array, method=method, bounds_error=False,
                fill_value=np.nan,
            )(xi)

        result = interpolate(clean)
        support = interpolate(valid.astype(float))
        result[~covered | ~(support >= 1.0 - 1e-12)] = np.nan
        if logarithmic:
            result = np.exp(result)
        return result.reshape(mesh.shape)

    layers = {}
    for key, layer in field.layers.items():
        layers[key] = GroundMotionLayer(
            key, layer.unit, sample(layer.median, median_space == "log"),
            sample(layer.sigma_ln), sample(layer.tau_ln),
            sample(layer.phi_ln),
        )

    return GroundMotionField(
        field.event, SiteCollection(mesh), layers, {
            "provider": field.provenance.get("provider"),
            "source_provenance": field.provenance,
            "source_mesh_shape": field.mesh.shape,
            "source_bounds": field.mesh.bounding_box(),
            "uncertainty_kind": field.provenance.get("uncertainty_kind"),
            "node_order": "C",
            "site_shape": mesh.shape,
            "resampling": {
                "method": method, "median_space": median_space,
                "outside": outside,
                "uncertainty": "linear_marginal_interpolation"
                if method == "linear" else "nearest_marginal",
            },
        },
    )
