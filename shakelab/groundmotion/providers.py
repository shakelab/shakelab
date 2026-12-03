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
"""
General ground-motion interface and providers.

This module defines a provider-independent interface for computing intensity
measures at arbitrary sites for a scenario event.

The scientific providers implemented here are intentionally independent of
the engineering exposure/fragility/impact layers. Engineering-level
provider configuration and asset routing are
implemented in ``shakelab.engineering.gmdata.associator``.

Providers
---------
``gmpe``
    Analytical/statistical GMPEs implemented in ShakeLab.

``shakemap``
    Precomputed ShakeMap products read through ``shakelab.groundmotion.usgs``.

``imt``
    Precomputed ShakeScenarioIMT datasets addressed by station code.

``plugin``
    Placeholder for external or numerical ground-motion backends.

Output convention
-----------------
Providers return ``(im, sigma_ln)``:

- ``im`` is the median intensity measure in linear space;
- ``sigma_ln`` is the standard deviation of ln(IM).

A fully general unit system is not yet enforced by this module. Individual
providers must document their output convention explicitly.

The GMPE provider evaluates models through vectorized RuptureContext and
SitesContext objects created from ScenarioEvent and runtime site data.

For the current ShakeMap provider, the default output convention is chosen to
match the existing ShakeLab fragility models:

- PGA and spectral acceleration: ``g``;
- PGV: ``cm/s``;
- MMI: dimensionless.

ShakeMap XML acceleration values expressed in percent-g are therefore divided
by 100. This policy is explicit and configurable pending a general ShakeLab
unit framework.
"""

from __future__ import annotations

import hashlib
import json
import re
from collections import OrderedDict
from threading import RLock

import numpy as np

from copy import deepcopy
from dataclasses import dataclass
from math import exp, isfinite
from numbers import Real
from pathlib import Path
from types import MappingProxyType
from typing import (
    Any,
    Callable,
    Dict,
    List,
    Mapping,
    Optional,
    Sequence,
    Tuple,
    Union,
)

from shakelab.groundmotion.results import GroundMotionLayer
from shakelab.libutils.constants import GRAVITY
from shakelab.libutils.geodeticN.primitives import WgsPoint
from shakelab.libutils.geodeticN.utilities import forward_azimuth


# ---------------------------------------------------------------------------
# Scenario primitives
# ---------------------------------------------------------------------------


SOURCE_GEOMETRIES = ("native", "point", "finite")


def validate_source_geometry(value: Optional[str]) -> None:
    """Validate an optional source geometry selection."""
    if value is None:
        return
    if not isinstance(value, str) or value not in SOURCE_GEOMETRIES:
        raise ValueError(
            "source_geometry must be 'native', 'point', or 'finite'."
        )


def resolve_provider_geometry(
    source_geometry: Optional[str] = None,
    point_source_distances: Optional[bool] = None,
) -> str:
    """Resolve the new configuration and the legacy boolean option."""
    validate_source_geometry(source_geometry)
    if point_source_distances is not None:
        if not isinstance(point_source_distances, bool):
            raise TypeError("point_source_distances must be boolean.")
        if source_geometry is not None:
            raise ValueError(
                "Specify source_geometry or point_source_distances, not both."
            )
        return "point" if point_source_distances else "native"
    return source_geometry or "native"


def validate_source_parameters(
    parameters: Optional[Mapping[str, float]],
) -> None:
    """Validate supplementary source parameters independently of a GMPE."""
    if parameters is None:
        return
    if not isinstance(parameters, Mapping):
        raise TypeError("source_parameters must be a mapping or None.")
    bounds = {"strike": (0.0, 360.0), "dip": (0.0, 90.0),
              "rake": (-180.0, 180.0)}
    reserved = {"mag", "magnitude", "hypo_depth", "depth", "depth_km"}
    for name, value in parameters.items():
        if not isinstance(name, str) or not name.isidentifier():
            raise ValueError("Source parameter names must be identifiers.")
        if name in reserved:
            raise ValueError(f"Source parameter {name!r} is reserved.")
        if (isinstance(value, bool) or not isinstance(value, Real)
                or not isfinite(value)):
            raise ValueError(f"Source parameter {name!r} must be finite.")
        if name in bounds:
            lower, upper = bounds[name]
            if not lower <= value <= upper:
                raise ValueError(
                    f"Source parameter {name!r} must be in "
                    f"[{lower}, {upper}] degrees."
                )


def validate_source_scaling(
    scaling: Optional[Mapping[str, Any]],
) -> Optional[Dict[str, Any]]:
    """Validate opt-in magnitude scaling independently of event geometry.

    The source rake is not available at configuration time. An automatic
    style is therefore resolved only when a rupture is eventually built.
    """
    if scaling is None:
        return None
    if not isinstance(scaling, Mapping):
        raise TypeError("source_scaling must be a mapping or None.")

    allowed_keys = {"model", "style", "strict", "epsilon"}
    unknown = set(scaling) - allowed_keys
    if unknown:
        raise ValueError(
            f"Unknown source_scaling fields: {sorted(unknown)!r}."
        )
    if "model" not in scaling:
        raise ValueError("source_scaling.model is required.")

    from shakelab.groundmotion.scaling import create_scaling_relation

    model = scaling["model"]
    style = scaling.get("style", "auto")
    strict = scaling.get("strict", False)
    epsilon = scaling.get("epsilon", 0.0)

    if not isinstance(model, str):
        raise TypeError("source_scaling.model must be a string.")
    if not isinstance(style, str):
        raise TypeError("source_scaling.style must be a string.")
    if not isinstance(strict, bool):
        raise TypeError("source_scaling.strict must be boolean.")
    if (isinstance(epsilon, bool) or not isinstance(epsilon, Real)
            or not isfinite(epsilon)):
        raise ValueError("source_scaling.epsilon must be finite.")

    # TMG2017 has no pooled 'all' relation. The provisional style
    # validates model capabilities but does not select a runtime style.
    probe_style = (
        "reverse" if model == "ThingbaijamEtAl2017" else "all"
    ) if style == "auto" else style
    create_scaling_relation(model, style=probe_style, strict=strict)

    if epsilon != 0 and model in {
        "Leonard2014_Interplate",
        "Leonard2014_StableContinental",
        "HanksBakun2002",
    }:
        raise ValueError(
            "source_scaling.epsilon requires an available residual "
            "dispersion for the selected model."
        )
    return {
        "model": model,
        "style": style,
        "strict": strict,
        "epsilon": float(epsilon),
    }


def normalize_gmpe_site_parameters(
    parameters: Optional[Mapping[str, Any]],
) -> Dict[str, Any]:
    """Normalize the measured-Vs30 alias and omit unspecified values.

    Preserve GMPE-specific names and vector-valued runtime properties.
    """
    if parameters is None:
        return {}
    if not isinstance(parameters, Mapping):
        raise TypeError("site_parameters must be a mapping or None.")
    result = {}
    for name, value in parameters.items():
        if value is None:
            continue
        key = "vs30measured" if name == "is_measured" else name
        if key in result:
            raise ValueError(f"Duplicate site parameter {key!r}.")
        result[key] = value
    return result


@dataclass(frozen=True)
class ScenarioEvent:
    """
    Seismic event container used by ground-motion providers.

    Parameters
    ----------
    magnitude
        Event magnitude.
    hypocentre
        Hypocentral location as WgsPoint.
    origin_time
        Optional origin time.
    source_parameters
        Optional supplementary source parameter mapping.
    event_id
        Optional event identifier. Providers backed by event-specific
        products, such as ShakeMap, may require it.
    magnitude_type
        Optional magnitude type.
    source_geometry
        Optional event-level override of the GMPE geometry selection.
    """

    magnitude: float
    hypocentre: WgsPoint
    origin_time: Optional[Any] = None
    source_parameters: Optional[Mapping[str, float]] = None
    event_id: Optional[str] = None
    magnitude_type: Optional[str] = None
    source_geometry: Optional[str] = None

    def __post_init__(self) -> None:
        self.validate()

    @property
    def longitude(self) -> float:
        """Return hypocentre longitude in degrees."""
        return float(self.hypocentre.longitude)

    @property
    def latitude(self) -> float:
        """Return hypocentre latitude in degrees."""
        return float(self.hypocentre.latitude)

    @property
    def depth_km(self) -> float:
        """Return hypocentral depth in km, positive downward."""
        return -float(self.hypocentre.elevation) / 1000.0

    @property
    def epicentre(self) -> WgsPoint:
        """Return surface projection of the hypocentre."""
        return WgsPoint(
            longitude=self.longitude,
            latitude=self.latitude,
            elevation=0.0,
        )

    @classmethod
    def from_lonlat_depth(
        cls,
        magnitude: float,
        longitude: float,
        latitude: float,
        depth_km: float,
        **kwargs: Any,
    ) -> "ScenarioEvent":
        """Build an event from longitude, latitude and depth."""
        return cls(
            magnitude=float(magnitude),
            hypocentre=WgsPoint(
                longitude=float(longitude),
                latitude=float(latitude),
                elevation=-float(depth_km) * 1000.0,
            ),
            **kwargs,
        )

    def validate(self) -> None:
        """Validate basic event geometry and metadata."""
        if (
            not isinstance(self.magnitude, (int, float))
            or isinstance(self.magnitude, bool)
        ):
            raise TypeError("magnitude must be a number.")

        if not isfinite(float(self.magnitude)):
            raise ValueError("magnitude must be finite.")

        if not isinstance(self.hypocentre, WgsPoint):
            raise TypeError("hypocentre must be a WgsPoint.")

        lon = float(self.hypocentre.longitude)
        lat = float(self.hypocentre.latitude)
        elev = float(self.hypocentre.elevation)

        if not (isfinite(lon) and isfinite(lat) and isfinite(elev)):
            raise ValueError(
                "hypocentre longitude, latitude and elevation "
                "must be finite."
            )

        if not -180.0 <= lon <= 180.0:
            raise ValueError("longitude out of range [-180, 180].")

        if not -90.0 <= lat <= 90.0:
            raise ValueError("latitude out of range [-90, 90].")

        validate_source_parameters(self.source_parameters)
        validate_source_geometry(self.source_geometry)

        if self.event_id is not None:
            if not isinstance(self.event_id, str):
                raise TypeError("event_id must be a string or None.")
            if not self.event_id.strip():
                raise ValueError("event_id must not be empty.")


@dataclass(frozen=True)
class ResolvedSource:
    """Source snapshot shared by GMPE rupture and distance contexts.

    Parameters are merged once from provider, event and runtime levels.
    The optional rectangular rupture is constructed only for finite
    geometry. Finite source snapshots may be reused by the provider's
    instance-local cache.
    """

    geometry: str
    parameters: Mapping[str, float]
    rupture: Optional[Any] = None
    build_result: Optional[Any] = None


# ---------------------------------------------------------------------------
# Provider registry and interface
# ---------------------------------------------------------------------------


class GroundMotionProvider:
    """Factory/registry for ground-motion evaluation backends."""

    _REGISTRY: Dict[str, Callable[..., "_BaseProvider"]] = {}

    @classmethod
    def register(
        cls,
        provider_id: str,
    ) -> Callable[..., Any]:
        """Register a provider constructor."""
        if not isinstance(provider_id, str) or not provider_id.strip():
            raise ValueError("provider_id must be a non-empty string.")

        key = provider_id.strip()

        def _decorator(
            provider: Callable[..., "_BaseProvider"],
        ) -> Callable[..., Any]:
            cls._REGISTRY[key] = provider
            return provider

        return _decorator

    @classmethod
    def available_ids(cls) -> List[str]:
        """Return registered provider identifiers."""
        return sorted(cls._REGISTRY.keys())

    @classmethod
    def from_id(
        cls,
        provider_id: str,
        *,
        config: Optional[Mapping[str, Any]] = None,
    ) -> "_BaseProvider":
        """Instantiate a registered provider."""
        if provider_id not in cls._REGISTRY:
            raise KeyError(
                f"Unknown provider_id: {provider_id!r}. Available: "
                f"{', '.join(cls.available_ids())}"
            )

        if config is None:
            cfg: Dict[str, Any] = {}
        else:
            if not isinstance(config, Mapping):
                raise TypeError("config must be a mapping.")
            cfg = dict(config)

        return cls._REGISTRY[provider_id](**cfg)

    @classmethod
    def gmpe(
        cls,
        gmpe_name: str,
        *,
        distance_approx: str = "ellipsoid",
        config: Optional[Mapping[str, Any]] = None,
    ) -> "_BaseProvider":
        """Convenience constructor for the GMPE provider."""
        cfg = dict(config or {})
        cfg["gmpe_name"] = gmpe_name
        cfg["distance_approx"] = distance_approx
        return cls.from_id("gmpe", config=cfg)

    @classmethod
    def shakemap(
        cls,
        *,
        config: Optional[Mapping[str, Any]] = None,
    ) -> "_BaseProvider":
        """Convenience constructor for the ShakeMap provider."""
        return cls.from_id("shakemap", config=config)

    @classmethod
    def imt(
        cls,
        root_path: str,
        *,
        config: Optional[Mapping[str, Any]] = None,
    ) -> "_BaseProvider":
        """Convenience constructor for the precomputed IMT provider."""
        cfg = dict(config or {})
        cfg["root_path"] = root_path
        return cls.from_id("imt", config=cfg)

    @classmethod
    def plugin(
        cls,
        plugin_id: str,
        *,
        config: Optional[Mapping[str, Any]] = None,
    ) -> "_BaseProvider":
        """Convenience constructor for plugin providers."""
        cfg = dict(config or {})
        cfg["plugin_id"] = plugin_id
        return cls.from_id("plugin", config=cfg)


@dataclass(frozen=True)
class GroundMotionEvaluation:
    """A batch of flat IMT layers and its effective evaluation inputs."""

    layers: Mapping[str, GroundMotionLayer]
    provenance: Mapping[str, Any]


class _BaseProvider:
    """Internal provider interface."""

    supports_field = False

    def output_unit(self, imt: str) -> Optional[str]:
        """Return the native median unit, or None if not declared."""
        return None

    def evaluate(
        self,
        imt: str,
        sites: Sequence[WgsPoint],
        event: ScenarioEvent,
        **kwargs: Any,
    ) -> Tuple[List[float], List[float]]:
        """Evaluate median IM and sigma_ln."""
        raise NotImplementedError


# ---------------------------------------------------------------------------
# GMPE provider
# ---------------------------------------------------------------------------


@GroundMotionProvider.register("gmpe")
class _GmpeProvider(_BaseProvider):
    """
    Ground-motion provider backed by the ShakeLab GMPE registry.

    The provider acts as an adapter between scenario-domain objects and the
    numerical contexts consumed by a GMPE. It extracts rupture parameters
    from ``ScenarioEvent``, obtains site parameters supplied at runtime, and
    computes point-source distance measures when they are sufficient.

    Finite-fault distances are supplied explicitly by default. Set
    ``source_geometry='point'`` to approximate Rjb with Repi and Rrup
    with Rhypo. When strike is supplied, Rx and Ry0 are approximated with
    the across-strike and absolute along-strike epicentral offsets.
    This treats the rupture as a point with a prescribed orientation.
    Set source_geometry="finite" to compute distances from a finite
    rectangular rupture containing the event hypocentre.

    Runtime parameters
    ------------------
    rupture_parameters
        Optional mapping of rupture parameters. Values override parameters
        available from the provider configuration and event source mapping.
        Magnitude and hypocentral depth cannot be overridden.
    site_parameters
        Optional mapping of site-dependent properties, for example ``vs30``.
        Scalars are broadcast to all sites by ``SitesContext``.
    distances
        Optional mapping of precomputed distance arrays, for example ``rjb``
        or ``rrup``. User-supplied distances take precedence over distances
        that the provider can derive directly.
    """

    supports_field = True

    _POINT_SOURCE_DISTANCES = frozenset({
        "repi",
        "rhypo",
    })
    _POINT_SOURCE_ALIASES = {"rjb": "repi", "rrup": "rhypo"}
    _SOURCE_CACHE_SIZE = 64

    def __init__(
        self,
        gmpe_name: str,
        distance_approx: str = "ellipsoid",
        point_source_distances: Optional[bool] = None,
        source_parameters: Optional[Mapping[str, float]] = None,
        site_parameters: Optional[Mapping[str, Any]] = None,
        source_geometry: Optional[str] = None,
        source_scaling: Optional[Mapping[str, Any]] = None,
        record_source_trace: bool = False,
        **gmpe_kwargs: Any,
    ) -> None:
        from shakelab.groundmotion.gmpe.registry import create_gmpe

        self._source_geometry = resolve_provider_geometry(
            source_geometry, point_source_distances,
        )
        validate_source_parameters(source_parameters)
        self._source_scaling = validate_source_scaling(source_scaling)
        if self._source_scaling is not None:
            if self._source_geometry != "finite":
                raise ValueError(
                    "source_scaling requires source_geometry='finite'."
                )
        if not isinstance(record_source_trace, bool):
            raise TypeError("record_source_trace must be boolean.")
        self._record_source_trace_enabled = record_source_trace
        self._source_parameters = dict(source_parameters or {})
        # Each provider belongs to one GroundMotionRuntime in ShakeScenario.
        # An instance-local cache prevents cross-job source contamination.
        self._source_cache: OrderedDict[tuple, ResolvedSource] = (
            OrderedDict()
        )
        self._source_cache_lock = RLock()
        self._source_trace_lock = RLock()
        self._source_trace_records: List[Dict[str, Any]] = []
        self._site_parameters = normalize_gmpe_site_parameters(
            site_parameters,
        )

        self._gmpe_name = gmpe_name
        self._gmpe_kwargs = dict(gmpe_kwargs)
        self._gmpe = create_gmpe(
            gmpe_name,
            **gmpe_kwargs,
        )

        approx = str(distance_approx).strip().lower()
        self._distance_approx = approx or "ellipsoid"

    def output_unit(self, imt: str) -> Optional[str]:
        """Use the declared ShakeLab GMPE output convention."""
        key = str(imt).strip().upper().replace(" ", "")
        if key == "PGA" or re.fullmatch(
            r"SA(?:-\d+(?:\.\d+)?|\(\d+(?:\.\d+)?\))", key,
        ):
            return "g"
        if key == "PGV":
            return "m/s"
        return None

    def list_imts(self) -> list[str]:
        """Return the configured GMPE's native available IMT keys."""
        return list(self._gmpe.list_imts())

    def resolve_imt(self, imt: str) -> str:
        """Resolve exact model keys or equivalent SA(period) notation.

        Period matching is exact numerically; no spectral interpolation.
        """
        available = self._gmpe.list_imts()
        if imt in available:
            return imt
        match = re.fullmatch(
            r"SA\((\d+(?:\.\d+)?)\)",
            imt.strip().upper().replace(" ", ""),
        )
        if match:
            period = float(match.group(1))
            candidates = []
            for name in available:
                spectral = re.fullmatch(
                    r"SA(?:-([\d.]+)|\(([\d.]+)\))", name,
                )
                if spectral and float(
                    spectral.group(1) or spectral.group(2)
                ) == period:
                    candidates.append(name)
            if len(candidates) == 1:
                return candidates[0]
            if len(candidates) > 1:
                raise ValueError(f"Ambiguous spectral period: {imt!r}.")
        # Preserve the model's usual error for an unsupported IMT.
        return imt

    def evaluate(
        self,
        imt: str,
        sites: Sequence[WgsPoint],
        event: ScenarioEvent,
        **kwargs: Any,
    ) -> Tuple[List[float], List[float]]:
        """Evaluate one IMT, retaining the existing list-pair contract."""
        batch = self._evaluate_many(
            (imt,), sites, event, capture_provenance=False, **kwargs,
        )
        layer = batch.layers[imt]
        return layer.median.tolist(), layer.sigma_ln.tolist()

    def evaluate_many(
        self,
        imts: Sequence[str],
        sites: Sequence[WgsPoint],
        event: ScenarioEvent,
        **kwargs: Any,
    ) -> GroundMotionEvaluation:
        """
        Evaluate multiple IMTs with a shared rupture and sites context.

        Runtime arguments are the same as for evaluate. IMT identifiers
        may be exact model keys or equivalent SA(period) aliases. Results use
        linear medians and log-space uncertainties in flat site order.
        """
        return self._evaluate_many(
            imts, sites, event, capture_provenance=True, **kwargs,
        )

    def _evaluate_many(
        self, imts, sites, event, *, capture_provenance, **kwargs,
    ) -> GroundMotionEvaluation:
        from shakelab.groundmotion.gmpe.base import GroundMotionResult

        keys = (imts,) if isinstance(imts, str) else tuple(imts)
        if not keys or any(not isinstance(key, str) or not key
                           for key in keys):
            raise ValueError("At least one nonempty IMT is required.")
        model_keys = tuple(self.resolve_imt(key) for key in keys)
        if len(set(model_keys)) != len(model_keys):
            raise ValueError("Duplicate IMTs are not allowed.")

        site_list = self._validate_sites(sites)
        # Magnitude labels are provisionally treated as equivalent.
        # Do not convert the numerical magnitude or reject a label.
        runtime = dict(kwargs)

        rupture_parameters = self._as_mapping(
            runtime.pop("rupture_parameters", None),
            "rupture_parameters",
        )
        site_parameters = dict(self._site_parameters)
        site_parameters.update(normalize_gmpe_site_parameters(
            runtime.pop("site_parameters", None),
        ))
        distances = self._as_mapping(
            runtime.pop("distances", None),
            "distances",
        )

        if runtime:
            names = ", ".join(sorted(runtime))
            raise TypeError(
                "Unsupported GMPE provider runtime keyword(s): "
                f"{names}."
            )

        source = self._resolve_source(event, rupture_parameters)
        rupture = self._build_rupture_context(event, source)
        site_context = self._build_sites_context(
            site_list,
            event,
            site_parameters,
            distances,
            source.parameters,
            resolved_source=source,
        )

        self._gmpe.validate_contexts(
            rupture,
            site_context,
        )

        layers = {}
        for imt, model_key in zip(keys, model_keys):
            result = self._gmpe.ground_motion(
                model_key, rupture, site_context,
            )
            if not isinstance(result, GroundMotionResult):
                raise TypeError(
                    f"{self._gmpe.__class__.__name__}.ground_motion() "
                    "must return GroundMotionResult."
                )
            size = len(site_list)
            mean = self._result_array(result.mean, size, "mean")
            with np.errstate(over="ignore", under="ignore", invalid="ignore"):
                values = np.exp(mean)
            values[~np.isfinite(mean)] = np.nan

            def component(value, name):
                if value is None:
                    return None
                return self._result_array(value, size, name)

            sigma = component(result.sigma, "sigma")
            if sigma is None:
                sigma = np.full(size, np.nan)
            layers[imt] = GroundMotionLayer(
                imt, self.output_unit(imt), values, sigma,
                component(result.tau, "tau"),
                component(result.phi, "phi"),
            )

            if self._record_source_trace_enabled:
                self._record_source_trace(
                    event, imt, site_list, rupture_parameters,
                    distances, source, site_context,
                )

        provenance = {}
        if capture_provenance:
            requested = (
                self._gmpe.required_site_parameters
                | self._gmpe.optional_site_parameters
            )
            metrics = (
                self._gmpe.required_distances | self._gmpe.optional_distances
            )
            build = source.build_result
            provenance = {
                "provider": "gmpe",
                "gmpe_name": self._gmpe_name,
                "gmpe_class": self._gmpe.__class__.__name__,
                "gmpe_options": deepcopy(self._gmpe_kwargs),
                "coefficient_set": self._gmpe._COEFF_SET,
                "model_imt_keys": dict(zip(keys, model_keys)),
                "rupture_vertices": (
                    None if source.rupture is None else [
                        (pt.longitude, pt.latitude, pt.elevation)
                        for pt in source.rupture.vertices
                    ]
                ),
                "model_magnitude_type": self._gmpe.MAGNITUDE_TYPE,
                "event_magnitude_type": event.magnitude_type,
                "magnitude_conversion_applied": False,
                "source_geometry": source.geometry,
                "source_parameters": dict(source.parameters),
                "rupture_context": rupture.to_dict(),
                "source_scaling": deepcopy(self._source_scaling),
                "scaling_model": (
                    None if build is None else build.scaling_model
                ),
                "scaling_style": (
                    None if build is None else build.scaling_style
                ),
                "distance_approx": self._distance_approx,
                "distance_overrides": tuple(sorted(
                    key for key in metrics if distances.get(key) is not None
                )),
                "site_parameters": {
                    key: np.array(site_context[key], copy=True)
                    for key in sorted(requested) if key in site_context
                },
                "distances_km": {
                    key: np.array(site_context[key], copy=True)
                    for key in sorted(metrics) if key in site_context
                },
            }
        return GroundMotionEvaluation(
            MappingProxyType(layers), MappingProxyType(provenance),
        )

    @staticmethod
    def _trace_scalar(value: Any) -> Any:
        """Return JSON-safe scalar values, preserving unknown as null."""
        if value is None:
            return None
        if isinstance(value, (bool, str)):
            return value
        if isinstance(value, Real):
            number = float(value)
            return number if isfinite(number) else None
        if isinstance(value, np.generic):
            return _GmpeProvider._trace_scalar(value.item())
        raise TypeError(f"Unsupported source trace value {type(value)!r}.")

    @classmethod
    def _trace_values(cls, value: Any) -> Any:
        """Convert scalar or vector distance values to JSON primitives."""
        if isinstance(value, (list, tuple, np.ndarray)):
            return [cls._trace_values(item) for item in value]
        return cls._trace_scalar(value)

    def _record_source_trace(
        self,
        event: ScenarioEvent,
        imt: str,
        sites: Sequence[WgsPoint],
        overrides: Mapping[str, Any],
        distances: Mapping[str, Any],
        source: ResolvedSource,
        site_context: Any,
    ) -> None:
        """Record an independent snapshot of one successful evaluation."""
        inputs = dict(self._source_parameters)
        origins = {name: "provider" for name in inputs}
        for name, value in (event.source_parameters or {}).items():
            inputs[name] = value
            origins[name] = "event"
        for name, value in overrides.items():
            if value is not None:
                inputs[name] = value
                origins[name] = "runtime"

        build = source.build_result
        geometry = None
        if source.rupture is not None:
            plane = source.rupture
            vertices = plane.vertices
            geometry = {
                "strike": plane.strike,
                "dip": plane.dip,
                "length_km": plane.length,
                "width_km": plane.width,
                "area_km2": plane.area,
                "ztor_km": plane.ztor,
                "along_fraction": plane.along_fraction,
                "down_fraction": plane.down_fraction,
                "vertices": [
                    {
                        "longitude": point.longitude,
                        "latitude": point.latitude,
                        "elevation_m": point.elevation,
                    }
                    for point in vertices
                ],
            }

        estimate = None if build is None else build.scaling_estimate
        scaling = None
        if self._source_scaling is not None:
            scaling = {
                "configured": dict(self._source_scaling),
                "used_model": (
                    None if build is None else build.scaling_model
                ),
                "used_style": (
                    None if build is None else build.scaling_style
                ),
                "estimate": None if estimate is None else {
                    "median_area_km2": estimate.median,
                    "sigma": estimate.sigma,
                    "sigma_space": estimate.sigma_space,
                    "extrapolated": estimate.extrapolated,
                },
            }

        metrics = (
            self._gmpe.required_distances
            | self._gmpe.optional_distances
        )
        observed = {}
        for metric in sorted(metrics):
            if not hasattr(site_context, metric):
                continue
            explicit = (
                metric in distances and distances[metric] is not None
            )
            if explicit:
                origin = "explicit"
            elif source.geometry == "finite" and metric in {
                "rrup", "rjb", "rx", "ry0"
            }:
                origin = "finite_rupture"
            elif source.geometry == "point" and metric in {
                "rrup", "rjb", "rx", "ry0", "repi", "rhypo"
            }:
                origin = "point_approximation"
            elif metric in {"repi", "rhypo"}:
                origin = "point_distance"
            else:
                origin = "derived"
            observed[metric] = {
                "origin": origin,
                "values_km": self._trace_values(
                    getattr(site_context, metric)
                ),
            }

        resolved = {
            name: self._trace_scalar(value)
            for name, value in source.parameters.items()
        }
        record = {
            "imt": str(imt),
            "source_geometry": source.geometry,
            "magnitude": float(event.magnitude),
            "magnitude_type": event.magnitude_type,
            "hypocentre": {
                "longitude": event.longitude,
                "latitude": event.latitude,
                "depth_km": event.depth_km,
            },
            "sites": [
                {
                    "longitude": float(site.longitude),
                    "latitude": float(site.latitude),
                    "elevation_m": float(site.elevation),
                }
                for site in sites
            ],
            "source_parameters": resolved,
            "input_layers": origins,
            "builder_origins": (
                None if build is None else dict(build.parameter_origins)
            ),
            "rupture": geometry,
            "scaling": scaling,
            "distances": observed,
            "assumptions": {
                "magnitude_scales_treated_as_equivalent": True,
                "magnitude_conversion_applied": False,
                "finite_geometry_local_tangent_plane": (
                    source.geometry == "finite"
                ),
            },
        }
        with self._source_trace_lock:
            self._source_trace_records.append(record)

    def source_trace(self) -> List[Dict[str, Any]]:
        """Return detached JSON-compatible records for this provider."""
        # The records contain only JSON primitives, lists and dictionaries.
        # Deep copying prevents callers from mutating retained provenance.
        from copy import deepcopy

        with self._source_trace_lock:
            return deepcopy(self._source_trace_records)

    def context_requirements(self) -> Dict[str, Any]:
        """Describe the configured GMPE's native context requirements."""
        gmpe = self._gmpe
        return {
            "rupture": {
                "required": sorted(gmpe.required_rupture_parameters),
                "optional": sorted(gmpe.optional_rupture_parameters),
            },
            "site": {
                "required": sorted(gmpe.required_site_parameters),
                "optional": sorted(gmpe.optional_site_parameters),
            },
            "distance": {
                "required": sorted(gmpe.required_distances),
                "optional": sorted(gmpe.optional_distances),
            },
        }

    def validate_source_context(
        self,
        event: ScenarioEvent,
        site: WgsPoint,
        *,
        rupture_parameters: Optional[Mapping[str, Any]] = None,
        distances: Optional[Mapping[str, Any]] = None,
    ) -> None:
        """Check source resolution and distance availability at one site.

        This preflight does not evaluate ground motion, validate site
        properties, or establish coverage at other locations.
        """
        overrides = self._as_mapping(
            rupture_parameters, "rupture_parameters",
        )
        distance_values = self._as_mapping(distances, "distances")
        source = self.resolve_source(event, overrides)
        rupture = self._build_rupture_context(event, source)
        missing = sorted(
            self._gmpe.required_rupture_parameters - rupture.keys()
        )
        if missing:
            raise ValueError(
                f"{self._gmpe.__class__.__name__} is missing required "
                "rupture parameters: " + ", ".join(missing) + "."
            )
        self._build_sites_context(
            self._validate_sites([site]), event, {}, distance_values,
            source.parameters, resolved_source=source,
        )

    def _resolve_source_parameters(
        self,
        event: ScenarioEvent,
        overrides: Mapping[str, Any],
    ) -> Dict[str, Any]:
        """Merge supplementary values without overriding event geometry."""
        overrides = {key: value for key, value in overrides.items()
                     if value is not None}
        validate_source_parameters(overrides)
        parameters = dict(self._source_parameters)
        parameters.update(event.source_parameters or {})
        parameters.update(overrides)
        return parameters

    def _source_cache_key(
        self,
        event: ScenarioEvent,
        geometry: str,
        parameters: Mapping[str, float],
    ) -> tuple:
        """Key source geometry by effective inputs, not asset or IMT."""
        scaling = self._source_scaling
        scaling_key = (
            None if scaling is None else tuple(sorted(scaling.items()))
        )
        return (
            geometry,
            float(event.longitude),
            float(event.latitude),
            float(event.hypocentre.elevation),
            float(event.magnitude),
            tuple(sorted(parameters.items())),
            scaling_key,
        )

    def resolve_source(
        self,
        event: ScenarioEvent,
        rupture_parameters: Optional[Mapping[str, Any]] = None,
    ) -> ResolvedSource:
        """Return the physical source used for a GMPE evaluation.

        This public scientific API works independently of ShakeScenario
        and does not require source-trace recording. Finite-source
        resolutions may be reused from the provider's internal cache.
        """
        overrides = self._as_mapping(
            rupture_parameters, "rupture_parameters",
        )
        return self._resolve_source(event, overrides)

    def _resolve_source(
        self,
        event: ScenarioEvent,
        overrides: Mapping[str, Any],
    ) -> ResolvedSource:
        """Resolve a source snapshot, reusing finite geometry when possible.

        Cache state is local to this provider instance. The lock spans
        construction so concurrent calls for identical inputs do not
        construct duplicate ruptures. No site or distance inputs are
        part of the source cache key.
        """
        parameters = self._resolve_source_parameters(event, overrides)
        geometry = event.source_geometry or self._source_geometry
        validate_source_geometry(geometry)

        if geometry != "finite":
            return ResolvedSource(
                geometry=geometry,
                parameters=MappingProxyType(parameters),
            )

        key = self._source_cache_key(event, geometry, parameters)
        with self._source_cache_lock:
            if key in self._source_cache:
                self._source_cache.move_to_end(key)
                return self._source_cache[key]

            build_result = None
            if self._source_scaling is None:
                rupture = self._build_finite_rupture(event, parameters)
            else:
                build_result = self._build_scaled_rupture(
                    event, parameters,
                )
                rupture = build_result.rupture
                parameters.update(build_result.source_parameters)

            # Final geometry is authoritative for both GMPE and distances.
            parameters.update({
                "strike": rupture.strike,
                "dip": rupture.dip,
                "length": rupture.length,
                "width": rupture.width,
                "ztor": rupture.ztor,
                "along_fraction": rupture.along_fraction,
                "down_fraction": rupture.down_fraction,
            })
            source = ResolvedSource(
                geometry=geometry,
                parameters=MappingProxyType(parameters),
                rupture=rupture,
                build_result=build_result,
            )
            self._source_cache[key] = source
            if len(self._source_cache) > self._SOURCE_CACHE_SIZE:
                self._source_cache.popitem(last=False)
            return source

    def _build_scaled_rupture(
        self,
        event: ScenarioEvent,
        parameters: Mapping[str, Any],
    ) -> Any:
        """Build one constrained rupture with opt-in magnitude scaling."""
        from shakelab.groundmotion.rupture import (
            build_rectangular_rupture,
        )

        required = ("strike", "dip")
        missing = [name for name in required if name not in parameters]
        if missing:
            raise ValueError(
                "Automatic finite source geometry requires source "
                "parameters: " + ", ".join(missing) + "."
            )

        optional = (
            "rake", "area", "length", "width", "aspect_ratio",
            "ztor", "along_fraction", "down_fraction",
            "upper_seismogenic_depth", "lower_seismogenic_depth",
        )
        source_options = {
            key: parameters[key]
            for key in optional if key in parameters
        }
        scaling = self._source_scaling
        return build_rectangular_rupture(
            event.hypocentre,
            strike=parameters["strike"],
            dip=parameters["dip"],
            magnitude=event.magnitude,
            scaling_model=scaling["model"],
            scaling_style=scaling["style"],
            scaling_strict=scaling["strict"],
            scaling_epsilon=scaling["epsilon"],
            **source_options,
        )

    def _build_rupture_context(
        self,
        event: ScenarioEvent,
        source: ResolvedSource,
    ) -> Any:
        """Build a GMPE rupture context from one resolved source."""
        from shakelab.groundmotion.gmpe.base import RuptureContext

        available: Dict[str, Any] = {
            "mag": float(event.magnitude),
            "hypo_depth": float(event.depth_km),
        }
        available.update(source.parameters)

        requested = (
            self._gmpe.required_rupture_parameters
            | self._gmpe.optional_rupture_parameters
        )
        data = {
            name: available[name]
            for name in requested
            if name in available
        }
        return RuptureContext(**data)

    @staticmethod
    def _build_finite_rupture(
        event: ScenarioEvent,
        parameters: Mapping[str, Any],
    ) -> Any:
        """Construct the independent finite-rupture geometry."""
        from shakelab.groundmotion.rupture import RectangularRupture

        names = ("strike", "dip", "length", "width", "ztor",
                 "along_fraction")
        missing = [name for name in names if name not in parameters]
        if missing:
            raise ValueError(
                "Finite source geometry requires source parameters: "
                + ", ".join(missing) + "."
            )
        geometry = {name: parameters[name] for name in names}
        if "down_fraction" in parameters:
            geometry["down_fraction"] = parameters["down_fraction"]
        return RectangularRupture.from_hypocentre(
            event.hypocentre, **geometry,
        )

    def _build_sites_context(
        self,
        sites: Sequence[WgsPoint],
        event: ScenarioEvent,
        site_parameters: Mapping[str, Any],
        distances: Mapping[str, Any],
        rupture_parameters: Mapping[str, Any],
        *,
        resolved_source: Optional[ResolvedSource] = None,
    ) -> Any:
        """
        Build vectorized site and distance data requested by the GMPE.

        A standalone call resolves its own source for compatibility with
        existing tests; evaluate() always supplies the shared snapshot.
        """
        from shakelab.groundmotion.gmpe.base import SitesContext

        requested_site = (
            self._gmpe.required_site_parameters
            | self._gmpe.optional_site_parameters
        )

        data: Dict[str, Any] = {
            name: site_parameters[name]
            for name in requested_site
            if name in site_parameters
            and site_parameters[name] is not None
        }

        source = resolved_source
        if source is None:
            source = self._resolve_source(event, rupture_parameters)
        geometry = source.geometry
        required_distances = self._gmpe.required_distances
        optional_distances = self._gmpe.optional_distances

        finite_distances = {}
        if geometry == "finite":
            missing = {
                metric for metric in required_distances | optional_distances
                if distances.get(metric) is None
            }
            if missing & {"rrup", "rjb", "rx", "ry0"}:
                finite_distances = source.rupture.distances(list(sites))

        for metric in required_distances | optional_distances:
            if metric in distances and distances[metric] is not None:
                data[metric] = distances[metric]
                continue

            if metric in finite_distances:
                data[metric] = finite_distances[metric]
                continue

            point_metric = metric
            if geometry == "point":
                point_metric = self._POINT_SOURCE_ALIASES.get(metric, metric)
                if metric in {"rx", "ry0"}:
                    strike = source.parameters.get("strike")
                    if strike is not None:
                        data[metric] = self._project_epicentral_offsets_km(
                            event, sites, metric, strike,
                        )
                        continue
                    if metric in required_distances:
                        raise ValueError(
                            f"Point-source approximation of {metric!r} "
                            "requires strike or an explicit distance."
                        )

            if point_metric in self._POINT_SOURCE_DISTANCES:
                data[metric] = self._compute_distance_array_km(
                    event,
                    sites,
                    point_metric,
                )
                continue

            if metric in required_distances:
                raise ValueError(
                    f"{self._gmpe.__class__.__name__} requires "
                    f"distance {metric!r}, which cannot be derived "
                    f"with source_geometry={geometry!r}. Supply it "
                    "through the 'distances' runtime mapping."
                )

        return SitesContext(
            size=len(sites),
            **data,
        )

    def _project_epicentral_offsets_km(
        self,
        event: ScenarioEvent,
        sites: Sequence[WgsPoint],
        metric: str,
        strike: float,
    ) -> np.ndarray:
        """Project epicentral offsets along or across a local strike axis."""
        strike = float(strike)
        if not isfinite(strike) or not 0.0 <= strike <= 360.0:
            raise ValueError("strike must be in [0, 360] degrees.")

        azimuth = forward_azimuth(
            event.epicentre.longitude,
            event.epicentre.latitude,
            [site.longitude for site in sites],
            [site.latitude for site in sites],
        )
        angle = np.deg2rad(azimuth - strike)
        repi = self._compute_distance_array_km(event, sites, "repi")
        if metric == "rx":
            # Positive on the right of the strike direction.
            return repi * np.sin(angle)
        return np.abs(repi * np.cos(angle))

    def _compute_distance_array_km(
        self,
        event: ScenarioEvent,
        sites: Sequence[WgsPoint],
        metric: str,
    ) -> np.ndarray:
        """
        Compute a point-source distance measure for all sites.
        """
        values = [
            self._compute_distance_km(
                event,
                site,
                metric,
                approx=self._distance_approx,
            )
            for site in sites
        ]

        return np.asarray(
            values,
            dtype=float,
        )

    @staticmethod
    def _compute_distance_km(
        event: ScenarioEvent,
        site: WgsPoint,
        metric: str,
        approx: str = "ellipsoid",
    ) -> float:
        """
        Compute one point-source distance in kilometres.
        """
        if metric == "repi":
            return (
                float(
                    event.epicentre.epicentral_distance_to(site)
                )
                / 1000.0
            )

        if metric == "rhypo":
            return (
                float(
                    event.hypocentre.hypocentral_distance_to(
                        site,
                        approx=approx,
                    )
                )
                / 1000.0
            )

        raise ValueError(
            f"Unsupported point-source distance metric: {metric!r}."
        )

    @staticmethod
    def _validate_sites(
        sites: Sequence[WgsPoint],
    ) -> List[WgsPoint]:
        """
        Validate and materialize the sequence of evaluation sites.
        """
        try:
            site_list = list(sites)
        except TypeError as exc:
            raise TypeError(
                "sites must be a sequence of WgsPoint objects."
            ) from exc

        for site in site_list:
            if not isinstance(site, WgsPoint):
                raise TypeError(
                    "sites must contain WgsPoint objects."
                )

        return site_list

    @staticmethod
    def _as_mapping(
        value: Any,
        name: str,
    ) -> Dict[str, Any]:
        """
        Normalize an optional runtime mapping.
        """
        if value is None:
            return {}

        if not isinstance(value, Mapping):
            raise TypeError(
                f"{name} must be a mapping or None."
            )

        return dict(value)

    @staticmethod
    def _result_array(
        value: Any,
        size: int,
        name: str,
    ) -> np.ndarray:
        """
        Normalize one GMPE result component to one value per site.
        """
        array = np.asarray(
            value,
            dtype=float,
        )

        if array.ndim == 0:
            return np.full(
                size,
                float(array),
                dtype=float,
            )

        if array.ndim != 1:
            raise ValueError(
                f"GroundMotionResult.{name} must be scalar or "
                "one-dimensional."
            )

        if array.size != size:
            raise ValueError(
                f"GroundMotionResult.{name} has length {array.size}, "
                f"expected {size}."
            )

        return array.copy()


# ---------------------------------------------------------------------------
# ShakeMap provider
# ---------------------------------------------------------------------------


@GroundMotionProvider.register("shakemap")
class _ShakeMapProvider(_BaseProvider):
    """
    Provider backed by event-specific ShakeMap XML products.

    Parameters
    ----------
    root_path
        Root directory containing one subdirectory per ShakeMap event id.
        For ``event.event_id == "183907"``, the provider reads
        ``root_path/183907``.
    interp
        Spatial interpolation method: ``linear`` or ``nearest``.
    outside
        Behavior outside the ShakeMap domain: ``raise`` or ``nan``.
    load_uncertainty
        Load ``uncertainty.xml`` when present.
    require_uncertainty
        If True, fail when the uncertainty field for the requested IMT is
        unavailable. If False, missing uncertainty is returned as NaN.
    require_info
        Require ``info.json`` in every event directory.
    check_event_id
        Compare event id from ``info.json`` with the requested event id when
        metadata are available.
    acceleration_unit
        Output acceleration unit. Supported: ``g`` and ``percent_g``.
        The default ``g`` matches current ShakeLab fragility examples.
    velocity_unit
        Output velocity unit. Supported: ``cm/s`` and ``m/s``.
    """

    _IMT_FIELDS = {
        "PGA": ("PGA", "STDPGA", "acceleration"),
        "PGV": ("PGV", "STDPGV", "velocity"),
        "MMI": ("MMI", "STDMMI", "intensity"),
        "SA(0.3)": ("PSA03", "STDPSA03", "acceleration"),
        "SA(1.0)": ("PSA10", "STDPSA10", "acceleration"),
        "SA(3.0)": ("PSA30", "STDPSA30", "acceleration"),
    }

    def __init__(
        self,
        root_path: str,
        interp: str = "linear",
        outside: str = "raise",
        load_uncertainty: bool = True,
        require_uncertainty: bool = False,
        require_info: bool = False,
        acceleration_unit: str = "g",
        velocity_unit: str = "cm/s",
        product_directory: Optional[Union[str, Path]] = None,
        **kwargs: Any,
    ) -> None:
        self.root_path = Path(root_path).expanduser().resolve()
        self.product_directory = (
            Path(product_directory).expanduser().resolve()
            if product_directory is not None else None
        )

        if not self.root_path.exists():
            raise FileNotFoundError(
                f"ShakeMap root directory not found: "
                f"{self.root_path}"
            )

        if not self.root_path.is_dir():
            raise ValueError(
                f"ShakeMap root path is not a directory: "
                f"{self.root_path}"
            )

        interp_key = str(interp).strip().lower()
        if interp_key == "bilinear":
            interp_key = "linear"

        if interp_key not in {"linear", "nearest"}:
            raise ValueError(
                "ShakeMap interp must be 'linear' or 'nearest'."
            )

        outside_key = str(outside).strip().lower()
        if outside_key not in {"raise", "nan"}:
            raise ValueError(
                "ShakeMap outside must be 'raise' or 'nan'."
            )

        acceleration_key = _normalize_acceleration_unit(
            acceleration_unit
        )
        velocity_key = _normalize_velocity_unit(
            velocity_unit
        )

        self.interp = interp_key
        self.outside = outside_key
        self.load_uncertainty = bool(load_uncertainty)
        self.require_uncertainty = bool(require_uncertainty)
        self.require_info = bool(require_info)
        self.acceleration_unit = acceleration_key
        self.velocity_unit = velocity_key
        self.kwargs = dict(kwargs)

        self._cache: Dict[str, Any] = {}

    def output_unit(self, imt: str) -> Optional[str]:
        """Return the configured ShakeMap output unit."""
        _, _, quantity = self._field_mapping(_normalize_imt(imt))
        if quantity == "acceleration":
            return self.acceleration_unit
        if quantity == "velocity":
            return self.velocity_unit
        if quantity == "intensity":
            return "dimensionless"
        return None

    def evaluate(
        self,
        imt: str,
        sites: Sequence[WgsPoint],
        event: ScenarioEvent,
        **kwargs: Any,
    ) -> Tuple[List[float], List[float]]:
        """
        Interpolate ShakeMap median IM and sigma_ln at requested sites.

        Runtime keyword arguments may override ``interp`` and ``outside``.
        """
        from shakelab.groundmotion.usgs import ShakeMapEvent

        _ = ShakeMapEvent

        event_id = (
            self._event_id(event)
            if self.product_directory is None else event.event_id
        )
        shakemap = self._load_event(event_id)

        imt_key = _normalize_imt(imt)
        field, sigma_field, quantity = self._field_mapping(imt_key)

        if shakemap.gm_data is None:
            raise RuntimeError(
                f"ShakeMap event {event_id!r} has no grid data."
            )

        if not shakemap.gm_data.has_param(field):
            available = ", ".join(shakemap.gm_data.field_names)
            raise KeyError(
                f"ShakeMap field {field!r} required for IMT "
                f"{imt_key!r} is unavailable. Available: {available}."
            )

        has_sigma = shakemap.gm_data.has_param(sigma_field)

        if self.require_uncertainty and not has_sigma:
            raise KeyError(
                f"ShakeMap uncertainty field {sigma_field!r} "
                f"required for IMT {imt_key!r} is unavailable."
            )

        parameters = [field]
        if has_sigma:
            parameters.append(sigma_field)

        interp = str(
            kwargs.get("interp", self.interp)
        ).strip().lower()
        if interp == "bilinear":
            interp = "linear"

        outside = str(
            kwargs.get("outside", self.outside)
        ).strip().lower()

        coordinates: List[Tuple[float, float]] = []

        for site in sites:
            if not isinstance(site, WgsPoint):
                raise TypeError(
                    "sites must contain WgsPoint objects."
                )
            coordinates.append(
                (
                    float(site.longitude),
                    float(site.latitude),
                )
            )

        interpolated = shakemap.get_ground_motion(
            coordinates,
            parameters=parameters,
            method=interp,
            outside=outside,
        )

        native_unit = shakemap.units.get(field, "")

        values = [
            _convert_shakemap_value(
                row[field],
                quantity=quantity,
                native_unit=native_unit,
                acceleration_unit=self.acceleration_unit,
                velocity_unit=self.velocity_unit,
            )
            for row in interpolated
        ]

        if has_sigma and quantity != "intensity":
            sigma_ln = [
                float("nan")
                if outside == "nan" and np.isnan(row[sigma_field])
                else _validate_sigma_ln(row[sigma_field])
                for row in interpolated
            ]
        elif quantity == "intensity" and self.require_uncertainty:
            raise ValueError(
                "MMI uncertainty is linear, not sigma_ln."
            )
        else:
            # No uncertainty field: unknown, not zero uncertainty.
            sigma_ln = [
                float("nan")
                for _ in interpolated
            ]

        return values, sigma_ln

    def load_product(self, event: ScenarioEvent):
        """Return the cached parsed product for standalone import."""
        event_id = (
            self._event_id(event)
            if self.product_directory is None else event.event_id
        )
        return self._load_event(event_id)

    def event_directory(
        self,
        event_id: str,
    ) -> Path:
        """Resolve an event id safely under the configured root."""
        key = _validate_event_directory_id(event_id)

        event_dir = (self.root_path / key).resolve()

        try:
            event_dir.relative_to(self.root_path)
        except ValueError as exc:
            raise ValueError(
                "ShakeMap event directory escapes root_path."
            ) from exc

        return event_dir

    def clear_cache(
        self,
        event_id: Optional[str] = None,
    ) -> None:
        """Clear all cached events or one selected event."""
        if event_id is None:
            self._cache.clear()
            return

        key = (
            str(self.product_directory)
            if self.product_directory is not None else str(event_id)
        )
        self._cache.pop(key, None)

    def _event_id(
        self,
        event: ScenarioEvent,
    ) -> str:
        if event.event_id is None:
            raise ValueError(
                "ShakeMap provider requires ScenarioEvent.event_id."
            )

        return _validate_event_directory_id(
            event.event_id
        )

    def _load_event(
        self,
        event_id: Optional[str],
    ) -> Any:
        from shakelab.groundmotion.usgs import ShakeMapEvent

        cache_key = (
            str(self.product_directory)
            if self.product_directory is not None else event_id
        )
        cached = self._cache.get(cache_key)
        if cached is not None:
            return cached

        event_dir = (
            self.product_directory
            if self.product_directory is not None
            else self.event_directory(event_id)
        )

        if not event_dir.exists():
            raise FileNotFoundError(
                f"ShakeMap event directory not found: {event_dir}"
            )

        if not event_dir.is_dir():
            raise ValueError(
                f"ShakeMap event path is not a directory: "
                f"{event_dir}"
            )

        shakemap = ShakeMapEvent(
            folder=event_dir,
            load_stations=False,
            load_uncertainty=self.load_uncertainty,
            require_info=self.require_info,
        )

        self._cache[cache_key] = shakemap
        return shakemap

    @classmethod
    def _field_mapping(
        cls,
        imt: str,
    ) -> Tuple[str, str, str]:
        try:
            return cls._IMT_FIELDS[imt]
        except KeyError as exc:
            supported = ", ".join(cls._IMT_FIELDS.keys())
            raise ValueError(
                f"Unsupported ShakeMap IMT: {imt!r}. "
                f"Supported: {supported}."
            ) from exc


# ---------------------------------------------------------------------------
# Precomputed IMT provider
# ---------------------------------------------------------------------------


IMT_EXPECTED_TYPE = "ShakeScenarioIMT"
IMT_EXPECTED_SCHEMA_VERSION = "1.0.0"


@GroundMotionProvider.register("imt")
class _IMTProvider(_BaseProvider):
    """
    Provider backed by event-specific ShakeScenarioIMT JSON products.

    Parameters
    ----------
    root_path
        Root directory containing one JSON file per event id. For
        ``event.event_id == "friuli_1976"``, the provider reads
        ``root_path/friuli_1976.json``.
    acceleration_unit
        Output unit for PGA and SA. Supported values are ``g`` and ``m/s2``.
        The default ``g`` matches the current ShakeLab fragility convention.
    velocity_unit
        Output unit for PGV. Supported values are ``cm/s`` and ``m/s``.
        The default ``cm/s`` matches the current ShakeLab fragility
        convention.
    period_tolerance
        Absolute tolerance in seconds used when matching requested SA periods
        against the period vector stored in the selected dataset.

    Notes
    -----
    The station associated with an exposure asset is supplied at runtime
    through the ``station_code`` keyword argument. Site coordinates are not
    used to select or interpolate values.

    Event datasets are loaded lazily and cached by event id. The provider is
    deterministic and therefore returns ``sigma_ln = 0.0``.
    """

    def __init__(
        self,
        root_path: str,
        acceleration_unit: str = "g",
        velocity_unit: str = "cm/s",
        period_tolerance: float = 1.0e-9,
        product_file: Optional[Union[str, Path]] = None,
        **kwargs: Any,
    ) -> None:
        _ = kwargs

        self.root_path = Path(root_path).expanduser().resolve()
        self.product_file = (
            Path(product_file).expanduser().resolve()
            if product_file is not None else None
        )

        if not self.root_path.exists():
            raise FileNotFoundError(
                "ShakeScenarioIMT root directory not found: "
                f"{self.root_path}"
            )

        if not self.root_path.is_dir():
            raise ValueError(
                "ShakeScenarioIMT root path is not a directory: "
                f"{self.root_path}"
            )

        self.acceleration_unit = _normalize_imt_acceleration_unit(
            acceleration_unit
        )
        self.velocity_unit = _normalize_velocity_unit(
            velocity_unit
        )

        self.period_tolerance = float(period_tolerance)

        if (
            not isfinite(self.period_tolerance)
            or self.period_tolerance < 0.0
        ):
            raise ValueError(
                "period_tolerance must be finite and non-negative."
            )

        self._cache: Dict[str, Dict[str, Any]] = {}

    def output_unit(self, imt: str) -> Optional[str]:
        """Return the configured precomputed IMT output unit."""
        kind, _ = _parse_precomputed_imt(imt)
        return self.velocity_unit if kind == "PGV" else self.acceleration_unit

    def evaluate(
        self,
        imt: str,
        sites: Sequence[WgsPoint],
        event: ScenarioEvent,
        **kwargs: Any,
    ) -> Tuple[List[float], List[float]]:
        """
        Return one precomputed IMT value for the assigned station.

        The common provider interface still receives ``sites`` even though
        this provider selects values exclusively through ``station_code``.
        """
        event_id = (
            self._event_id(event)
            if self.product_file is None else event.event_id
        )
        dataset = self._load_event(event_id)

        station_code = kwargs.get("station_code")
        station = self._station(
            dataset,
            station_code,
        )

        value = self._station_imt_value(
            dataset,
            station,
            imt,
        )

        count = len(sites)

        return (
            [value for _ in range(count)],
            [0.0 for _ in range(count)],
        )

    def read_points(
        self, event: ScenarioEvent, imts: Sequence[str],
        *, station_codes: Optional[Sequence[str]] = None,
    ):
        """Read actual station IMTs without geographical replication."""
        from shakelab.groundmotion.observations import (
            GroundMotionObservations, ObservationLayer,
        )
        from shakelab.libutils.geodeticN import WgsMesh

        event_id = (
            self._event_id(event)
            if self.product_file is None else event.event_id
        )
        dataset = self._load_event(event_id)
        keys = (
            tuple(dataset["stations"]) if station_codes is None
            else (station_codes,) if isinstance(station_codes, str)
            else tuple(station_codes)
        )
        if not keys or len(set(keys)) != len(keys):
            raise ValueError("Select distinct, nonempty station codes.")
        stations = [self._station(dataset, code) for code in keys]
        points = []
        elevation_known = []
        for station in stations:
            code = station["station_code"]
            if station.get("longitude") is None or station.get(
                "latitude"
            ) is None:
                raise ValueError(
                    f"Station {code!r} lacks geographic coordinates."
                )
            elevation = station.get("elevation")
            elevation_known.append(elevation is not None)
            points.append(WgsPoint(
                _finite_float(station["longitude"], "longitude"),
                _finite_float(station["latitude"], "latitude"),
                0.0 if elevation is None else _finite_float(
                    elevation, "elevation",
                ),
            ))
        requested = (imts,) if isinstance(imts, str) else tuple(imts)
        if not requested:
            raise ValueError("Select at least one IMT.")
        layers = {}
        definitions = {}
        for imt in requested:
            kind, period = _parse_precomputed_imt(imt)
            definition = self._imt_definition(dataset, kind)
            if kind == "SA":
                index = self._period_index(period, definition["periods"])
                # Use the actual stored period, not the requested alias.
                period = definition["periods"][index]
            key = kind if period is None else f"SA({period})"
            if key in layers:
                raise ValueError(f"Duplicate IMT {key!r}.")
            values = []
            for station in stations:
                raw = station["values"].get(kind)
                if raw is None:
                    values.append(np.nan)
                    continue
                if kind == "SA" and isinstance(raw, list):
                    if len(raw) != len(definition["periods"]):
                        raise ValueError("SA length does not match periods.")
                    if raw[index] is None:
                        values.append(np.nan)
                        continue
                value = self._station_imt_value(dataset, station, key)
                if value < 0:
                    raise ValueError("Observed IMT must be nonnegative.")
                values.append(value)
            layers[key] = ObservationLayer(
                key, self.output_unit(key), np.asarray(values),
            )
            definitions[key] = deepcopy(definition)
        return GroundMotionObservations(
            event, WgsMesh(points),
            tuple(station["station_code"].strip() for station in stations),
            layers, {
                "provider": "imt",
                "product_path": str(dataset["path"]),
                "product_sha256": dataset["sha256"],
                "product_event": dataset["event"],
                "product_metadata": dataset["metadata"],
                "imt_definitions": definitions,
                "elevation_known": elevation_known,
                "value_kind": "precomputed_station_imt",
                "uncertainty_kind": "not_provided",
            },
        )

    def event_file(
        self,
        event_id: str,
    ) -> Path:
        """Resolve one event-specific IMT file safely under root_path."""
        key = _validate_imt_event_id(event_id)

        event_file = (self.root_path / f"{key}.json").resolve()

        try:
            event_file.relative_to(self.root_path)
        except ValueError as exc:
            raise ValueError(
                "ShakeScenarioIMT event file escapes root_path."
            ) from exc

        return event_file

    def clear_cache(
        self,
        event_id: Optional[str] = None,
    ) -> None:
        """Clear all cached IMT datasets or one selected event."""
        if event_id is None:
            self._cache.clear()
            return

        key = (
            str(self.product_file)
            if self.product_file is not None else str(event_id)
        )
        self._cache.pop(key, None)

    @staticmethod
    def _event_id(
        event: ScenarioEvent,
    ) -> str:
        """Return the event id required to select an IMT dataset."""
        if event.event_id is None:
            raise ValueError(
                "IMT provider requires ScenarioEvent.event_id."
            )

        return _validate_imt_event_id(
            event.event_id
        )

    def _load_event(
        self,
        event_id: Optional[str],
    ) -> Dict[str, Any]:
        """Load, validate and cache one event-specific IMT dataset."""
        cache_key = (
            str(self.product_file)
            if self.product_file is not None else event_id
        )
        cached = self._cache.get(cache_key)

        if cached is not None:
            return cached

        event_file = (
            self.product_file
            if self.product_file is not None
            else self.event_file(event_id)
        )

        if not event_file.exists():
            raise FileNotFoundError(
                f"ShakeScenarioIMT event file not found: {event_file}"
            )

        if not event_file.is_file():
            raise ValueError(
                "ShakeScenarioIMT event path is not a file: "
                f"{event_file}"
            )

        try:
            raw_product = event_file.read_bytes()
            data = json.loads(raw_product.decode("utf-8"))
        except OSError as exc:
            raise ValueError(
                f"Cannot read ShakeScenarioIMT file: {event_file}"
            ) from exc
        except json.JSONDecodeError as exc:
            raise ValueError(
                f"Invalid ShakeScenarioIMT JSON file: {event_file}"
            ) from exc

        if not isinstance(data, Mapping):
            raise ValueError(
                "ShakeScenarioIMT root must be a JSON object."
            )

        if data.get("type") != IMT_EXPECTED_TYPE:
            raise ValueError(
                "Invalid IMT dataset type: "
                f"{data.get('type')!r}; expected "
                f"{IMT_EXPECTED_TYPE!r}."
            )

        if data.get("schema_version") != IMT_EXPECTED_SCHEMA_VERSION:
            raise ValueError(
                "Unsupported ShakeScenarioIMT schema_version: "
                f"{data.get('schema_version')!r}; expected "
                f"{IMT_EXPECTED_SCHEMA_VERSION!r}."
            )

        if not isinstance(data.get("imts"), Mapping):
            raise ValueError(
                "ShakeScenarioIMT must contain an 'imts' object."
            )

        if not isinstance(data.get("stations"), list):
            raise ValueError(
                "ShakeScenarioIMT must contain a 'stations' array."
            )

        dataset = {
            "path": event_file,
            "sha256": hashlib.sha256(raw_product).hexdigest(),
            "event": deepcopy(data.get("event")),
            "metadata": deepcopy(data.get("metadata")),
            "imts": self._build_imt_definitions(data),
            "stations": self._build_station_index(data),
        }

        self._cache[cache_key] = dataset

        return dataset

    @staticmethod
    def _build_imt_definitions(
        data: Mapping[str, Any],
    ) -> Dict[str, Dict[str, Any]]:
        """Validate and normalize available IMT definitions."""
        definitions: Dict[str, Dict[str, Any]] = {}

        for key, raw_definition in data["imts"].items():
            name = str(key).strip().upper()

            if not name:
                raise ValueError(
                    "ShakeScenarioIMT contains an empty IMT name."
                )

            if not isinstance(raw_definition, Mapping):
                raise ValueError(
                    f"IMT definition {key!r} must be a JSON object."
                )

            definition = dict(raw_definition)

            units = definition.get("units")

            if not isinstance(units, str) or not units.strip():
                raise ValueError(
                    f"IMT {key!r} must define non-empty 'units'."
                )

            if name == "SA":
                periods = definition.get("periods")

                if not isinstance(periods, list) or not periods:
                    raise ValueError(
                        "SA definition must contain a non-empty "
                        "'periods' array."
                    )

                normalized_periods: List[float] = []

                for period in periods:
                    value = float(period)

                    if not isfinite(value) or value <= 0.0:
                        raise ValueError(
                            "SA periods must be finite and positive."
                        )

                    normalized_periods.append(value)

                definition["periods"] = normalized_periods

            definitions[name] = definition

        return definitions

    @staticmethod
    def _build_station_index(
        data: Mapping[str, Any],
    ) -> Dict[str, Dict[str, Any]]:
        """Build a station-code lookup index for one dataset."""
        index: Dict[str, Dict[str, Any]] = {}

        for position, raw_station in enumerate(data["stations"]):
            if not isinstance(raw_station, Mapping):
                raise ValueError(
                    f"stations[{position}] must be a JSON object."
                )

            station_code = raw_station.get("station_code")

            if (
                not isinstance(station_code, str)
                or not station_code.strip()
            ):
                raise ValueError(
                    f"stations[{position}].station_code must be a "
                    "non-empty string."
                )

            key = station_code.strip()

            if key in index:
                raise ValueError(
                    f"Duplicate IMT station_code: {key!r}."
                )

            values = raw_station.get("values")

            if not isinstance(values, Mapping):
                raise ValueError(
                    f"Station {key!r} must contain a 'values' object."
                )

            station = dict(raw_station)
            station["values"] = dict(values)

            index[key] = station

        return index

    @staticmethod
    def _station(
        dataset: Mapping[str, Any],
        station_code: Any,
    ) -> Dict[str, Any]:
        """Return one station from the selected precomputed dataset."""
        if not isinstance(station_code, str):
            raise TypeError(
                "IMT provider requires assignment field "
                "'station_code' as a string."
            )

        key = station_code.strip()

        if not key:
            raise ValueError(
                "IMT provider requires a non-empty 'station_code'."
            )

        try:
            return dataset["stations"][key]
        except KeyError as exc:
            path = Path(dataset["path"])

            raise KeyError(
                f"Station {key!r} not found in ShakeScenarioIMT "
                f"dataset {path.name!r}."
            ) from exc

    def _station_imt_value(
        self,
        dataset: Mapping[str, Any],
        station: Mapping[str, Any],
        imt: str,
    ) -> float:
        """Extract and convert one requested station IMT."""
        normalized, period = _parse_precomputed_imt(imt)
        values = station["values"]

        if normalized in {"PGA", "PGV"}:
            if normalized not in values:
                raise KeyError(
                    f"Station {station['station_code']!r} has no "
                    f"{normalized} value."
                )

            value = _finite_float(
                values[normalized],
                f"{station['station_code']}.{normalized}",
            )

            definition = self._imt_definition(
                dataset,
                normalized,
            )

            if normalized == "PGA":
                return self._convert_acceleration(
                    value,
                    definition["units"],
                )

            return self._convert_velocity(
                value,
                definition["units"],
            )

        definition = self._imt_definition(
            dataset,
            "SA",
        )
        raw_values = values.get("SA")

        if not isinstance(raw_values, list):
            raise ValueError(
                f"Station {station['station_code']!r} has no valid "
                "SA array."
            )

        periods = definition["periods"]

        if len(raw_values) != len(periods):
            raise ValueError(
                f"Station {station['station_code']!r} SA length "
                "does not match the dataset period vector."
            )

        index = self._period_index(
            float(period),
            periods,
        )

        value = _finite_float(
            raw_values[index],
            f"{station['station_code']}.SA({float(period):g})",
        )

        return self._convert_acceleration(
            value,
            definition["units"],
        )

    @staticmethod
    def _imt_definition(
        dataset: Mapping[str, Any],
        imt: str,
    ) -> Dict[str, Any]:
        """Return one validated IMT definition."""
        try:
            return dataset["imts"][imt]
        except KeyError as exc:
            path = Path(dataset["path"])

            raise ValueError(
                f"IMT {imt!r} is not available in "
                f"{path.name!r}."
            ) from exc

    def _period_index(
        self,
        requested: float,
        periods: Sequence[float],
    ) -> int:
        """Return the index of the requested spectral period."""
        best_index: Optional[int] = None
        best_delta: Optional[float] = None

        for index, period in enumerate(periods):
            delta = abs(float(period) - requested)

            if best_delta is None or delta < best_delta:
                best_index = index
                best_delta = delta

        if (
            best_index is None
            or best_delta is None
            or best_delta > self.period_tolerance
        ):
            available = ", ".join(
                f"{float(period):g}"
                for period in periods
            )

            raise ValueError(
                f"SA period {requested:g} s is not available. "
                f"Available periods: {available} s."
            )

        return best_index

    def _convert_acceleration(
        self,
        value: float,
        input_unit: str,
    ) -> float:
        """Convert acceleration to the configured output unit."""
        source = _normalize_imt_acceleration_unit(input_unit)

        if source == self.acceleration_unit:
            return value

        if source == "m/s2" and self.acceleration_unit == "g":
            return value / GRAVITY

        if source == "g" and self.acceleration_unit == "m/s2":
            return value * GRAVITY

        raise ValueError(
            "Unsupported acceleration conversion: "
            f"{source!r} -> {self.acceleration_unit!r}."
        )

    def _convert_velocity(
        self,
        value: float,
        input_unit: str,
    ) -> float:
        """Convert velocity to the configured output unit."""
        source = _normalize_velocity_unit(input_unit)

        if source == self.velocity_unit:
            return value

        if source == "m/s" and self.velocity_unit == "cm/s":
            return value * 100.0

        if source == "cm/s" and self.velocity_unit == "m/s":
            return value / 100.0

        raise ValueError(
            "Unsupported velocity conversion: "
            f"{source!r} -> {self.velocity_unit!r}."
        )


# ---------------------------------------------------------------------------
# Plugin provider
# ---------------------------------------------------------------------------


@GroundMotionProvider.register("plugin")
class _PluginProvider(_BaseProvider):
    """Placeholder provider for external or numerical backends."""

    def __init__(
        self,
        plugin_id: str,
        **kwargs: Any,
    ) -> None:
        self.plugin_id = plugin_id
        self.kwargs = dict(kwargs)

    def evaluate(
        self,
        imt: str,
        sites: Sequence[WgsPoint],
        event: ScenarioEvent,
        **kwargs: Any,
    ) -> Tuple[List[float], List[float]]:
        """Return placeholder values until plugin dispatch is implemented."""
        _ = (imt, event, kwargs)

        values = [0.0 for _ in sites]
        sigma_ln = [0.0 for _ in sites]

        return values, sigma_ln


# ---------------------------------------------------------------------------
# Ground-motion context
# ---------------------------------------------------------------------------


@dataclass
class GroundMotionContext:
    """Bind one ScenarioEvent to one ground-motion provider."""

    event: ScenarioEvent
    provider: _BaseProvider

    def evaluate(
        self,
        imt: str,
        sites: Sequence[WgsPoint],
        **kwargs: Any,
    ) -> Tuple[List[float], List[float]]:
        """Evaluate one IMT at multiple sites."""
        return self.provider.evaluate(
            imt,
            sites,
            self.event,
            **kwargs,
        )

    def evaluate_at_site(
        self,
        imt: str,
        lon: float,
        lat: float,
        elevation_m: float = 0.0,
        **kwargs: Any,
    ) -> Tuple[float, float]:
        """Evaluate one IMT at one WGS84 location."""
        site = WgsPoint(
            longitude=float(lon),
            latitude=float(lat),
            elevation=float(elevation_m),
        )

        values, sigma_ln = self.evaluate(
            imt,
            [site],
            **kwargs,
        )

        return (
            float(values[0]),
            float(sigma_ln[0]),
        )


# ---------------------------------------------------------------------------
# Precomputed IMT helpers
# ---------------------------------------------------------------------------


def _parse_precomputed_imt(imt: str) -> Tuple[str, float | None]:
    """Normalize PGA/PGV and parse arbitrary SA(period) requests."""
    key = str(imt).strip().upper().replace(" ", "")

    if key in {"PGA", "PGV"}:
        return key, None

    match = re.fullmatch(
        r"SA\((\d+(?:\.\d+)?)\)",
        key,
    )

    if match is None:
        raise ValueError(
            f"Unsupported IMT syntax: {imt!r}. "
            "Expected PGA, PGV or SA(period)."
        )

    period = float(match.group(1))

    if not isfinite(period) or period <= 0.0:
        raise ValueError(
            "SA period must be finite and positive."
        )

    return "SA", period


def _finite_float(
    value: Any,
    field_name: str,
) -> float:
    """Convert a JSON numeric value to a finite float."""
    try:
        number = float(value)
    except (TypeError, ValueError) as exc:
        raise ValueError(
            f"{field_name} must be numeric."
        ) from exc

    if not isfinite(number):
        raise ValueError(
            f"{field_name} must be finite."
        )

    return number

def _validate_imt_event_id(
    event_id: str,
) -> str:
    """Validate an event id used as one IMT JSON filename."""
    if not isinstance(event_id, str):
        raise TypeError(
            "IMT event_id must be a string."
        )

    key = event_id.strip()

    if not key:
        raise ValueError(
            "IMT event_id must not be empty."
        )

    if key in {".", ".."}:
        raise ValueError(
            "Invalid IMT event_id."
        )

    if "/" in key or "\\" in key:
        raise ValueError(
            "IMT event_id must be a file stem, not a path."
        )

    return key


# ---------------------------------------------------------------------------
# ShakeMap helpers
# ---------------------------------------------------------------------------


def _normalize_imt(imt: str) -> str:
    """Normalize supported IMT spelling."""
    key = str(imt).strip().upper().replace(" ", "")

    if key in {"PGA", "PGV", "MMI"}:
        return key

    match = re.fullmatch(
        r"SA\((\d+(?:\.\d+)?)\)",
        key,
    )

    if match is None:
        return key

    period = float(match.group(1))

    if abs(period - 0.3) <= 1e-9:
        return "SA(0.3)"

    if abs(period - 1.0) <= 1e-9:
        return "SA(1.0)"

    if abs(period - 3.0) <= 1e-9:
        return "SA(3.0)"

    return f"SA({period:g})"


def _validate_event_directory_id(
    event_id: str,
) -> str:
    """Validate an event id used as one directory name."""
    if not isinstance(event_id, str):
        raise TypeError(
            "ShakeMap event_id must be a string."
        )

    key = event_id.strip()

    if not key:
        raise ValueError(
            "ShakeMap event_id must not be empty."
        )

    if key in {".", ".."}:
        raise ValueError(
            "Invalid ShakeMap event_id."
        )

    if "/" in key or "\\" in key:
        raise ValueError(
            "ShakeMap event_id must be a directory name, "
            "not a path."
        )

    return key


def _normalize_imt_acceleration_unit(
    unit: str,
) -> str:
    """
    Normalize acceleration units supported by the IMT provider.

    Supported canonical units are ``g`` and ``m/s2``.
    """
    key = str(unit).strip().lower().replace(" ", "")

    aliases = {
        "g": "g",
        "m/s2": "m/s2",
        "m/s^2": "m/s2",
        "m/s²": "m/s2",
        "mps2": "m/s2",
    }

    try:
        return aliases[key]
    except KeyError as exc:
        raise ValueError(
            "IMT acceleration_unit must be 'g' or 'm/s2'."
        ) from exc


def _normalize_acceleration_unit(
    unit: str,
) -> str:
    key = str(unit).strip().lower().replace(" ", "")

    aliases = {
        "g": "g",
        "percent_g": "percent_g",
        "percentg": "percent_g",
        "%g": "percent_g",
        "pctg": "percent_g",
    }

    try:
        return aliases[key]
    except KeyError as exc:
        raise ValueError(
            "acceleration_unit must be 'g' or 'percent_g'."
        ) from exc


def _normalize_velocity_unit(
    unit: str,
) -> str:
    key = str(unit).strip().lower().replace(" ", "")

    aliases = {
        "cm/s": "cm/s",
        "cm/sec": "cm/s",
        "cms": "cm/s",
        "m/s": "m/s",
        "m/sec": "m/s",
        "ms": "m/s",
    }

    try:
        return aliases[key]
    except KeyError as exc:
        raise ValueError(
            "velocity_unit must be 'cm/s' or 'm/s'."
        ) from exc


def _normalize_native_unit(
    unit: str,
) -> str:
    key = str(unit).strip().lower().replace(" ", "")

    aliases = {
        "": "",
        "g": "g",
        "%g": "percent_g",
        "pctg": "percent_g",
        "percentg": "percent_g",
        "percent_g": "percent_g",
        "cm/s": "cm/s",
        "cm/sec": "cm/s",
        "cms": "cm/s",
        "m/s": "m/s",
        "m/sec": "m/s",
        "ms": "m/s",
        "intensity": "dimensionless",
        "mmi": "dimensionless",
        "unitless": "dimensionless",
    }

    return aliases.get(key, key)


def _convert_shakemap_value(
    value: float,
    *,
    quantity: str,
    native_unit: str,
    acceleration_unit: str,
    velocity_unit: str,
) -> float:
    """Convert one native ShakeMap value to configured output units."""
    numeric = float(value)

    if not isfinite(numeric):
        return numeric

    native = _normalize_native_unit(
        native_unit
    )

    if quantity == "acceleration":
        # ShakeMap XML commonly stores PGA/PSA in percent-g.
        if native == "":
            native = "percent_g"

        if native == acceleration_unit:
            return numeric

        if native == "percent_g" and acceleration_unit == "g":
            return numeric / 100.0

        if native == "g" and acceleration_unit == "percent_g":
            return numeric * 100.0

        raise ValueError(
            "Unsupported ShakeMap acceleration-unit conversion: "
            f"{native_unit!r} -> {acceleration_unit!r}."
        )

    if quantity == "velocity":
        # ShakeMap XML commonly stores PGV in cm/s.
        if native == "":
            native = "cm/s"

        if native == velocity_unit:
            return numeric

        if native == "cm/s" and velocity_unit == "m/s":
            return numeric / 100.0

        if native == "m/s" and velocity_unit == "cm/s":
            return numeric * 100.0

        raise ValueError(
            "Unsupported ShakeMap velocity-unit conversion: "
            f"{native_unit!r} -> {velocity_unit!r}."
        )

    if quantity == "intensity":
        return numeric

    raise ValueError(
        f"Unsupported ShakeMap quantity: {quantity!r}."
    )


def _validate_sigma_ln(
    value: float,
) -> float:
    sigma = float(value)

    if not isfinite(sigma) or sigma < 0.0:
        raise ValueError(
            f"Invalid ShakeMap sigma_ln value: {value!r}."
        )

    return sigma


__all__ = [
    "ScenarioEvent",
    "GroundMotionProvider",
    "GroundMotionContext",
]
