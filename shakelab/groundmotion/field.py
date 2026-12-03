"""Standalone spatial ground-motion evaluation, independent of exposure."""

from __future__ import annotations

from copy import deepcopy
from dataclasses import replace
from types import MappingProxyType
from typing import Any, Mapping, Sequence
import warnings

from shakelab.groundmotion.providers import ScenarioEvent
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
        Exact model IMT identifiers, in requested order.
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
