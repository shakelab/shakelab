"""Point-only precomputed intensity measures, distinct from predictions."""

from __future__ import annotations

from copy import deepcopy
from dataclasses import dataclass, replace
from types import MappingProxyType
from typing import Any, Mapping, Sequence

import numpy as np

from shakelab.groundmotion.providers import ScenarioEvent
from shakelab.libutils.geodeticN import WgsMesh


@dataclass(frozen=True, eq=False)
class ObservationLayer:
    """Station IMT values in declared linear units, not medians."""

    imt: str
    unit: str
    values: np.ndarray

    def __post_init__(self):
        values = np.array(self.values, dtype=float, copy=True)
        if values.ndim != 1:
            raise ValueError("Station IMTs must be one-dimensional.")
        values[~np.isfinite(values) | (values < 0)] = np.nan
        values.setflags(write=False)
        object.__setattr__(self, "values", values)

    @property
    def valid(self) -> np.ndarray:
        """Mask of available observations (zero is a valid observation)."""
        return np.isfinite(self.values)


class GroundMotionObservations:
    """A collection of station IMTs, without spatial prediction."""

    def __init__(
        self, event: ScenarioEvent, mesh: WgsMesh,
        station_codes: Sequence[str],
        layers: Mapping[str, ObservationLayer],
        provenance: Mapping[str, Any],
    ):
        codes = tuple(station_codes)
        if mesh.shape != (len(codes),) or len(set(codes)) != len(codes):
            raise ValueError("Unique station codes must align with nodes.")
        if not codes or not layers:
            raise ValueError("Observations require stations and IMTs.")
        for key, layer in layers.items():
            if key != layer.imt or layer.values.shape != mesh.shape:
                raise ValueError("Observation IMT and shape must align.")
        self._event = replace(
            event, source_parameters=deepcopy(dict(
                event.source_parameters or {},
            )), origin_time=deepcopy(event.origin_time),
        )
        self.mesh = mesh
        self.station_codes = codes
        self.layers = MappingProxyType(dict(layers))
        self._provenance = deepcopy(dict(provenance))

    @property
    def event(self) -> ScenarioEvent:
        return deepcopy(self._event)

    @property
    def provenance(self) -> dict[str, Any]:
        return deepcopy(self._provenance)

    @property
    def imts(self) -> tuple[str, ...]:
        return tuple(self.layers)

    def __getitem__(self, imt: str) -> ObservationLayer:
        return self.layers[imt]


def read_imt_points(
    event: ScenarioEvent, provider, imts: str | Sequence[str],
    *, station_codes: Sequence[str] | None = None,
) -> GroundMotionObservations:
    """Read precomputed station values on their original coordinates."""
    reader = getattr(provider, "read_points", None)
    if not callable(reader):
        raise TypeError("Provider does not support station IMT products.")
    return reader(event, imts, station_codes=station_codes)
