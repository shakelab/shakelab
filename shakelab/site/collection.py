"""Geographically located sites with node-aligned physical properties."""

from __future__ import annotations

from collections.abc import Mapping
from types import MappingProxyType
from typing import Any

import numpy as np

from shakelab.libutils.geodeticN import WgsMesh, WgsPoint


class SiteCollection:
    """
    Associate physical site properties with a geographic mesh.

    Parameters
    ----------
    mesh : WgsMesh or WgsPoint or sequence of WgsPoint
        Structured or unstructured site locations.
    parameters : mapping, optional
        Scalars or arrays with exactly the mesh shape, in scientific
        units. Scalars are broadcast. No implicit defaults are added.

    Notes
    -----
    Logical shape does not imply regular spacing or connectivity.
    Numeric, boolean and text properties are supported. Physical
    validation belongs to the consuming algorithm.
    """

    __slots__ = ("_mesh", "_parameters")

    def __init__(
        self, mesh, parameters: Mapping[str, Any] | None = None,
    ) -> None:
        if isinstance(mesh, WgsPoint):
            mesh = WgsMesh([mesh])
        elif not isinstance(mesh, WgsMesh):
            mesh = WgsMesh(mesh)
        if parameters is not None and not isinstance(parameters, Mapping):
            raise TypeError("parameters must be a mapping.")
        self._mesh = mesh
        self._parameters = {}
        for name, value in (parameters or {}).items():
            if not isinstance(name, str) or not name.strip():
                raise ValueError("Site parameter names must be nonempty.")
            self._parameters[name] = self.align(value, name=name)

    @property
    def mesh(self) -> WgsMesh:
        """Geographic locations."""
        return self._mesh

    @property
    def shape(self) -> tuple[int, ...]:
        """Logical shape of the sites."""
        return self.mesh.shape

    @property
    def size(self) -> int:
        """Number of sites."""
        return self.mesh.size

    def __len__(self) -> int:
        return self.size

    def align(self, value, *, name: str = "parameter") -> np.ndarray:
        """Broadcast a scalar or copy a property of the exact site shape."""
        if np.ma.isMaskedArray(value):
            raise TypeError(f"{name} must not be a masked array.")
        array = np.asarray(value)
        if array.dtype.kind not in "biufU":
            raise TypeError(
                f"{name} must contain real, boolean or text values."
            )
        if array.ndim == 0:
            array = np.full(self.shape, array.item(), dtype=array.dtype)
        elif array.shape != self.shape:
            raise ValueError(
                f"{name} shape {array.shape} does not match {self.shape}."
            )
        return np.array(array, copy=True, order="C")

    @property
    def parameters(self) -> Mapping[str, np.ndarray]:
        """Independent copies of all node-aligned properties."""
        return MappingProxyType(self.to_parameters())

    def __getitem__(self, name: str) -> np.ndarray:
        """Return a copy of one aligned site property."""
        return self._parameters[name].copy()

    def to_parameters(self, *, flat: bool = False) -> dict[str, np.ndarray]:
        """Return property copies, optionally flattened in C order."""
        return {
            name: (value.ravel() if flat else value).copy()
            for name, value in self._parameters.items()
        }
