"""Linear ground-motion results shared by direct and spatial evaluation."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np


@dataclass(frozen=True, eq=False)
class GroundMotionLayer:
    """
    One IMT evaluated on a common node domain.

    Median is in linear units; uncertainty components are standard
    deviations of ln(IM). Missing uncertainty is NaN, not zero. Optional
    tau and phi remain None when the model does not provide them.
    """

    imt: str
    unit: str | None
    median: np.ndarray
    sigma_ln: np.ndarray
    tau_ln: np.ndarray | None = None
    phi_ln: np.ndarray | None = None

    def __post_init__(self) -> None:
        shape = np.shape(self.median)
        for name in ("median", "sigma_ln", "tau_ln", "phi_ln"):
            value = getattr(self, name)
            if value is None and name in ("tau_ln", "phi_ln"):
                continue
            array = np.array(value, dtype=float, copy=True, order="C")
            if array.shape != shape:
                raise ValueError(f"{name} must match the median shape.")
            valid = np.isfinite(array)
            if name == "median":
                valid &= array > 0.0
            else:
                valid &= array >= 0.0
            array[~valid] = np.nan
            array.setflags(write=False)
            object.__setattr__(self, name, array)

    @property
    def valid(self) -> np.ndarray:
        """Mask of valid linear medians."""
        return np.isfinite(self.median)

    @property
    def sigma_valid(self) -> np.ndarray:
        """Mask of available total log-space uncertainty."""
        return np.isfinite(self.sigma_ln)

    @property
    def shape(self) -> tuple[int, ...]:
        """Shape shared by all components."""
        return self.median.shape

    def reshape(self, shape: tuple[int, ...]) -> GroundMotionLayer:
        """Return a layer on an equivalent C-order logical domain."""
        def component(value):
            return None if value is None else value.reshape(shape)

        return GroundMotionLayer(
            self.imt, self.unit, self.median.reshape(shape),
            self.sigma_ln.reshape(shape),
            component(self.tau_ln), component(self.phi_ln),
        )
