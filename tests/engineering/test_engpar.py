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
"""Acceleration input and integrated ground-motion peaks."""

import numpy as np
import pytest

from shakelab.engineering import engpar
from shakelab.engineering.imtdata import _component_imts
from shakelab.signals.base import Record


def _record(units):
    return Record(
        data=[2., 2., 2., 2., 2.],
        delta=0.25,
        time="2025-01-01T00:00:00",
        units=units,
    )


@pytest.mark.parametrize("calculate", [
    engpar.arias_intensity,
    engpar.cumulative_absolute_velocity,
    engpar.bracketed_duration,
    engpar.significant_duration,
    lambda r: engpar.sdof_peak_response_spectrum(r, [1.]),
    lambda r: engpar.sdof_time_response(r, 1.),
    lambda r: engpar.sdof_interstory_drift(r, 1.),
    lambda r: engpar.ResponseSpectrum(r).compute([1.]),
    lambda r: engpar.ResponseSpectrum(r).pga,
    lambda r: engpar.ResponseSpectrum(r).pgv,
    lambda r: engpar.ResponseSpectrum(r).pgd,
])
@pytest.mark.parametrize("units", ["m/s", "counts", "cm/s^2", "g"])
def test_incompatible_motion(calculate, units):
    """Refuse other quantities and scales rather than treating them as SI."""
    with pytest.raises(ValueError, match="acceleration"):
        calculate(_record(units))


@pytest.mark.parametrize("units", [None, "", "  "])
def test_undeclared_units(units):
    """Previously unlabelled input stays usable with an explicit warning."""
    with pytest.warns(UserWarning, match="units") as caught:
        value = engpar.cumulative_absolute_velocity(_record(units))
    assert len(caught) == 1
    assert value == 2.


@pytest.mark.parametrize("units", [
    "M/S**2", " m/s^2 ", "m/s²", "m/s2", "mps2",
])
def test_si_acceleration(units):
    """Integrate a constant acceleration over exactly one second."""
    record = _record(units)
    assert engpar.cumulative_absolute_velocity(record) == 2.
    assert engpar.arias_intensity(record) == pytest.approx(
        2. * np.pi / 9.80665, rel=1.e-14, abs=0.
    )
    assert record.head.units == units


def test_component_imts():
    """Differentiating a velocity copy gives acceleration, not velocity."""
    record = _record("m/s")
    record.data = np.arange(5) * 0.5
    result = _component_imts(record, [1.], 0.05)
    assert result["PGV"] == 2.
    assert result["PGA"] == 2.
    assert record.head.units == "m/s"
    np.testing.assert_array_equal(record.data, np.arange(5) * 0.5)
    with pytest.raises(ValueError, match="velocity"):
        _component_imts(_record("counts"), [1.], 0.05)


@pytest.mark.parametrize("sign", [-1, 1])
def test_ground_motion_peaks(sign):
    """For constant a over T, v(T) = a*T and d(T) = a*T**2/2."""
    record = _record("m/s**2")
    record.data = sign * np.full(5, 2.)
    original = record.data.copy()
    response = engpar.ResponseSpectrum(record)
    assert response.pga == 2.
    assert response.pgv == 2.
    assert response.pgd == 1.
    np.testing.assert_array_equal(record.data, original)


def test_velocity_peak_before_end():
    """A pulse and its opposite leave zero final velocity."""
    record = _record("m/s**2")
    record.data = [0., 2., 0., -2., 0.]
    response = engpar.ResponseSpectrum(record)
    assert response.pgv == 0.5
    assert response.pgd == 0.25
