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
"""Fourier response of a damped, single-degree-of-freedom oscillator."""

import numpy as np
import pytest

from shakelab.engineering.response import (
    fourier_integration,
    sdof_response_spectrum,
)


@pytest.mark.parametrize("nsamp", [99, 100])
def test_periodic_response(nsamp):
    """Steady solution of u'' + 2*zeta*w0*u' + w0**2*u = -cos(w*t)."""
    delta = 0.01
    period = 0.4
    zeta = 0.08
    w0 = 2 * np.pi / period
    w = 2 * np.pi * 3 / (nsamp * delta)
    phase = w * np.arange(nsamp) * delta
    acc = np.cos(phase)
    u = -np.exp(1j * phase) / (w0**2 - w**2 + 2j * zeta * w0 * w)
    expected = (u.real, (1j * w * u).real, acc - w**2 * u.real)

    result = fourier_integration(acc, delta, period, zeta, nc=0)
    for actual, target in zip(result, expected):
        assert actual.shape == (nsamp,)
        # FFT and trigonometric roundoff, including near the zero crossings.
        np.testing.assert_allclose(actual, target, rtol=1e-12, atol=1e-13)


@pytest.mark.parametrize("nc", [1, 2])
def test_fourier_padding(nc):
    """Implicit padding must agree with explicit zeros on the same grid."""
    acc = np.array([0., 1., -0.5, 0., 0., 0., 0.])
    padded = np.pad(acc, (0, nc * len(acc)))
    expected = fourier_integration(padded, 0.02, 0.4, nc=0)
    for actual, target in zip(fourier_integration(acc, 0.02, 0.4, nc=nc),
                              expected):
        np.testing.assert_array_equal(actual, target[:len(acc)])


def test_fourier_spectrum():
    """The public spectrum method returns peaks of the padded histories."""
    acc = np.array([0., 0.5, -0.25, 0., 0.])
    periods = [0.1, 0.4]
    spectrum = sdof_response_spectrum(acc, 0.01, periods, method="fourier")
    for i, period in enumerate(periods):
        histories = fourier_integration(acc, 0.01, period)
        for peak, history in zip(spectrum[:3], histories):
            assert peak[i] == np.max(np.abs(history))


@pytest.mark.parametrize("nc", [-1, 1.5])
def test_invalid_padding(nc):
    with pytest.raises(ValueError, match="nc"):
        fourier_integration(np.ones(5), 0.1, 1., nc=nc)
