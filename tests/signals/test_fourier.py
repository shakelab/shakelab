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
Unit tests for :mod:`shakelab.signals.fourier`.

The tests check the frequency axes and efficient lengths, the scaling
of the transforms against analytical amplitudes, the Butterworth
responses against their defining formula and the causality of the
minimum-phase version, the cosine band-pass window, the regularized
inversion and the smoothing kernels.
"""

from __future__ import annotations

import numpy as np
import pytest
from scipy import signal

from shakelab.signals import fourier


# ----------------------------------------------------------------------------
# Axes and transforms
# ----------------------------------------------------------------------------


@pytest.mark.parametrize("nsamp, expected", [(10, 6), (11, 6), (1, 1)])
def test_rfft_length(nsamp, expected):
    """The one-sided length is nsamp // 2 + 1."""
    assert fourier.rfft_length(nsamp) == expected
    assert fourier.frequency_axis(0.1, nsamp).size == expected


def test_axes():
    """Frequency axis, inverse length and frequency ranges."""
    np.testing.assert_allclose(
        fourier.frequency_axis(0.1, 10), [0, 1, 2, 3, 4, 5]
    )
    assert fourier.irfft_length(0.01, 1.0) == 100
    np.testing.assert_allclose(
        fourier.frequency_range(1, 100, 3), [1, 10, 100]
    )
    np.testing.assert_allclose(
        fourier.frequency_range(1, 3, 3, log=False), [1, 2, 3]
    )


def test_transform_scaling_and_round_trip():
    """
    X(f) = delta * DFT approximates the continuous transform.

    A sine of unit amplitude lasting T seconds has |X| = T / 2 at its
    frequency.
    """
    delta = 0.01
    t = np.arange(1000) * delta
    x = np.sin(2.0 * np.pi * 5.0 * t)

    spectrum = fourier.fft(x, delta)
    k = np.argmin(np.abs(fourier.frequency_axis(delta, x.size) - 5.0))

    assert np.abs(spectrum[k]) == pytest.approx(5.0)
    np.testing.assert_allclose(
        fourier.ifft(spectrum, delta, x.size), x, atol=1e-12
    )


def test_dft_equals_fft_at_bin_frequencies():
    """At the DFT bins dft gives the values of fft, along any axis."""
    rng = np.random.default_rng(3)
    data = rng.standard_normal((4, 300))
    spectrum = fourier.fft(data, 0.01)
    freq = fourier.frequency_axis(0.01, 300)[[0, 7, 31, 150]]

    np.testing.assert_allclose(
        fourier.dft(data, 0.01, freq), spectrum[:, [0, 7, 31, 150]],
        atol=1e-12,
    )
    np.testing.assert_allclose(
        fourier.dft(data.T, 0.01, freq, axis=0),
        spectrum[:, [0, 7, 31, 150]].T, atol=1e-12,
    )


def test_dft_between_bins():
    """
    A sine of amplitude A lasting T seconds has |X| = A T / 2 also when
    its frequency is not a DFT bin (whole number of cycles in T).
    """
    delta = 0.01
    time = np.arange(1000) * delta
    signal = 2.0 * np.sin(2.0 * np.pi * 5.5 * time)

    assert abs(fourier.dft(signal, delta, 5.5)) == pytest.approx(10.0)
    assert fourier.dft(signal, delta, [5.5, 6.0]).shape == (2,)


def test_dft_errors():
    """Invalid sampling, frequencies and axes are rejected."""
    with pytest.raises(ValueError):
        fourier.dft(np.zeros(10), 0.0, 1.0)
    with pytest.raises(ValueError):
        fourier.dft(np.zeros(10), 0.1, [np.nan])
    with pytest.raises(ValueError):
        fourier.dft(np.zeros(10), 0.1, 1.0, axis=1)


def test_shift_time():
    """An integer shift moves a pulse; the shift is circular."""
    x = np.zeros(16)
    x[3] = 1.0

    np.testing.assert_allclose(
        fourier.shift_time(x, 1.0, 2.0), np.roll(x, 2), atol=1e-12
    )
    np.testing.assert_allclose(
        fourier.shift_time(x, 1.0, -5.0), np.roll(x, -5), atol=1e-12
    )


@pytest.mark.parametrize(
    "nsamp, expected", [(0, 0), (1, 1), (1000, 1000), (1001, 1024)]
)
def test_fast_length(nsamp, expected):
    """Smallest length >= nsamp with prime factors 2, 3 and 5."""
    assert fourier.fast_length(nsamp) == expected


def test_fast_length_errors():
    """Negative lengths are rejected."""
    with pytest.raises(ValueError):
        fourier.fast_length(-1)


# ----------------------------------------------------------------------------
# Butterworth
# ----------------------------------------------------------------------------


@pytest.mark.parametrize("order", [1, 2, 3, 4, 8])
def test_butterworth_zero_phase_amplitude(order):
    """
    The zero-phase response is 1 / sqrt(1 + (f / fc) ** (2 n)).

    The amplitude is 1 / sqrt(2) at the corner for every order, odd
    orders included, and the response is real.
    """
    freq = np.array([0.0, 0.5, 1.0, 2.0, 10.0])
    lowpass = fourier.butterworth(freq, 1.0, order)
    highpass = fourier.butterworth(freq, 1.0, order, btype="highpass")

    np.testing.assert_allclose(
        lowpass, 1.0 / np.sqrt(1.0 + freq ** (2 * order))
    )
    np.testing.assert_allclose(highpass[1:], np.sqrt(
        1.0 - np.abs(lowpass[1:]) ** 2
    ))
    assert highpass[0] == 0.0
    assert np.abs(lowpass[2]) == pytest.approx(1.0 / np.sqrt(2.0))


@pytest.mark.parametrize("btype", ["lowpass", "highpass"])
def test_butterworth_causal_same_amplitude(btype):
    """The causal response has the same amplitude as the zero-phase."""
    freq = np.linspace(0.0, 20.0, 201)
    causal = fourier.butterworth(freq, 2.0, 3, btype, causal=True)
    zero_phase = fourier.butterworth(freq, 2.0, 3, btype)

    np.testing.assert_allclose(np.abs(causal), np.abs(zero_phase),
                               atol=1e-12)
    assert np.any(np.abs(np.angle(causal[1:])) > 0.1)


def test_butterworth_causal_response_is_causal():
    """
    The causal filter leaves no energy before an impulse.

    The zero-phase filter instead gives a response symmetric around the
    impulse.
    """
    delta = 0.01
    pulse = np.zeros(1024)
    pulse[100] = 1.0 / delta
    freq = fourier.frequency_axis(delta, pulse.size)
    spectrum = fourier.fft(pulse, delta)

    causal = fourier.ifft(
        spectrum * fourier.butterworth(freq, 5.0, 4, causal=True),
        delta, pulse.size,
    )
    symmetric = fourier.ifft(
        spectrum * fourier.butterworth(freq, 5.0, 4), delta, pulse.size
    )

    assert np.max(np.abs(causal[:100])) < 1e-3 * np.max(np.abs(causal))
    np.testing.assert_allclose(
        symmetric[80:100], symmetric[101:121][::-1], atol=1e-9
    )


def test_butterworth_errors():
    """Invalid corners, orders and types are rejected."""
    with pytest.raises(ValueError):
        fourier.butterworth([1.0], 0.0)
    with pytest.raises(ValueError):
        fourier.butterworth([1.0], 1.0, order=0)
    with pytest.raises(ValueError):
        fourier.butterworth([1.0], 1.0, order=2.5)
    with pytest.raises(ValueError):
        fourier.butterworth([1.0], 1.0, btype="bandpass")


@pytest.mark.parametrize(
    "corners", [{"lowpass": 5.0}, {"highpass": 2.0},
                {"highpass": 1.0, "lowpass": 10.0}]
)
def test_butterworth_response_digital(corners):
    """
    The digital response is H (causal) or |H|^2 (zero phase).

    One pass is -3 dB at every corner, two passes -6 dB.
    """
    sos = fourier.butterworth_sos(100.0, order=4, **corners)
    freq = np.array(sorted(corners.values()))
    _, expected = signal.sosfreqz(sos, worN=freq, fs=100.0)

    causal = fourier.butterworth_response(freq, 100.0, causal=True,
                                          **corners)
    zero_phase = fourier.butterworth_response(freq, 100.0, **corners)

    np.testing.assert_allclose(causal, expected)
    np.testing.assert_allclose(zero_phase, np.abs(expected) ** 2)
    np.testing.assert_allclose(np.abs(causal), 1.0 / np.sqrt(2.0))
    np.testing.assert_allclose(zero_phase, 0.5)


def test_butterworth_response_shape():
    """The response has the shape of the frequencies."""
    freq = np.linspace(0.0, 50.0, 12).reshape(3, 4)
    response = fourier.butterworth_response(freq, 100.0, lowpass=5.0)

    assert response.shape == (3, 4)
    assert response.dtype == complex


def test_butterworth_sos_errors():
    """Invalid sampling rates, corners and orders are rejected."""
    with pytest.raises(ValueError):
        fourier.butterworth_sos(100.0)
    with pytest.raises(ValueError):
        fourier.butterworth_sos(0.0, lowpass=1.0)
    with pytest.raises(ValueError):
        fourier.butterworth_sos(100.0, lowpass=50.0)
    with pytest.raises(ValueError):
        fourier.butterworth_sos(100.0, highpass=0.0)
    with pytest.raises(ValueError):
        fourier.butterworth_sos(100.0, lowpass=np.nan)
    with pytest.raises(ValueError):
        fourier.butterworth_sos(100.0, highpass=10.0, lowpass=5.0)
    with pytest.raises(ValueError):
        fourier.butterworth_sos(100.0, lowpass=5.0, order=0)
    with pytest.raises(TypeError):
        fourier.butterworth_sos(100.0, lowpass=5.0, order=2.0)
    with pytest.raises(TypeError):
        fourier.butterworth_sos(100.0, lowpass=True)
    with pytest.raises(TypeError):
        fourier.butterworth_sos(100.0, 5.0)
    with pytest.raises(TypeError):
        fourier.butterworth_response([1.0], 100.0, lowpass=5.0, causal=1)


def test_cosine_taper_values():
    """Zero outside f1-f4, one in f2-f3, half-cosine transitions."""
    freq = np.array([0.0, 1.0, 1.5, 2.0, 5.0, 8.0, 8.5, 9.0, 10.0])
    window = fourier.cosine_taper(freq, (1.0, 2.0, 8.0, 9.0))
    np.testing.assert_allclose(
        window, [0.0, 0.0, 0.5, 1.0, 1.0, 1.0, 0.5, 0.0, 0.0], atol=1e-15
    )

    freq = np.linspace(1.0, 2.0, 11)
    expected = 0.5 * (1.0 - np.cos(np.pi * (freq - 1.0)))
    np.testing.assert_allclose(
        fourier.cosine_taper(freq, (1.0, 2.0, 8.0, 9.0)), expected,
        atol=1e-15,
    )


def test_cosine_taper_sharp_edges():
    """Coinciding corners give a rectangular window (zero allowed)."""
    freq = np.array([0.0, 1.0, 5.0, 9.0, 9.5])
    window = fourier.cosine_taper(freq, (0.0, 0.0, 9.0, 9.0))
    np.testing.assert_allclose(window, [1.0, 1.0, 1.0, 1.0, 0.0])


@pytest.mark.parametrize(
    "corners, error",
    [
        ((1.0, 2.0, 3.0), TypeError),
        ("1234", TypeError),
        ((1.0, 2.0, "3", 4.0), TypeError),
        ((1.0, True, 3.0, 4.0), TypeError),
        ((1.0, 2.0, 2.0, 4.0), ValueError),
        ((2.0, 1.0, 3.0, 4.0), ValueError),
        ((-1.0, 2.0, 3.0, 4.0), ValueError),
        ((1.0, 2.0, 3.0, np.inf), ValueError),
    ],
)
def test_cosine_taper_errors(corners, error):
    """Corners must be four ordered, finite, non-negative frequencies."""
    with pytest.raises(error):
        fourier.cosine_taper(np.arange(5.0), corners)


# ----------------------------------------------------------------------------
# Inversion
# ----------------------------------------------------------------------------


def test_inverse_spectrum_relative_waterlevel():
    """The water level is relative to the maximum amplitude."""
    spectrum = np.array([2.0, 1e-3, 1j, 0.0])
    # 60 dB below the maximum: eps = 2e-3.

    water = fourier.inverse_spectrum(spectrum, 60.0, "water")
    np.testing.assert_allclose(water, [0.5, 500.0, -1j, 0.0])

    sharp = fourier.inverse_spectrum(spectrum, 60.0, "sharp")
    np.testing.assert_allclose(sharp, [0.5, 0.0, -1j, 0.0])

    smooth = fourier.inverse_spectrum(spectrum, 60.0, "smooth")
    eps2 = 2e-3 ** 2
    np.testing.assert_allclose(
        smooth,
        [2.0 / (4.0 + eps2), 1e-3 / (1e-6 + eps2), -1j / (1.0 + eps2), 0.0],
    )


def test_inverse_spectrum_is_scale_invariant():
    """Scaling the spectrum scales the inverse by the reciprocal."""
    rng = np.random.default_rng(1)
    spectrum = rng.standard_normal(50) + 1j * rng.standard_normal(50)
    spectrum[10] = 1e-9

    for method in ("water", "sharp", "smooth"):
        base = fourier.inverse_spectrum(spectrum, 40.0, method)
        scaled = fourier.inverse_spectrum(1e5 * spectrum, 40.0, method)
        np.testing.assert_allclose(scaled * 1e5, base)


def test_inverse_spectrum_water_keeps_phase():
    """Clipped values keep the phase of the spectrum."""
    spectrum = np.array([1.0, 1e-6 * np.exp(0.3j)])
    inverse = fourier.inverse_spectrum(spectrum, 20.0, "water")

    assert np.abs(inverse[1]) == pytest.approx(10.0)
    assert np.angle(inverse[1]) == pytest.approx(-0.3)


def test_inverse_spectrum_edge_cases():
    """Null spectra give a null inverse; unknown methods are rejected."""
    np.testing.assert_array_equal(
        fourier.inverse_spectrum(np.zeros(3), 60.0), np.zeros(3)
    )

    with pytest.raises(ValueError):
        fourier.inverse_spectrum(np.ones(3), 60.0, "other")

    with pytest.raises(ValueError):
        fourier.inverse_spectrum(np.zeros(3), 60.0, "other")


# ----------------------------------------------------------------------------
# Smoothing
# ----------------------------------------------------------------------------


@pytest.mark.parametrize("method", ["gaussian", "konno-ohmachi"])
def test_smooth_preserves_constants(method):
    """Normalized kernels leave a constant unchanged."""
    freq = np.linspace(0.0, 10.0, 200)
    values = np.full(freq.size, 3.0)

    np.testing.assert_allclose(
        fourier.smooth(freq, values, method=method), 3.0
    )


@pytest.mark.parametrize("method", ["gaussian", "konno-ohmachi"])
def test_smooth_reduces_noise_and_keeps_zero_frequency(method):
    """Smoothing reduces scatter; the zero-frequency value is kept."""
    rng = np.random.default_rng(0)
    freq = np.linspace(0.0, 50.0, 2001)
    values = 1.0 + 0.5 * rng.standard_normal(freq.size)

    smoothed = fourier.smooth(freq, values, method=method)

    assert smoothed[0] == values[0]
    assert np.std(smoothed[200:]) < 0.25 * np.std(values[200:])


def test_konno_ohmachi_window():
    """
    The Konno-Ohmachi window follows its definition.

    Two values at f = fc and at b * log10(f / fc) = pi / 2 have weights
    1 and (2 / pi) ** 4.
    """
    b = 40.0
    fc = 1.0
    f2 = fc * 10.0 ** (np.pi / 2.0 / b)
    freq = np.array([fc, f2])
    values = np.array([1.0, 0.0])

    smoothed = fourier.smooth(
        freq, values, method="konno-ohmachi", center=[fc], bandwidth=b
    )
    weight = (2.0 / np.pi) ** 4

    assert smoothed[0] == pytest.approx(1.0 / (1.0 + weight))


def test_smooth_at_center_frequencies():
    """Smoothed values can be computed at chosen frequencies."""
    freq = np.linspace(0.0, 10.0, 501)
    smoothed = fourier.smooth(
        freq, freq ** 0, method="konno-ohmachi", center=[0.0, 1.0, 5.0]
    )

    assert np.isnan(smoothed[0])
    np.testing.assert_allclose(smoothed[1:], 1.0)


def test_smooth_errors():
    """Unknown methods and invalid parameters are rejected."""
    freq = np.linspace(0.0, 1.0, 5)

    with pytest.raises(ValueError):
        fourier.smooth(freq, freq, method="boxcar")
    with pytest.raises(ValueError):
        fourier.smooth(freq, freq, sigma=0.0)
    with pytest.raises(ValueError):
        fourier.smooth(freq, freq, method="konno-ohmachi", bandwidth=0.0)
    with pytest.raises(ValueError):
        fourier.smooth(freq, freq[:3])


def test_smooth_options_of_the_method_by_name():
    """
    Options go by name and belong to the method.

    sigma was accepted and ignored by Konno-Ohmachi, and the method
    could be the third positional argument.
    """
    freq = np.linspace(0.0, 1.0, 5)

    with pytest.raises(TypeError, match="gaussian"):
        fourier.smooth(freq, freq, method="konno-ohmachi", sigma=0.1)
    with pytest.raises(TypeError, match="gaussian"):
        fourier.smooth(freq, freq, method="konno-ohmachi", truncation=2.0)
    with pytest.raises(TypeError, match="konno-ohmachi"):
        fourier.smooth(freq, freq, bandwidth=40.0)
    with pytest.raises(TypeError):
        fourier.smooth(freq, freq, "gaussian")
    with pytest.raises(TypeError):
        fourier.smooth_amplitude(freq, freq, "gaussian")
    with pytest.raises(TypeError, match="gaussian"):
        fourier.smooth_amplitude_phase(
            freq, freq + 1j, method="konno-ohmachi", sigma=0.1
        )
    np.testing.assert_array_equal(
        fourier.smooth(freq, freq),
        fourier.smooth(freq, freq, sigma=0.2, truncation=3.0),
    )
    np.testing.assert_array_equal(
        fourier.smooth(freq, freq, method="konno-ohmachi"),
        fourier.smooth(freq, freq, method="konno-ohmachi", bandwidth=40.0),
    )


def test_smooth_amplitude_keeps_phase():
    """Amplitude smoothing leaves the phase unchanged."""
    rng = np.random.default_rng(1)
    freq = np.linspace(0.0, 10.0, 300)
    spectrum = (1.0 + 0.3 * rng.random(300)) * np.exp(
        1j * rng.uniform(-np.pi, np.pi, 300)
    )

    for log in (True, False):
        smoothed = fourier.smooth_amplitude(freq, spectrum, log=log)
        np.testing.assert_allclose(
            np.angle(smoothed), np.angle(spectrum), atol=1e-12
        )


def test_smooth_amplitude_phase_unwraps_phase():
    """
    A linear phase (a pure delay) survives smoothing.

    The wrapped phase jumps by 2 pi; averaging it without unwrapping
    would distort the delay.
    """
    freq = np.linspace(0.0, 10.0, 1001)
    spectrum = 2.0 * np.exp(-2j * np.pi * freq * 0.7)

    smoothed = fourier.smooth_amplitude_phase(freq, spectrum, sigma=0.01)

    np.testing.assert_allclose(np.abs(smoothed), 2.0)
    inner = slice(100, 900)
    np.testing.assert_allclose(
        np.unwrap(np.angle(smoothed))[inner],
        np.unwrap(np.angle(spectrum))[inner],
        atol=1e-2,
    )
