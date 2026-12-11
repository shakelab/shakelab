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
Unit tests for :mod:`shakelab.signals.spectrum`.

The tests cover the construction from spectral values and from time
series, the round trip with Record for even and odd lengths, the
metadata contract, arithmetic, filtering, interpolation, inversion and
smoothing.
"""

from __future__ import annotations

import numpy as np
import pytest

from shakelab.libutils.timeN import Date
from shakelab.signals.base import Record
from shakelab.signals.spectrum import Spectrum

START = "2026-01-01T00:00:00"


def _noise(nsamp=1000, delta=0.01, seed=0):
    """Record of white noise with metadata."""
    rng = np.random.default_rng(seed)
    return Record(
        data=rng.standard_normal(nsamp),
        delta=delta,
        time=START,
        sid="XX.STA..HHZ",
        units="m/s",
    )


# ----------------------------------------------------------------------------
# Construction
# ----------------------------------------------------------------------------


def test_spectrum_from_values():
    """The constructor takes spectral values, e.g. a transfer function."""
    spectrum = Spectrum(np.ones(6), delta=0.1, nsamp=10)

    assert spectrum.nfreq == len(spectrum) == 6
    assert spectrum.nsamp == 10
    assert spectrum.dfreq == pytest.approx(1.0)
    np.testing.assert_allclose(spectrum.frequency, [0, 1, 2, 3, 4, 5])
    assert spectrum.data.dtype.kind == "c"
    assert Spectrum(np.ones(6), delta=0.1).nsamp == 10
    assert Spectrum(np.ones(6), delta=0.1, nsamp=11).nsamp == 11


def test_spectrum_length_mismatch():
    """nsamp must match the number of spectral values."""
    with pytest.raises(ValueError):
        Spectrum(np.ones(6), delta=0.1, nsamp=20)
    with pytest.raises(ValueError):
        Spectrum(np.ones((2, 3)), delta=0.1)


def test_spectrum_from_samples():
    """The spectrum of a sine has amplitude T/2 at its frequency."""
    delta = 0.01
    t = np.arange(1000) * delta
    spectrum = Spectrum.from_samples(np.sin(2 * np.pi * 5.0 * t), delta)
    k = np.argmin(np.abs(spectrum.frequency - 5.0))

    assert spectrum.amplitude[k] == pytest.approx(5.0)
    assert spectrum.delta == delta
    assert spectrum.nsamp == 1000


@pytest.mark.parametrize("nsamp", [1000, 1001])
def test_record_round_trip(nsamp):
    """Record -> Spectrum -> Record restores data and metadata."""
    record = _noise(nsamp)
    spectrum = record.to_spectrum()
    restored = spectrum.to_record()

    np.testing.assert_allclose(restored.data, record.data, atol=1e-12)
    assert spectrum.nsamp == restored.nsamp == nsamp
    assert restored.time == Date(START)
    assert restored.sid == record.sid
    assert restored.head.units == "m/s"
    assert restored.head._parent is restored

    other = Record.from_spectrum(spectrum)
    np.testing.assert_allclose(other.data, record.data, atol=1e-12)
    assert other.sid == record.sid and other.head._parent is other


def test_record_from_spectrum_builds_a_record():
    """
    Record.from_spectrum is a classmethod that builds a record.

    It replaced the samples and the header of an existing record, and
    accepted any object with a to_record method.
    """
    spectrum = _noise().to_spectrum()
    record = Record.from_spectrum(spectrum)

    assert isinstance(record, Record)
    np.testing.assert_array_equal(record.data, spectrum.to_record().data)

    class Other:
        def to_record(self):
            return Record(data=[1.0, 2.0], delta=0.1)

    with pytest.raises(TypeError):
        Record.from_spectrum(Other())
    with pytest.raises(TypeError):
        Record.from_spectrum(spectrum.data)
    with pytest.raises(ValueError):
        Record.from_spectrum(Spectrum(np.ones(5)))


def test_from_record_copies_metadata_without_parent():
    """The spectrum header is a copy, not linked to the record."""
    record = _noise()
    spectrum = Spectrum.from_record(record)

    assert spectrum.head is not record.head
    assert spectrum.head._parent is None
    spectrum.head.sid = "XX.OTHER..HHZ"
    assert record.sid == "XX.STA..HHZ"


def test_from_record_errors():
    """Only Records with a sampling interval can be transformed."""
    with pytest.raises(TypeError):
        Spectrum.from_record(np.zeros(10))
    with pytest.raises(ValueError):
        Record(data=np.zeros(10)).to_spectrum()


def test_copy_and_text(capsys):
    """Copies are independent; text representations are compact."""
    spectrum = _noise().to_spectrum()
    copied = spectrum.copy()
    copied.data[1] = 0.0
    copied.head.sid = "XX.OTHER..HHZ"

    assert spectrum.data[1] != 0.0
    assert spectrum.head.sid == "XX.STA..HHZ"
    assert repr(spectrum).startswith("Spectrum(sid='XX.STA..HHZ'")

    spectrum.info()
    assert "501 frequencies" in capsys.readouterr().out


def test_spectrum_summary_line():
    """
    The description follows the line of a Record.

    It read "source identifier ..., frequency step ... Hz, time series
    of ... samples at ... s".
    """
    spectrum = _noise(1000).to_spectrum()

    assert spectrum.summary() == (
        "Spectrum XX.STA..HHZ: 501 frequencies, 0 - 50 Hz, step 0.1 Hz, "
        "from 1000 samples at 100 Hz, units m/s (time series)"
    )
    assert str(spectrum) == spectrum.summary()
    assert Spectrum(np.ones(5)).summary() == (
        "Spectrum None: 5 frequencies, from 8 samples, no sampling rate"
    )

    odd = _noise(1001).to_spectrum()
    odd.head.eid = "ev1"
    assert odd.summary().endswith(
        "0 - 49.95 Hz, step 0.0999 Hz, from 1001 samples at 100 Hz, "
        "units m/s (time series), event ev1"
    )


def test_spectrum_indexing():
    """
    Integers give values; slices and arrays raise TypeError.

    A slice returned an array: a part of a spectrum is not a spectrum.
    """
    spectrum = _noise().to_spectrum()

    assert spectrum[3] == spectrum.data[3]
    assert spectrum[-1] == spectrum.data[-1]
    assert spectrum[np.int64(2)] == spectrum.data[2]
    assert list(spectrum) == list(spectrum.data)

    for key in (slice(1, 3), [1, 2], np.array([1, 2]), 1.0, True):
        with pytest.raises(TypeError, match="spectrum.data"):
            spectrum[key]
    with pytest.raises(IndexError):
        spectrum[501]


# ----------------------------------------------------------------------------
# Arithmetic
# ----------------------------------------------------------------------------


def test_spectrum_arithmetic():
    """Products and ratios with scalars and compatible spectra."""
    spectrum = _noise().to_spectrum()

    np.testing.assert_allclose((spectrum * 2).data, 2 * spectrum.data)
    np.testing.assert_allclose((2 * spectrum).data, 2 * spectrum.data)
    np.testing.assert_allclose(
        (spectrum / np.float32(2)).data, spectrum.data / 2
    )
    ratio = spectrum / spectrum
    np.testing.assert_allclose(ratio.data, 1.0)


def test_spectrum_addition_and_subtraction():
    """
    + and - combine numbers and spectra on the same axis.

    The spectrum of a sum of records is the sum of their spectra.
    """
    first = _noise(seed=1)
    second = _noise(seed=2)
    a, b = first.to_spectrum(), second.to_spectrum()

    total = a + b
    np.testing.assert_allclose(
        total.data, (first + second).to_spectrum().data, atol=1e-12
    )
    assert total.head.sid == a.head.sid and total is not a
    np.testing.assert_allclose((a - b).data, a.data - b.data)
    np.testing.assert_allclose((a + 1).data, a.data + 1)
    np.testing.assert_allclose((1 + a).data, a.data + 1)
    np.testing.assert_allclose((a - 1j).data, a.data - 1j)
    np.testing.assert_allclose((1 - a).data, 1 - a.data)
    np.testing.assert_allclose(sum([a, b, a]).data, 2 * a.data + b.data)

    without_delta = Spectrum(np.ones(5))
    np.testing.assert_allclose((without_delta + without_delta).data, 2.0)


def test_spectrum_numpy_operands():
    """
    NumPy numbers keep the Spectrum; NumPy functions raise TypeError.

    np.float64(2) * spectrum returned an array of values.
    """
    spectrum = _noise().to_spectrum()

    assert isinstance(np.float64(2.0) * spectrum, Spectrum)
    assert isinstance(np.float32(1.0) + spectrum, Spectrum)
    with pytest.raises(TypeError):
        np.abs(spectrum)
    np.testing.assert_array_equal(np.asarray(spectrum), spectrum.data)


def test_spectrum_arithmetic_errors():
    """Incompatible axes, zero and unsupported operands are rejected."""
    spectrum = _noise(1000).to_spectrum()

    with pytest.raises(ValueError):
        spectrum / _noise(500).to_spectrum()
    with pytest.raises(ValueError):
        spectrum + _noise(1000, delta=0.02).to_spectrum()
    with pytest.raises(ValueError):
        spectrum - Spectrum(spectrum.data, nsamp=spectrum.nsamp)
    with pytest.raises(ZeroDivisionError):
        spectrum / 0
    with pytest.raises(TypeError):
        spectrum * "2"
    with pytest.raises(TypeError):
        spectrum + "2"
    with pytest.raises(TypeError):
        2 / spectrum
    with pytest.raises(TypeError):
        spectrum * _noise(1000)
    with pytest.raises(TypeError):
        spectrum + True


# ----------------------------------------------------------------------------
# Processing
# ----------------------------------------------------------------------------


def test_spectrum_filter_butterworth():
    """The zero-phase filter is |H|^2: a quarter of the power."""
    spectrum = Spectrum(np.ones(501), delta=0.01, nsamp=1000)
    spectrum.filter(lowpass=10.0, order=3)
    k = np.argmin(np.abs(spectrum.frequency - 10.0))

    assert spectrum.amplitude[k] == pytest.approx(0.5)
    assert spectrum.amplitude[0] == pytest.approx(1.0)
    assert np.all(spectrum.phase == 0.0)


def test_spectrum_filter_causal():
    """causal=True applies H, -3 dB at the corner, minimum phase."""
    from shakelab.signals import fourier

    spectrum = Spectrum(np.ones(501), delta=0.01, nsamp=1000)
    spectrum.filter(lowpass=10.0, order=3, causal=True)
    expected = fourier.butterworth_response(
        spectrum.frequency, 100.0, lowpass=10.0, order=3, causal=True
    )
    k = np.argmin(np.abs(spectrum.frequency - 10.0))

    np.testing.assert_allclose(spectrum.data, expected)
    assert spectrum.amplitude[k] == pytest.approx(1 / np.sqrt(2))
    assert np.any(np.abs(np.angle(spectrum.data[1:])) > 0.1)


@pytest.mark.parametrize("causal", [False, True])
def test_spectrum_filter_equals_record_filter(causal):
    """
    Spectrum.filter is the filter of Record.filter.

    Before, the zero-phase spectrum filter was |H| (-3 dB) against
    |H|^2 (-6 dB) of the record, and the band-pass was the product of
    two analog filters, not the digital band-pass of the record.
    """
    record = _noise(20000, seed=3)
    expected = record.copy()
    expected.filter(highpass=0.5, lowpass=10.0, causal=causal)

    spectrum = record.to_spectrum()
    spectrum.filter(highpass=0.5, lowpass=10.0, causal=causal)
    filtered = spectrum.to_samples()
    middle = slice(3000, 17000)

    np.testing.assert_allclose(
        filtered[middle], expected.data[middle], rtol=0, atol=1e-10
    )


def test_spectrum_filter_sharp_and_errors():
    """The sharp filter zeroes the stop band; bad options raise."""
    spectrum = Spectrum(np.ones(501), delta=0.01, nsamp=1000)
    spectrum.filter(highpass=5.0, lowpass=10.0, method="sharp")
    freq = spectrum.frequency
    band = (freq >= 5.0) & (freq <= 10.0)

    assert np.all(spectrum.data[band] == 1.0)
    assert np.all(spectrum.data[~band] == 0.0)

    with pytest.raises(ValueError):
        spectrum.filter()
    with pytest.raises(ValueError):
        spectrum.filter(lowpass=1.0, method="chebyshev")


@pytest.mark.parametrize("method", ["butterworth", "sharp"])
def test_spectrum_filter_validation(method):
    """Corners are validated as in Record.filter; options by name."""
    spectrum = Spectrum(np.ones(501), delta=0.01, nsamp=1000)

    with pytest.raises(ValueError):
        spectrum.copy().filter(lowpass=80.0, method=method)
    with pytest.raises(ValueError):
        spectrum.copy().filter(highpass=10.0, lowpass=5.0, method=method)
    with pytest.raises(ValueError):
        spectrum.copy().filter(lowpass=-1.0, method=method)
    with pytest.raises(TypeError):
        spectrum.copy().filter(lowpass="5", method=method)
    with pytest.raises(TypeError):
        spectrum.copy().filter(5.0)
    with pytest.raises(ValueError):
        Spectrum(np.ones(501)).filter(lowpass=5.0, method=method)


def test_spectrum_filter_sharp_rejects_causal():
    """An ideal filter has zero phase: causal=True is an error."""
    spectrum = Spectrum(np.ones(501), delta=0.01, nsamp=1000)

    with pytest.raises(ValueError, match="causal"):
        spectrum.filter(lowpass=10.0, method="sharp", causal=True)
    with pytest.raises(TypeError):
        spectrum.filter(lowpass=10.0, method="sharp", causal=1)
    assert np.all(spectrum.data == 1.0)


def test_spectrum_filter_matches_record_band():
    """Filtering in frequency removes the components outside the band."""
    t = np.arange(4000) * 0.01
    low = np.sin(2 * np.pi * 0.5 * t)
    record = Record(data=low + np.sin(2 * np.pi * 20.0 * t), delta=0.01)

    spectrum = record.to_spectrum()
    spectrum.filter(lowpass=5.0, order=8)
    filtered = spectrum.to_samples()

    np.testing.assert_allclose(filtered, low, atol=1e-3)


def test_spectrum_interpolate():
    """Linear interpolation of real and imaginary parts."""
    spectrum = Spectrum(
        np.array([0, 1 + 1j, 2 + 4j]), delta=0.25, nsamp=4
    )

    np.testing.assert_allclose(
        spectrum.interpolate([0.5, 1.5]), [0.5 + 0.5j, 1.5 + 2.5j]
    )
    with pytest.raises(ValueError):
        spectrum.interpolate([3.0])


def test_spectrum_invert():
    """The regularized inverse of a flat spectrum is its reciprocal."""
    spectrum = Spectrum(np.full(6, 2.0 + 0j), delta=0.1, nsamp=10)
    spectrum.invert(waterlevel=120, method="sharp")

    np.testing.assert_allclose(spectrum.data, 0.5)


def test_spectrum_invert_defaults():
    """The default inverse uses a water level 60 dB below the maximum."""
    spectrum = Spectrum(np.array([1.0, 1e-4, 0.5]), delta=0.1, nsamp=4)
    spectrum.invert()

    np.testing.assert_allclose(spectrum.data, [1.0, 1000.0, 2.0])


@pytest.mark.parametrize("method", ["gaussian", "konno-ohmachi"])
def test_spectrum_smooth(method):
    """Smoothing reduces the scatter of a noise spectrum."""
    spectrum = _noise(4096).to_spectrum()
    original = spectrum.copy()

    spectrum.smooth(method=method)

    band = slice(400, 2000)
    assert np.std(np.log(spectrum.amplitude[band])) < 0.5 * np.std(
        np.log(original.amplitude[band])
    )
    assert spectrum.data[0] == pytest.approx(original.data[0])


def test_spectrum_smooth_options():
    """
    smooth (formerly logsmooth) takes its options by name.

    The options of the other method raise TypeError: logsmooth(0.1,
    method="konno-ohmachi") ignored sigma.
    """
    from shakelab.signals import fourier

    spectrum = _noise(1024).to_spectrum()
    expected = spectrum.copy()
    expected.data = fourier.smooth_amplitude_phase(
        spectrum.frequency, spectrum.data, method="konno-ohmachi",
        bandwidth=20.0,
    )
    spectrum.smooth(method="konno-ohmachi", bandwidth=20.0)
    np.testing.assert_array_equal(spectrum.data, expected.data)

    with pytest.raises(TypeError):
        spectrum.smooth(0.1)
    with pytest.raises(TypeError, match="gaussian"):
        spectrum.smooth(method="konno-ohmachi", sigma=0.1)
    with pytest.raises(TypeError, match="konno-ohmachi"):
        spectrum.smooth(bandwidth=40.0, phase=False)
    assert not hasattr(spectrum, "logsmooth")


def test_spectrum_smooth_amplitude_only():
    """With phase=False the phase is kept."""
    spectrum = _noise(1024).to_spectrum()
    original = spectrum.copy()

    spectrum.smooth(phase=False)

    np.testing.assert_allclose(
        np.angle(spectrum.data[1:]), np.angle(original.data[1:]),
        atol=1e-12,
    )


# ----------------------------------------------------------------------------
# SpectrumCollection
# ----------------------------------------------------------------------------


def _windows():
    """Stream collection of two channels split into 4 windows each."""
    from shakelab.signals.base import StreamCollection

    collection = StreamCollection()
    for seed, sid in ((1, "XX.STA..HHN"), (2, "XX.STA..HHZ")):
        record = _noise(2000, seed=seed)
        record.sid = sid
        collection.append(record)

    return collection.split(5.0, overlap=0.5)


def _spectra(values, sid="XX.STA..HHZ"):
    """Collection of spectra with given values (one row each)."""
    from shakelab.signals.spectrum import SpectrumCollection

    spectra = []
    for row in values:
        spectrum = Spectrum(np.asarray(row, dtype=complex), delta=0.1)
        spectrum.head.sid = sid
        spectra.append(spectrum)

    return SpectrumCollection(spectra)


def test_spectrum_power():
    """The power is the squared modulus."""
    spectrum = Spectrum(np.array([3 + 4j, 1j]), delta=0.1)

    np.testing.assert_allclose(spectrum.power, [25.0, 1.0])


def test_containers_to_spectrum():
    """
    Streams and collections give one spectrum per record.

    to_spectrum existed only on records.
    """
    from shakelab.signals.spectrum import SpectrumCollection

    windows = _windows()
    spectra = windows.to_spectrum()
    stream_spectra = windows["XX.STA..HHZ"].to_spectrum()

    assert isinstance(spectra, SpectrumCollection)
    assert isinstance(stream_spectra, SpectrumCollection)
    assert len(spectra) == 14 and len(stream_spectra) == 7
    assert spectra.sid == ["XX.STA..HHN", "XX.STA..HHZ"]

    records = [record for stream in windows for record in stream]
    for spectrum, record in zip(spectra, records):
        np.testing.assert_array_equal(
            spectrum.data, record.to_spectrum().data
        )
        assert spectrum.head.time == record.time

    assert spectra[7].head.time == Date(START)
    assert spectra[8].head.time == Date(START) + 2.5


def test_collection_sequence():
    """Integers give stored spectra, slices new collections of copies."""
    from shakelab.signals.spectrum import SpectrumCollection

    spectra = _windows().to_spectrum()
    first = spectra[0]

    assert spectra[0] is first and spectra[-1] is spectra.spectrum[-1]
    part = spectra[2:5]
    assert isinstance(part, SpectrumCollection) and len(part) == 3
    assert part[0] is not spectra[2]
    np.testing.assert_array_equal(part[0].data, spectra[2].data)
    assert list(spectra) == spectra.spectrum
    assert first in spectra and first.copy() not in spectra

    for key in ("XX.STA..HHZ", 1.0, [0, 1]):
        with pytest.raises(TypeError):
            spectra[key]
    with pytest.raises(TypeError):
        "XX.STA..HHZ" in spectra

    collection = SpectrumCollection([first])
    assert collection[0] is not first
    collection.append(first)
    collection.append(part)
    assert len(collection) == 5 and collection[1] is not first
    with pytest.raises(TypeError):
        collection.append(_noise())
    with pytest.raises(TypeError):
        SpectrumCollection([_noise()])
    copy = collection.copy()
    assert len(copy) == 5 and copy[0] is not collection[0]


def test_collection_select():
    """Channels, events and windows follow StreamCollection.select."""
    spectra = _windows().to_spectrum()
    spectra[0].head.eid = "ev1"

    z = spectra.select("XX.STA..HHZ")
    assert len(z) == 7 and z.sid == ["XX.STA..HHZ"]
    assert len(spectra.select("*.*.*.HH?")) == 14
    assert len(spectra.select(["XX.STA..HHN", "XX.STA..HHZ"])) == 14
    assert len(spectra.select(eid="ev*")) == 1

    # windows of 5 s every 2.5 s: [0, 5), [2.5, 7.5), ... (last sample
    # at 4.99 s); a window that touches one sample is selected
    start = Date(START)
    chosen = z.select(None, start + 7.5, start + 9.0)
    assert [s.head.time - start for s in chosen] == [5.0, 7.5]
    chosen = z.select(starttime=start + 4.99, duration=0.0)
    assert [s.head.time - start for s in chosen] == [0.0, 2.5]
    assert chosen[0] is not z[0]

    with pytest.raises(TypeError):
        z.select(None, 1.0, 2.0)
    no_time = _spectra([[1.0, 2.0]])
    assert len(no_time.select("XX.STA..HHZ")) == 1
    with pytest.raises(ValueError):
        no_time.select(starttime=START)


def test_collection_processing():
    """The processing methods apply to every spectrum."""
    spectra = _windows().to_spectrum()
    expected = [spectrum.copy() for spectrum in spectra]

    spectra.filter(highpass=1.0, lowpass=10.0)
    spectra.smooth(method="konno-ohmachi", bandwidth=20.0, phase=False)
    spectra.invert(waterlevel=40.0)

    for spectrum, reference in zip(spectra, expected):
        reference.filter(highpass=1.0, lowpass=10.0)
        reference.smooth(method="konno-ohmachi", bandwidth=20.0,
                         phase=False)
        reference.invert(waterlevel=40.0)
        np.testing.assert_array_equal(spectrum.data, reference.data)

    with pytest.raises(TypeError):
        spectra.filter(1.0)


def test_collection_operators():
    """Numbers and responses on every spectrum; no collection operands."""
    from shakelab.signals.spectrum import SpectrumCollection

    spectra = _spectra([[1.0, 2.0], [3.0, 4.0]])

    for result, expected in (
        (spectra + 1, [[2, 3], [4, 5]]),
        (1 + spectra, [[2, 3], [4, 5]]),
        (spectra - 1, [[0, 1], [2, 3]]),
        (10 - spectra, [[9, 8], [7, 6]]),
        (spectra * 2, [[2, 4], [6, 8]]),
        (np.float64(2.0) * spectra, [[2, 4], [6, 8]]),
        (spectra / 2, [[0.5, 1], [1.5, 2]]),
    ):
        assert isinstance(result, SpectrumCollection)
        np.testing.assert_allclose(result.data, expected)

    np.testing.assert_array_equal(spectra.data, [[1, 2], [3, 4]])
    for operand in (spectra, spectra[0], "a", True):
        with pytest.raises(TypeError):
            spectra + operand
    with pytest.raises(ZeroDivisionError):
        spectra / 0


def test_collection_statistics():
    """Means, spread, median and percentiles across spectra."""
    spectra = _spectra([[1.0, -2.0], [4.0, 8j], [16.0, 2.0]])

    np.testing.assert_allclose(spectra.mean().data, [7.0, 4.0])
    np.testing.assert_allclose(
        spectra.mean(average="geometric").data, [4.0, 4 ** (1 / 3) * 2]
    )
    power = spectra.mean(quantity="power")
    np.testing.assert_allclose(power.power, [91.0, 24.0])
    np.testing.assert_allclose(
        spectra.mean(quantity="power", average="geometric").power,
        [16.0, 32 ** (2 / 3)],
    )
    np.testing.assert_allclose(
        spectra.mean(quantity="complex").data, [7.0, (8j) / 3]
    )
    np.testing.assert_allclose(
        spectra.std().data, np.std([[1, 2], [4, 8], [16, 2]], axis=0,
                                   ddof=1)
    )
    np.testing.assert_allclose(
        spectra.std(average="geometric").data,
        np.exp(np.std(np.log([[1, 2], [4, 8], [16, 2]]), axis=0,
                      ddof=1)),
    )
    np.testing.assert_allclose(spectra.median().data, [4.0, 2.0])
    np.testing.assert_allclose(spectra.percentile(50).data, [4.0, 2.0])
    low, high = spectra.percentile([0, 100])
    np.testing.assert_allclose(low.data, [1.0, 2.0])
    np.testing.assert_allclose(high.data, [16.0, 8.0])

    result = spectra.mean()
    assert result.head.sid == "XX.STA..HHZ" and result is not spectra[0]
    np.testing.assert_array_equal(spectra[0].data, [1.0, -2.0])


def test_collection_statistics_errors():
    """Several channels, axes, sizes and options are checked."""
    from shakelab.signals.spectrum import SpectrumCollection

    spectra = _spectra([[1.0, 2.0], [3.0, 4.0]])
    mixed = spectra.copy()
    mixed.append(_spectra([[1.0, 2.0]], sid="XX.STA..HHN"))

    with pytest.raises(ValueError, match="one channel"):
        mixed.mean()
    with pytest.raises(ValueError):
        SpectrumCollection().mean()
    with pytest.raises(ValueError):
        spectra[:1].std()
    with pytest.raises(ValueError):
        spectra.mean(quantity="phase")
    with pytest.raises(ValueError):
        spectra.mean(average="harmonic")
    with pytest.raises(ValueError):
        spectra.mean(quantity="complex", average="geometric")
    with pytest.raises(ValueError):
        spectra.percentile(101)
    with pytest.raises(ValueError):
        spectra.percentile([[50]])

    other = spectra.copy()
    other.append(_spectra([[1.0, 2.0, 3.0]]))
    with pytest.raises(ValueError, match="frequency axes"):
        other.mean()
    with pytest.raises(ValueError, match="frequency axes"):
        other.frequency


def test_collection_description_and_conversion():
    """summary, properties and the way back to the time domain."""
    windows = _windows()
    spectra = windows.to_spectrum()
    lines = spectra.summary().splitlines()

    assert lines[0] == (
        "SpectrumCollection: 14 spectra, 2 channels, "
        f"{Date(START)} - {Date(START) + 19.99}"
    )
    assert lines[1] == (
        f"   0  XX.STA..HHN  {Date(START)}, 251 frequencies, step 0.2 Hz"
    )
    assert str(spectra) == spectra.summary()
    assert type(spectra).__name__ in repr(spectra)
    assert _spectra([]).summary() == "SpectrumCollection: no spectra"
    assert _spectra([[1.0]]).starttime is None

    assert spectra.frequency.shape == (251,)
    assert spectra.data.shape == (14, 251)
    np.testing.assert_array_equal(spectra.amplitude, np.abs(spectra.data))

    back = spectra.to_stream_collection()
    assert back.sid == windows.sid
    for stream, original in zip(back, windows):
        for record, window in zip(stream, original):
            np.testing.assert_allclose(record.data, window.data,
                                       atol=1e-12)
