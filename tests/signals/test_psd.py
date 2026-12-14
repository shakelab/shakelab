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
Unit tests for :mod:`shakelab.signals.psd`.

The Welch estimate is checked against ``scipy.signal.welch`` (an
independent implementation), against the exact density of white noise
and Parseval's relation, and against the two other estimates of the
package (the diagonal of the cross-spectral matrices and the ``"psd"``
scaling of the windowed Fourier transform); the confidence intervals
are checked by their coverage on simulated white noise.
"""

from __future__ import annotations

import warnings

import numpy as np
import pytest
from scipy import signal

from shakelab.libutils.timeN import Date
from shakelab.signals.base import Record, Stream, StreamCollection
from shakelab.signals.crossspectral import CrossSpectra
from shakelab.signals.header import Header
from shakelab.signals.psd import PSD, PSDCollection
from shakelab.signals.spectrogram import wft_transform
from shakelab.signals.windowing import effective_realizations, taper

START = "2026-01-01T00:00:00"


def _noise(nsamp=3500, delta=0.01, seed=0, sid="XX.STA..HHZ", time=START,
           scale=1.0):
    """Record of white noise with metadata."""
    rng = np.random.default_rng(seed)
    return Record(
        data=scale * rng.standard_normal(nsamp),
        delta=delta,
        time=time,
        sid=sid,
        units="m/s",
    )


# ----------------------------------------------------------------------------
# Estimate
# ----------------------------------------------------------------------------


@pytest.mark.parametrize(
    "size, overlap, window, detrend",
    [
        (500, 0.5, "hann", "constant"),
        (500, None, ("tukey", 0.1), "linear"),
        (333, 0.25, "hamming", None),
        (256, 0.75, "blackman", "constant"),
    ],
)
def test_psd_matches_scipy_welch(size, overlap, window, detrend):
    """The estimate is the one of scipy.signal.welch (density)."""
    record = _noise(nsamp=3501)
    record.data = record.data + 0.01 * np.arange(3501)   # a trend
    psd = record.psd(size * record.delta, overlap=overlap, window=window,
                     detrend=detrend)
    step = max(1, int(np.floor(size * (1.0 - (overlap or 0.0)))))
    freq, expected = signal.welch(
        record.data, 1.0 / record.delta, window=window, nperseg=size,
        noverlap=size - step, detrend=False if detrend is None else detrend,
        scaling="density",
    )

    assert psd.nsamp == size
    np.testing.assert_allclose(psd.frequency, freq, rtol=1e-12, atol=0)
    np.testing.assert_allclose(psd.data, expected, rtol=1e-10, atol=0)
    assert psd.windows == (3501 - size) // step + 1


def test_psd_white_noise_level():
    """White noise of variance s**2 has the density 2 s**2 delta."""
    record = _noise(nsamp=200000, delta=0.005, scale=2.0)
    psd = record.psd(1.0)
    interior = psd.data[1:-1]

    assert np.mean(interior) == pytest.approx(2 * 4.0 * 0.005, rel=0.01)
    # Zero frequency and Nyquist have no factor 2 (one-sided density).
    assert psd.data[-1] == pytest.approx(4.0 * 0.005, rel=0.2)


def test_psd_parseval():
    """The integral of the density is the mean power of the windows."""
    record = _noise(nsamp=2000)
    psd = record.psd(4.0, overlap=0.5, window="hann", detrend=None)
    weights = taper(400, "hann")
    windows = np.lib.stride_tricks.sliding_window_view(
        record.data, 400)[::200]
    expected = np.mean(np.sum((windows * weights) ** 2, axis=1)
                       / np.sum(weights ** 2))

    assert np.sum(psd.data) * psd.dfreq == pytest.approx(expected,
                                                         rel=1e-12)


def test_psd_effective_windows_and_dof():
    """Effective windows of overlapping tapers; one degree at the ends."""
    record = _noise(nsamp=3500)
    psd = record.psd(5.0)

    assert psd.windows == 13
    assert psd.effective_windows == pytest.approx(
        effective_realizations(taper(500, "hann"), 250, 13), rel=1e-12)
    assert psd.effective_windows == pytest.approx(12.37, abs=0.01)
    assert psd.dof[0] == psd.dof[-1] == pytest.approx(psd.effective_windows)
    np.testing.assert_allclose(psd.dof[1:-1], 2 * psd.effective_windows)

    separate = record.psd(5.0, overlap=None)
    assert separate.windows == separate.effective_windows == 7
    assert separate.overlap == 0.0

    odd = record.psd(5.01)     # 501 samples: no Nyquist bin
    assert odd.dof[-1] == pytest.approx(2 * odd.effective_windows)


def test_psd_confidence_coverage():
    """The 95% intervals contain the true density 95% of the time."""
    rng = np.random.default_rng(12)
    inside = []

    for _ in range(150):
        record = Record(data=rng.standard_normal(3500), delta=0.01)
        lower, upper = record.psd(5.0).confidence(0.95)
        truth = 2 * 0.01
        inside.append(np.mean((lower[1:-1] <= truth)
                              & (truth <= upper[1:-1])))

    assert np.mean(inside) == pytest.approx(0.95, abs=0.01)


def test_psd_confidence_bounds():
    """Interval factors of the chi-square distribution."""
    psd = _noise().psd(5.0)
    lower, upper = psd.confidence()

    np.testing.assert_allclose((lower / psd.data)[1:-1], 0.6136, atol=1e-4)
    np.testing.assert_allclose((upper / psd.data)[1:-1], 1.9133, atol=1e-4)
    wide = psd.confidence(0.99)
    assert np.all(wide[0][1:-1] < lower[1:-1])
    assert np.all(wide[1][1:-1] > upper[1:-1])

    with pytest.raises(ValueError):
        psd.confidence(1.0)
    with pytest.raises(TypeError):
        psd.confidence("0.95")


def test_psd_stream_with_gap():
    """The windows of the segments of a stream are averaged together."""
    first = _noise(nsamp=3000, seed=1)
    second = _noise(nsamp=2000, seed=2, time=Date(START) + 40.0)
    stream = Stream()
    stream.append(first)
    stream.append(second)
    assert len(stream) == 2

    psd = stream.psd(5.0)
    one, two = first.psd(5.0), second.psd(5.0)

    assert psd.windows == one.windows + two.windows == 11 + 7
    assert psd.effective_windows == pytest.approx(
        one.effective_windows + two.effective_windows, rel=1e-12)
    np.testing.assert_allclose(
        psd.data,
        (one.windows * one.data + two.windows * two.data) / psd.windows,
        rtol=1e-12, atol=0,
    )
    assert psd.starttime == first.starttime
    assert psd.endtime == second.endtime


def test_psd_stream_short_segments():
    """Segments shorter than a window do not contribute."""
    stream = Stream()
    stream.append(_noise(nsamp=3000, seed=1))
    stream.append(_noise(nsamp=300, seed=2, time=Date(START) + 40.0))

    assert stream.psd(5.0).windows == 11

    with pytest.raises(ValueError, match="no complete window"):
        _noise(nsamp=300).psd(5.0)


def test_psd_stream_different_sampling():
    """The records of a stream must share the sampling interval."""
    # Stream.append refuses such records; the estimate checks anyway.
    stream = Stream()
    stream._replace_records([
        _noise(nsamp=3000),
        _noise(nsamp=3000, delta=0.005, time=Date(START) + 100.0),
    ])

    with pytest.raises(ValueError, match="sampling intervals"):
        PSD.from_stream(stream, 5.0)


def test_psd_stream_overlapping_records():
    """
    Records overlapping in time (e.g. different quantities of one
    channel) are not averaged together.
    """
    record = _noise(nsamp=3000)
    other = _noise(nsamp=3000, seed=1, time=Date(START) + 20.0)
    stream = Stream()
    stream.append(record)
    stream.append(other)
    assert len(stream) == 2

    with pytest.raises(ValueError, match="records 0 and 1 overlap"):
        stream.psd(5.0)
    collection = StreamCollection()
    collection.append(stream)
    with pytest.raises(ValueError, match="overlap in time"):
        collection.psd(5.0)

    # The same samples twice, as in one stream with two quantities.
    twice = Stream()
    twice._replace_records([record, record * 2.0])
    with pytest.raises(ValueError, match="overlap in time"):
        twice.psd(5.0)

    # Several records without a time cannot be checked.
    untimed = Stream()
    untimed._replace_records([
        Record(data=record.data, delta=0.01, sid="XX.STA..HHZ"),
        Record(data=other.data, delta=0.01, sid="XX.STA..HHZ"),
    ])
    with pytest.raises(ValueError, match="without a start time"):
        untimed.psd(5.0)

    # One record after the other: accepted.
    stream = Stream()
    stream.append(record)
    stream.append(_noise(nsamp=1000, seed=1, time=record.endtime + 0.02))
    assert len(stream) == 2
    assert stream.psd(5.0).windows == 11 + 3


def test_psd_links_with_other_estimates():
    """Equal to the cross-spectral diagonal and to the wft average."""
    record = _noise(nsamp=3501)
    record.data = record.data + 0.5       # an offset
    # The other estimates do not remove the mean of the windows.
    plain = record.psd(5.0, detrend=None)
    spectra = CrossSpectra.from_data(
        record.data[np.newaxis], record.delta, plain.frequency[1:-1],
        duration=5.0, overlap=0.5, window="hann",
    )
    np.testing.assert_allclose(spectra.mean()[:, 0, 0].real,
                               plain.data[1:-1], rtol=1e-10, atol=0)

    _, _, coeff = wft_transform(record.data, record.delta, 500, step=250,
                                window="hann", scaling="psd",
                                centred=False)
    np.testing.assert_allclose((np.abs(coeff) ** 2).mean(axis=1),
                               plain.data, rtol=1e-10, atol=0)
    # With the mean removed the offset leaves the zero frequency.
    assert record.psd(5.0).data[0] < 1e-2 * plain.data[0]


def test_psd_errors():
    """Invalid records and options."""
    record = _noise()

    with pytest.raises(TypeError):
        record.psd(5.0, 0.5)              # options by name
    with pytest.raises(ValueError):
        record.psd(5.0, detrend="quadratic")
    with pytest.raises(TypeError):
        record.psd(5.0, detrend=True)
    with pytest.raises(ValueError):
        record.psd(5.0, overlap=1.0)
    with pytest.raises(ValueError):
        record.psd(-5.0)
    with pytest.raises(TypeError):
        PSD.from_record(record.data, 5.0)
    with pytest.raises(TypeError):
        PSD.from_stream(record, 5.0)
    with pytest.raises(ValueError):
        PSD.from_stream(Stream(), 5.0)
    with pytest.raises(ValueError, match="sampling interval"):
        Record(data=np.zeros(1000)).psd(5.0)
    with pytest.raises(ValueError, match="real samples"):
        Record(data=np.ones(1000) * 1j, delta=0.01).psd(5.0)


def test_psd_description():
    """summary() in the form of the spectrum line; info() prints it."""
    psd = _noise().psd(5.0)
    text = psd.summary()

    assert text == (
        "PSD XX.STA..HHZ: 251 frequencies, 0 - 50 Hz, step 0.2 Hz, "
        "13 windows of 5 s (hann, overlap 0.5, 12.37 effective), "
        "2026-01-01T00:00:00.000000Z - 2026-01-01T00:00:34.990000Z, "
        "units m/s (time series)"
    )
    assert str(psd) == text
    assert "tukey 0.1" in _noise().psd(5.0, window=("tukey", 0.1)).summary()
    custom = _noise().psd(5.0, window=np.ones(500))
    assert "custom taper" in custom.summary()
    assert isinstance(custom.window, np.ndarray)


def test_psd_attributes_and_copy():
    """Properties, decibels and independent copies."""
    psd = _noise().psd(5.0)

    assert psd.duration == pytest.approx(5.0)
    assert psd.dfreq == pytest.approx(0.2)
    assert psd.nfreq == psd.frequency.size == 251
    np.testing.assert_allclose(psd.db, 10 * np.log10(psd.data))
    assert psd.head.units == "m/s"
    assert (psd.window, psd.detrend) == ("hann", "constant")

    copy = psd.copy()
    copy.data[3] = -1.0
    copy.head.sid = "XX.OTHER..HHZ"
    assert psd.data[3] > 0.0
    assert psd.head.sid == "XX.STA..HHZ"
    assert copy.endtime == psd.endtime


def test_psd_constructor():
    """Densities estimated elsewhere, with validation."""
    psd = PSD(np.ones(6), 0.1, 10, windows=4, effective_windows=3.5,
              head=Header())

    assert psd.frequency[-1] == pytest.approx(5.0)
    assert psd.effective_windows == 3.5
    assert psd.starttime is None and psd.endtime is None
    assert PSD(np.ones(6), 0.1, 10).effective_windows == 1.0

    with pytest.raises(ValueError):
        PSD(np.ones(5), 0.1, 10)
    with pytest.raises(ValueError):
        PSD(-np.ones(6), 0.1, 10)
    with pytest.raises(ValueError):
        PSD(np.ones(6) * 1j, 0.1, 10)
    with pytest.raises(ValueError):
        PSD(np.ones(6), 0.1, 10, windows=2, effective_windows=3.0)
    with pytest.raises(TypeError):
        PSD(np.ones(6), 0.1, 10.0)
    with pytest.raises(TypeError):
        PSD(np.ones(6), 0.1, 10, head="header")

    timed = PSD(np.ones(6), 0.1, 10, head=_noise().head)
    assert timed.endtime == Date(START) + 0.9


# ----------------------------------------------------------------------------
# Collection
# ----------------------------------------------------------------------------


def _collection():
    """Three channels; the last one is too short for 5 s windows."""
    collection = StreamCollection()
    collection.append(_noise(sid="XX.STA..HHE", seed=1))
    collection.append(_noise(sid="XX.STA..HHN", seed=2))
    collection.append(_noise(sid="XX.STA..HHZ", seed=3))
    return collection


def test_psd_collection_from_streams():
    """One PSD per stream, as the PSD of the stream."""
    collection = _collection()
    psds = collection.psd(5.0)

    assert isinstance(psds, PSDCollection)
    assert len(psds) == 3
    assert psds.sid == ["XX.STA..HHE", "XX.STA..HHN", "XX.STA..HHZ"]
    np.testing.assert_allclose(
        psds[2].data, collection["XX.STA..HHZ"].psd(5.0).data)
    assert psds.data.shape == (3, 251)
    np.testing.assert_allclose(psds.db, 10 * np.log10(psds.data))
    np.testing.assert_allclose(psds.frequency, psds[0].frequency)


def test_psd_collection_skips_short_channels():
    """Channels without a complete window are left out with a warning."""
    collection = _collection()
    collection.append(_noise(sid="XX.SHORT..HHZ", nsamp=100))

    with pytest.warns(UserWarning, match="XX.SHORT..HHZ"):
        psds = collection.psd(5.0)

    assert len(psds) == 3

    short = StreamCollection()
    short.append(_noise(nsamp=100))
    with pytest.raises(ValueError, match="no complete window"):
        short.psd(5.0)
    with pytest.raises(TypeError):
        PSDCollection.from_collection(Stream(), 5.0)


def test_psd_collection_sequence():
    """Integers, slices, identity, append and copies."""
    psds = _collection().psd(5.0)

    assert isinstance(psds[0], PSD)
    assert isinstance(psds[1:], PSDCollection) and len(psds[1:]) == 2
    assert psds[1:][0] is not psds[1]
    assert psds[0] in psds and psds[0].copy() not in psds

    with pytest.raises(TypeError):
        psds["XX.STA..HHZ"]
    with pytest.raises(TypeError):
        "XX.STA..HHZ" in psds

    other = PSDCollection()
    other.append(psds[0])
    other.append(psds)
    assert len(other) == 4 and other[0] is not psds[0]
    with pytest.raises(TypeError):
        other.append(psds[0].data)
    with pytest.raises(TypeError):
        PSDCollection([psds[0].data])

    copy = psds.copy()
    copy[0].data[1] = 0.0
    assert psds[0].data[1] > 0.0


def test_psd_collection_select():
    """Channels, events and times, with the rules of select."""
    psds = _collection().psd(5.0)

    assert psds.select("*.*.*.HHZ").sid == ["XX.STA..HHZ"]
    assert len(psds.select(["*.*.*.HHE", "*.*.*.HHN"])) == 2
    assert len(psds.select(starttime="2026-01-01T00:00:30")) == 3
    assert len(psds.select(starttime="2026-01-01T00:01:00")) == 0
    assert len(psds.select(eid="EV*")) == 0
    assert psds.select("*.*.*.HHZ")[0] is not psds[2]

    timeless = PSDCollection([PSD(np.ones(6), 0.1, 10)])
    with pytest.raises(ValueError):
        timeless.select(starttime="2026-01-01")


def test_psd_collection_axes_and_description():
    """Common frequency axis, summary and empty collections."""
    psds = _collection().psd(5.0)
    psds.append(_noise().psd(4.0))

    with pytest.raises(ValueError, match="different frequency axes"):
        psds.data
    with pytest.raises(ValueError):
        PSDCollection().frequency

    lines = _collection().psd(5.0).summary().splitlines()
    assert lines[0] == (
        "PSDCollection: 3 PSDs, 3 channels, "
        "2026-01-01T00:00:00.000000Z - 2026-01-01T00:00:34.990000Z"
    )
    assert lines[3] == (
        "  2  XX.STA..HHZ  13 windows of 5 s, 251 frequencies, "
        "step 0.2 Hz"
    )
    assert PSDCollection().summary() == "PSDCollection: no PSDs"
    assert str(psds) == psds.summary()

    with warnings.catch_warnings():
        warnings.simplefilter("error")
        repr(psds)
