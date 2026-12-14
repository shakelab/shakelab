# ****************************************************************************
#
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
#
# ****************************************************************************
"""
Power spectral density by Welch's method.

This module provides :class:`PSD`, the power spectral density of one
channel estimated by averaging the periodograms of tapered windows
(Welch, 1967), with the effective number of independent windows and
confidence intervals; and :class:`PSDCollection`, a sequence of PSDs
(the channels of a stream collection). ``Record.psd``, ``Stream.psd``
and ``StreamCollection.psd`` delegate to this module, which holds the
estimate.

Method
------
The samples are divided into windows of equal duration with
``Record.split``, possibly overlapping; each window is detrended,
multiplied by a taper ``w`` of ``m`` samples
(:func:`shakelab.signals.windowing.taper`) and transformed
(``Stream.to_spectrum``, values ``X = delta * DFT``). The mean power
of the window spectra (``SpectrumCollection.mean(quantity="power")``)
is normalized as a one-sided density:

``S(f) = c(f) * mean |X(f)|**2 / (delta * sum(w**2))``,

with ``c = 2``, except ``c = 1`` at zero frequency and at the Nyquist
frequency of an even window length. The windows of the records of a
stream (segments separated by gaps) are averaged together; records
that overlap in time (e.g. different quantities of one channel read
from an event folder) are rejected, since their windows would be
averaged as independent data of one quantity.

Uncertainty
-----------
Overlapping windows are correlated: the variance of the average is
that of an average of ``L_eff`` independent periodograms
(:func:`shakelab.signals.windowing.effective_realizations`, computed
record by record and summed, since windows of different records do
not overlap). The estimate is distributed as ``S * chi2(nu) / nu`` with
``nu = 2 * L_eff`` degrees of freedom (``L_eff`` at zero and at the
Nyquist frequency), which gives the confidence intervals of
:meth:`PSD.confidence`. They describe the variance of the estimate,
not the bias of the taper leakage or of a too coarse resolution.

Conventions
-----------
- Densities in the units of the data squared per Hz (also uncorrected
  data, e.g. counts squared per Hz); frequencies in Hz on the DFT grid
  of the window, ``k / (m * delta)``, from zero to the Nyquist
  frequency.
- The header is a copy of the header of the first window (source
  identifier, metadata, units of the time series, time of its first
  sample).

References
----------
Welch, P. D. (1967). The use of fast Fourier transform for the
estimation of power spectra: a method based on time averaging over
short, modified periodograms. IEEE Transactions on Audio and
Electroacoustics, 15(2), 70-73.

Percival, D. B., and Walden, A. T. (1993). Spectral Analysis for
Physical Applications. Cambridge University Press, Chapter 6.
"""

from __future__ import annotations

from numbers import Integral, Real
from typing import Any, Iterable, Iterator, Optional

import numpy as np
from scipy import stats

from shakelab.libutils.utils import warn_external
from shakelab.signals import fourier
from shakelab.signals import windowing
from shakelab.signals.base import (
    SNAP_TOLERANCE,
    Record,
    Stream,
    StreamCollection,
    _eid_matches,
    _eid_patterns,
    _sid_patterns,
    _time_bounds,
)
from shakelab.signals.header import Header
from shakelab.signals.spectrum import SpectrumCollection

__all__ = ["DETRENDS", "PSD", "PSDCollection"]

# Accepted values of ``detrend``.
DETRENDS = ("constant", "linear", None)

# Relative tolerance on the sampling intervals of the records of a
# stream (as for the frequency axes of a collection of spectra).
_DELTA_TOLERANCE = 1e-9


# ----------------------------------------------------------------------------
# Power spectral density
# ----------------------------------------------------------------------------


class PSD:
    """
    One-sided power spectral density of a time series.

    Usually created with :meth:`from_record` or :meth:`from_stream`
    (``Record.psd``, ``Stream.psd``); the constructor receives density
    values estimated elsewhere.

    Parameters
    ----------
    data : array-like
        One-sided densities, real and non-negative, at the frequencies
        ``k / (nsamp * delta)``, ``k = 0, ..., nsamp // 2``.
    delta : float
        Sampling interval of the time series, in seconds.
    nsamp : int
        Number of samples of each window.
    windows : int, optional
        Number of windows averaged. Default is 1. Passed by name.
    effective_windows : float, optional
        Effective number of independent windows, between one and
        ``windows``. Default is ``windows``. Passed by name.
    head : Header, optional
        Header of the time series; a copy is stored. Passed by name.

    Attributes
    ----------
    head : Header
        Metadata of the time series; ``head.time`` is the time of the
        first sample of the first window.
    data : numpy.ndarray
        Densities, in the units of the data squared per Hz.
    windows : int
        Number of windows averaged.
    effective_windows : float
        Effective number of independent windows.
    overlap : float or None
        Fractional overlap of the windows, when known.
    window : str, tuple, numpy.ndarray or None
        Taper of the windows, when known.
    detrend : str or None
        Trend removed from each window (None also when unknown).

    Raises
    ------
    TypeError
        If an argument has the wrong type.
    ValueError
        If the densities are not real, finite and non-negative, do not
        match ``nsamp``, or the numbers of windows are inconsistent.

    Examples
    --------
    >>> psd = record.psd(5.0)
    >>> lower, upper = psd.confidence(0.95)
    """

    def __init__(
        self,
        data: Any,
        delta: float,
        nsamp: int,
        *,
        windows: int = 1,
        effective_windows: Optional[float] = None,
        head: Optional[Header] = None,
    ) -> None:
        if head is not None and not isinstance(head, Header):
            raise TypeError("head must be a Header")

        self.head = Header() if head is None else head.copy()
        self.head.delta = _check_positive(delta, "delta")

        if (
            not isinstance(nsamp, Integral)
            or isinstance(nsamp, (bool, np.bool_))
        ):
            raise TypeError("nsamp must be an integer")

        if nsamp < 2:
            raise ValueError("nsamp must be at least 2")

        values = np.asarray(data)

        if np.iscomplexobj(values):
            raise ValueError("densities must be real")

        values = np.array(values, dtype=float)

        if values.ndim != 1 or values.size != fourier.rfft_length(nsamp):
            raise ValueError(
                f"{values.size} densities do not match windows of "
                f"{int(nsamp)} samples"
            )

        if not np.all(np.isfinite(values)) or np.any(values < 0.0):
            raise ValueError("densities must be finite and non-negative")

        if (
            not isinstance(windows, Integral)
            or isinstance(windows, (bool, np.bool_))
        ):
            raise TypeError("windows must be an integer")

        if windows < 1:
            raise ValueError("windows must be at least 1")

        if effective_windows is None:
            effective_windows = windows

        effective_windows = _check_positive(
            effective_windows, "effective_windows"
        )

        if not 1.0 <= effective_windows <= windows * (1.0 + 1e-12):
            raise ValueError(
                "effective_windows must be between 1 and windows"
            )

        self.data = values
        self._nsamp = int(nsamp)
        self.windows = int(windows)
        self.effective_windows = min(effective_windows, float(windows))
        self.overlap: Optional[float] = None
        self.window: Any = None
        self.detrend: Optional[str] = None
        self._endtime: Any = None

    # -- construction ---------------------------------------------------

    @classmethod
    def from_record(
        cls,
        record: Record,
        duration: Real,
        *,
        overlap: Optional[Real] = 0.5,
        window: Any = "hann",
        detrend: Optional[str] = "constant",
    ) -> PSD:
        """
        Estimate the power spectral density of a record.

        Parameters
        ----------
        record : Record
            Real samples with a sampling interval.
        duration : float
            Duration of the windows, in seconds (rounded to a number of
            samples, see
            :func:`shakelab.signals.windowing.window_size`): it sets
            the frequency step ``1 / duration``.
        overlap : float, optional
            Fractional overlap between consecutive windows, in
            ``[0, 1)``; None or 0 for no overlap. Default is 0.5.
            Passed by name.
        window : str, tuple or array-like, optional
            Taper (see :func:`shakelab.signals.windowing.taper`).
            Default is a Hann window. Passed by name.
        detrend : {"constant", "linear", None}, optional
            Trend removed from each window before the taper: the mean
            (default), the least-squares line, or nothing. Passed by
            name.

        Returns
        -------
        PSD
            Average of the periodograms of the complete windows.

        Raises
        ------
        TypeError
            If ``record`` is not a Record or an option has the wrong
            type.
        ValueError
            If the record has no sampling interval or complex samples,
            no complete window fits in it, or an option is invalid.
        """
        if not isinstance(record, Record):
            raise TypeError("record must be a Record instance")

        return cls._welch(
            [record], duration, overlap=overlap, window=window,
            detrend=detrend,
        )

    @classmethod
    def from_stream(
        cls,
        stream: Stream,
        duration: Real,
        *,
        overlap: Optional[Real] = 0.5,
        window: Any = "hann",
        detrend: Optional[str] = "constant",
    ) -> PSD:
        """
        Estimate the power spectral density of the records of a stream.

        The complete windows of every record (the segments of one
        channel between gaps) are averaged together; the effective
        number of windows is the sum over the records.

        Parameters
        ----------
        stream : Stream
            Records of one channel, with the same sampling interval,
            not overlapping in time.
        duration, overlap, window, detrend
            As in :meth:`from_record`; the options are passed by name.

        Returns
        -------
        PSD
            Average of the periodograms of the complete windows of all
            the records.

        Raises
        ------
        TypeError
            If ``stream`` is not a Stream, or as :meth:`from_record`.
        ValueError
            If the stream has no records, the records overlap in time
            (or several records have no time), the records have
            different sampling intervals, no complete window fits in
            any record, or as :meth:`from_record`.
        """
        if not isinstance(stream, Stream):
            raise TypeError("stream must be a Stream instance")

        if not len(stream):
            raise ValueError("the stream has no records")

        _check_disjoint(stream)

        return cls._welch(
            list(stream.record), duration, overlap=overlap,
            window=window, detrend=detrend,
        )

    @classmethod
    def _welch(
        cls,
        records: list,
        duration: Real,
        *,
        overlap: Optional[Real],
        window: Any,
        detrend: Optional[str],
    ) -> PSD:
        """
        Return the Welch estimate of the windows of some records.
        """
        if detrend is not None and not isinstance(detrend, str):
            raise TypeError("detrend must be a string or None")

        if detrend not in DETRENDS:
            raise ValueError("detrend must be 'constant', 'linear' or None")

        delta = None

        for record in records:
            if record.delta is None:
                raise ValueError(
                    "sampling interval is required to estimate a power "
                    "spectral density"
                )

            if np.iscomplexobj(record.data):
                raise ValueError(
                    "a power spectral density needs real samples"
                )

            if delta is None:
                delta = record.delta
            elif not np.isclose(record.delta, delta,
                                rtol=_DELTA_TOLERANCE, atol=0.0):
                raise ValueError(
                    "records have different sampling intervals"
                )

        size = windowing.window_size(delta, duration=duration)
        weights = windowing.taper(size, window)
        spectra = SpectrumCollection()
        count = 0
        effective = 0.0
        endtime = None

        for record in records:
            starts = windowing.window_starts(
                record.nsamp, size, overlap=overlap
            )

            if not starts.size:
                continue

            pieces = record.split(duration, overlap=overlap)

            for piece in pieces:
                if detrend is not None:
                    piece.detrend(detrend)
                piece.data = piece.data * weights

            spectra.spectrum.extend(pieces.to_spectrum())
            step = int(starts[1] - starts[0]) if starts.size > 1 else size
            effective += windowing.effective_realizations(
                weights, step, int(starts.size)
            )
            count += int(starts.size)

            last = pieces[-1].endtime
            if last is not None and (endtime is None or last > endtime):
                endtime = last

        if not count:
            raise ValueError(
                f"no complete window of {size} samples "
                f"({size * delta:g} s) fits in the records"
            )

        power = spectra.mean(quantity="power").power
        index = np.arange(power.size)
        factor = np.full(power.size, 2.0)
        factor[0] = 1.0

        if size % 2 == 0:
            factor[index == size // 2] = 1.0

        psd = cls(
            power * factor / (delta * float(np.dot(weights, weights))),
            delta, size, windows=count, effective_windows=effective,
            head=spectra[0].head,
        )
        psd.overlap = 0.0 if overlap is None else float(overlap)
        psd.window = (
            window if isinstance(window, (str, tuple))
            else np.array(weights)
        )
        psd.detrend = detrend
        psd._endtime = endtime

        return psd

    def copy(self) -> PSD:
        """Return an independent copy of the PSD."""
        psd = PSD(
            self.data, self.delta, self.nsamp, windows=self.windows,
            effective_windows=self.effective_windows, head=self.head,
        )
        psd.overlap = self.overlap
        psd.window = (
            self.window.copy() if isinstance(self.window, np.ndarray)
            else self.window
        )
        psd.detrend = self.detrend
        psd._endtime = self._endtime

        return psd

    # -- description ----------------------------------------------------

    def __repr__(self) -> str:
        return (
            f"PSD(sid={self.head.sid!r}, nfreq={self.nfreq}, "
            f"windows={self.windows})"
        )

    def __str__(self) -> str:
        return self.summary()

    def summary(self) -> str:
        """
        Return a description of the PSD as text.

        Returns
        -------
        str
            One line, as for a Spectrum: source identifier, number of
            frequencies, frequency range and step, number and duration
            of the windows with taper, overlap and effective number,
            time span of the windows, and the units and event of the
            time series when they are known.
        """
        return f"PSD {self.head.sid}: " + ", ".join(self._summary_parts())

    def info(self) -> None:
        """Print the description of the PSD (see :meth:`summary`)."""
        print(self.summary())

    def _summary_parts(self) -> list:
        """Return the parts of the description line."""
        parts = [
            f"{self.nfreq} frequencies",
            f"0 - {self.frequency[-1]:g} Hz",
            f"step {self.dfreq:.4g} Hz",
        ]
        options = [_window_text(self.window)]

        if self.overlap is not None:
            options.append(f"overlap {self.overlap:g}")

        options.append(f"{self.effective_windows:.4g} effective")
        count = self.windows
        parts.append(
            f"{count} window{'' if count == 1 else 's'} of "
            f"{self.duration:g} s ({', '.join(options)})"
        )
        start, end = self.starttime, self.endtime

        if start is not None and end is not None:
            parts.append(f"{start} - {end}")

        if self.head.units is not None:
            parts.append(f"units {self.head.units} (time series)")

        if self.head.eid is not None:
            parts.append(f"event {self.head.eid}")

        return parts

    # -- properties -----------------------------------------------------

    @property
    def delta(self) -> float:
        """Sampling interval of the time series, in seconds."""
        return self.head.delta

    @property
    def nsamp(self) -> int:
        """Number of samples of each window."""
        return self._nsamp

    @property
    def duration(self) -> float:
        """Duration of each window, in seconds."""
        return self._nsamp * self.delta

    @property
    def nfreq(self) -> int:
        """Number of frequencies."""
        return self.data.size

    @property
    def dfreq(self) -> float:
        """Frequency step in Hz."""
        return 1.0 / (self._nsamp * self.delta)

    @property
    def frequency(self) -> np.ndarray:
        """Frequencies of the densities, in Hz."""
        return fourier.frequency_axis(self.delta, self._nsamp)

    @property
    def db(self) -> np.ndarray:
        """Densities in decibels relative to one unit squared per Hz."""
        with np.errstate(divide="ignore"):
            return 10.0 * np.log10(self.data)

    @property
    def dof(self) -> np.ndarray:
        """
        Equivalent degrees of freedom of the estimate, by frequency.

        ``2 * effective_windows``, and ``effective_windows`` at zero
        frequency and at the Nyquist frequency of an even window
        length, where the periodogram of a window has one degree of
        freedom.
        """
        dof = np.full(self.nfreq, 2.0 * self.effective_windows)
        dof[0] = self.effective_windows

        if self._nsamp % 2 == 0:
            dof[-1] = self.effective_windows

        return dof

    @property
    def starttime(self) -> Any:
        """Time of the first sample of the first window, or None."""
        return self.head.time

    @property
    def endtime(self) -> Any:
        """
        Time of the last sample of the last window, or None.

        Without the span of the windows (a PSD built with the
        constructor), the end of a single window from ``starttime``.
        """
        if self._endtime is not None:
            return self._endtime

        if self.head.time is None:
            return None

        return self.head.time + (self._nsamp - 1) * self.delta

    # -- uncertainty ----------------------------------------------------

    def confidence(self, level: Real = 0.95) -> tuple:
        """
        Return the confidence interval of the densities.

        Parameters
        ----------
        level : float, optional
            Confidence level, in ``(0, 1)``. Default is 0.95.

        Returns
        -------
        lower, upper : numpy.ndarray
            Bounds of the interval at every frequency,
            ``data * dof / q`` with ``q`` the quantiles
            ``(1 + level) / 2`` and ``(1 - level) / 2`` of the
            chi-square distribution with :attr:`dof` degrees of freedom.

        Raises
        ------
        TypeError
            If ``level`` is not a real number.
        ValueError
            If ``level`` is not in ``(0, 1)``.

        Notes
        -----
        The interval assumes a Gaussian stationary series whose density
        varies little within the resolution ``1 / duration``; it
        describes the random error of the average, not the bias of the
        estimate (leakage, resolution).
        """
        if (
            not isinstance(level, Real)
            or isinstance(level, (bool, np.bool_))
        ):
            raise TypeError("level must be a real number")

        if not 0.0 < level < 1.0:
            raise ValueError("level must be in (0, 1)")

        dof = self.dof
        lower = self.data * dof / stats.chi2.ppf(0.5 + 0.5 * level, dof)
        upper = self.data * dof / stats.chi2.ppf(0.5 - 0.5 * level, dof)

        return lower, upper


# ----------------------------------------------------------------------------
# Collection of power spectral densities
# ----------------------------------------------------------------------------


class PSDCollection:
    """
    Sequence of power spectral densities.

    A collection holds the PSDs of several channels, usually from
    ``StreamCollection.psd``. It follows the rule of the containers: an
    integer gives a PSD, a slice a new collection; channels and times
    are chosen with :meth:`select`.

    Parameters
    ----------
    psds : iterable of PSD, optional
        Initial PSDs; copies are stored.

    Attributes
    ----------
    psd : list of PSD
        The PSDs, in order.

    Raises
    ------
    TypeError
        If an item is not a PSD.

    Examples
    --------
    >>> psds = collection.psd(5.0)
    >>> z = psds.select("*.*.*.HNZ")[0]
    """

    def __init__(self, psds: Optional[Iterable[PSD]] = None) -> None:
        self.psd: list[PSD] = []

        if psds is not None:
            for item in psds:
                if not isinstance(item, PSD):
                    raise TypeError("a PSDCollection holds PSD objects")
                self.psd.append(item.copy())

    @classmethod
    def _from_psds(cls, psds: Iterable[PSD]) -> PSDCollection:
        """Return a collection that stores the given PSDs (no copies)."""
        collection = cls()
        collection.psd = list(psds)
        return collection

    @classmethod
    def from_collection(
        cls,
        collection: StreamCollection,
        duration: Real,
        *,
        overlap: Optional[Real] = 0.5,
        window: Any = "hann",
        detrend: Optional[str] = "constant",
    ) -> PSDCollection:
        """
        Estimate the power spectral density of every channel.

        Parameters
        ----------
        collection : StreamCollection
            Streams of the channels.
        duration, overlap, window, detrend
            As in :meth:`PSD.from_record`; the options are passed by
            name.

        Returns
        -------
        PSDCollection
            One PSD per stream (see :meth:`PSD.from_stream`), in the
            order of the collection. Streams without records or without
            a complete window are left out with one warning that lists
            them.

        Raises
        ------
        TypeError
            If ``collection`` is not a StreamCollection, or as
            :meth:`PSD.from_record`.
        ValueError
            If no stream has a complete window, or as
            :meth:`PSD.from_stream`.
        """
        if not isinstance(collection, StreamCollection):
            raise TypeError("collection must be a StreamCollection")

        psds = []
        skipped = []

        for stream in collection:
            if _has_window(stream, duration, overlap):
                psds.append(PSD.from_stream(
                    stream, duration, overlap=overlap, window=window,
                    detrend=detrend,
                ))
            else:
                skipped.append(str(stream.sid))

        if not psds:
            raise ValueError(
                f"no complete window of {duration:g} s fits in the "
                "records of the collection"
            )

        if skipped:
            warn_external(
                f"no complete window of {duration:g} s in "
                f"{len(skipped)} channel(s), left out: "
                + ", ".join(skipped)
            )

        return cls._from_psds(psds)

    # -- sequence -------------------------------------------------------

    def __len__(self) -> int:
        return len(self.psd)

    def __iter__(self) -> Iterator[PSD]:
        return iter(self.psd)

    def __getitem__(self, item: Any) -> Any:
        """
        Return a stored PSD or a new collection.

        Parameters
        ----------
        item : int or slice
            Position of a PSD, or a slice.

        Returns
        -------
        PSD or PSDCollection
            The stored PSD for an integer; a new collection of copies
            for a slice.

        Raises
        ------
        TypeError
            If ``item`` is neither an integer nor a slice (use
            :meth:`select` for channels and times).
        IndexError
            If the position is out of range.
        """
        if isinstance(item, slice):
            return PSDCollection(self.psd[item])

        if isinstance(item, Integral) and not isinstance(
            item, (bool, np.bool_)
        ):
            return self.psd[item]

        raise TypeError(
            "collection indices must be integers or slices; use "
            "select() for channels and times"
        )

    def __contains__(self, item: Any) -> bool:
        """
        Tell whether a PSD is stored in the collection (identity).

        Raises
        ------
        TypeError
            If ``item`` is not a PSD.
        """
        if not isinstance(item, PSD):
            raise TypeError("only a PSD can be in a PSDCollection")

        return any(item is psd for psd in self.psd)

    def __repr__(self) -> str:
        return f"PSDCollection(npsd={len(self)}, sid={self.sid!r})"

    def __str__(self) -> str:
        return self.summary()

    def append(self, item: Any) -> None:
        """
        Append a copy of a PSD, or of the PSDs of a collection.

        Parameters
        ----------
        item : PSD or PSDCollection
            PSD or PSDs to append.

        Raises
        ------
        TypeError
            If ``item`` is of another type.
        """
        if isinstance(item, PSD):
            self.psd.append(item.copy())
        elif isinstance(item, PSDCollection):
            self.psd.extend(psd.copy() for psd in item)
        else:
            raise TypeError(
                "only a PSD or a PSDCollection can be appended"
            )

    def copy(self) -> PSDCollection:
        """Return an independent copy of the collection."""
        return PSDCollection(self.psd)

    # -- description ----------------------------------------------------

    def summary(self) -> str:
        """
        Return a description of the collection as text.

        Returns
        -------
        str
            A first line with the number of PSDs and channels and the
            time span of their windows, then one line per PSD: position,
            source identifier, number and duration of the windows,
            number of frequencies and frequency step.
        """
        if not self.psd:
            return "PSDCollection: no PSDs"

        count = len(self.psd)
        channels = len(self.sid)
        head = (
            f"PSDCollection: {count} PSD{'' if count == 1 else 's'}, "
            f"{channels} channel{'' if channels == 1 else 's'}"
        )
        start, end = self.starttime, self.endtime

        if start is not None and end is not None:
            head += f", {start} - {end}"

        lines = [head]
        index_width = len(str(count - 1))
        sid_width = max(len(str(psd.head.sid)) for psd in self.psd)

        for index, psd in enumerate(self.psd):
            lines.append(
                f"  {index:>{index_width}}  "
                f"{str(psd.head.sid):<{sid_width}}  "
                f"{psd.windows} window{'' if psd.windows == 1 else 's'} "
                f"of {psd.duration:g} s, {psd.nfreq} frequencies, "
                f"step {psd.dfreq:.4g} Hz"
            )

        return "\n".join(lines)

    def info(self) -> None:
        """Print the description of the collection (see :meth:`summary`)."""
        print(self.summary())

    # -- properties -----------------------------------------------------

    @property
    def sid(self) -> list:
        """Source identifiers of the PSDs, without repetitions."""
        identifiers = []

        for psd in self.psd:
            if psd.head.sid not in identifiers:
                identifiers.append(psd.head.sid)

        return identifiers

    @property
    def starttime(self) -> Any:
        """
        Earliest start of the windows, or None.

        None if the collection is empty or a PSD has no start time.
        """
        times = [psd.starttime for psd in self.psd]

        if not times or any(time is None for time in times):
            return None

        return min(times)

    @property
    def endtime(self) -> Any:
        """
        Latest end of the windows, or None.

        None if the collection is empty or a PSD has no start time.
        """
        times = [psd.endtime for psd in self.psd]

        if not times or any(time is None for time in times):
            return None

        return max(times)

    @property
    def frequency(self) -> np.ndarray:
        """
        Common frequency axis, in Hz.

        Raises
        ------
        ValueError
            If the collection is empty or the PSDs have different
            frequency axes.
        """
        return self._common().frequency

    @property
    def data(self) -> np.ndarray:
        """
        Densities, one row per PSD (a new array).

        Raises
        ------
        ValueError
            If the collection is empty or the PSDs have different
            frequency axes.
        """
        self._common()
        return np.vstack([psd.data for psd in self.psd])

    @property
    def db(self) -> np.ndarray:
        """Densities in decibels, one row per PSD (see :attr:`data`)."""
        with np.errstate(divide="ignore"):
            return 10.0 * np.log10(self.data)

    # -- selection ------------------------------------------------------

    def select(
        self,
        sid: Any = None,
        starttime: Any = None,
        endtime: Any = None,
        *,
        eid: Any = None,
        duration: Optional[Real] = None,
    ) -> PSDCollection:
        """
        Return the PSDs of some channels, events or times.

        Parameters
        ----------
        sid : str or list of str, optional
            Channel pattern (``NET.STA.LOC.CHA`` with ``*``, ``?``,
            ``[...]``, ``{A,B}``) or list of patterns. Default: all.
        starttime, endtime : Date or str, optional
            Absolute time window: a PSD is selected if the span of its
            windows intersects the window (bounds included).
        eid : str or list of str, optional
            Event identifier or pattern with ``*`` and ``?``. Passed by
            name.
        duration : float, optional
            Seconds after ``starttime``, instead of ``endtime``. Passed
            by name.

        Returns
        -------
        PSDCollection
            New collection of copies, in the original order.

        Raises
        ------
        TypeError
            If a pattern or a window bound has the wrong type.
        ValueError
            If a pattern or the window is invalid, or a time window is
            given and a PSD has no start time.

        Notes
        -----
        The rules are those of ``StreamCollection.select``; the PSDs
        are never recomputed on a part of their windows.
        """
        patterns = None if sid is None else _sid_patterns(sid, "sid")
        events = _eid_patterns(eid)
        start, end = _time_bounds(starttime, endtime, duration,
                                  collection=True)
        kept = []

        for psd in self.psd:
            head = psd.head

            if patterns is not None and not any(
                pattern.matches(head.sid) for pattern in patterns
            ):
                continue

            if events is not None and not _eid_matches(head.eid, events):
                continue

            if start is not None or end is not None:
                if psd.starttime is None:
                    raise ValueError(
                        f"{head.sid}: a PSD without start time cannot be "
                        "selected by time"
                    )

                if (start is not None and psd.endtime < start) or (
                    end is not None and psd.starttime > end
                ):
                    continue

            kept.append(psd.copy())

        return PSDCollection._from_psds(kept)

    # -- helpers --------------------------------------------------------

    def _common(self) -> PSD:
        """Return the first PSD, checking a common frequency axis."""
        if not self.psd:
            raise ValueError("the collection is empty")

        first = self.psd[0]

        for psd in self.psd[1:]:
            if psd.nsamp != first.nsamp or not np.isclose(
                psd.delta, first.delta, rtol=_DELTA_TOLERANCE, atol=0.0
            ):
                raise ValueError("PSDs have different frequency axes")

        return first


# ----------------------------------------------------------------------------
# Helpers
# ----------------------------------------------------------------------------


def _check_positive(value: Any, name: str) -> float:
    """Return a finite, strictly positive real number."""
    if (
        not isinstance(value, Real)
        or isinstance(value, (bool, np.bool_))
    ):
        raise TypeError(f"{name} must be a real number")

    value = float(value)

    if not np.isfinite(value) or value <= 0.0:
        raise ValueError(f"{name} must be positive")

    return value


def _check_disjoint(stream: Stream) -> None:
    """
    Raise ValueError if records of a stream overlap in time, or if the
    stream has several records and one has no time.
    """
    records = list(stream.record)
    if len(records) < 2:
        return

    if any(record.time is None for record in records):
        raise ValueError(
            f"{stream.sid}: records without a start time; a stream with "
            "several records needs their times to tell whether they "
            "overlap"
        )

    order = sorted(range(len(records)), key=lambda k: records[k].time)
    for previous, current in zip(order, order[1:]):
        before, after = records[previous], records[current]
        gap = Record._time_difference(after.time, before.time) - (
            (before.nsamp - 1) * before.delta
        )
        if gap <= SNAP_TOLERANCE * before.delta:
            raise ValueError(
                f"{stream.sid}: records {previous} and {current} overlap "
                f"in time (from {after.time}); the windows of a PSD must "
                "come from records of one quantity without overlaps "
                "(different quantities or processing of one channel, as "
                "in an ESM event folder, are read separately)"
            )


def _has_window(stream: Stream, duration: Real, overlap: Any) -> bool:
    """
    Tell whether a PSD can be estimated from a stream.

    True if a record has a complete window, and also if a record has no
    sampling interval (so that the estimate reports the error).
    """
    for record in stream.record:
        if record.delta is None:
            return True

        size = windowing.window_size(record.delta, duration=duration)

        if windowing.window_starts(record.nsamp, size, overlap=overlap).size:
            return True

    return False


def _window_text(window: Any) -> str:
    """Return the name of a taper for the description."""
    if window is None:
        return "unknown taper"

    if isinstance(window, str):
        return window

    if isinstance(window, tuple):
        return " ".join(str(value) for value in window)

    return "custom taper"
