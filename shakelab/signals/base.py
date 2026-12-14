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
Core waveform classes and processing utilities.

This module provides the fundamental data structures used throughout
ShakeLab for uniformly sampled time-series analysis.

The main classes are:

- :class:`Header`, storing waveform metadata (defined in
  :mod:`shakelab.signals.header` and re-exported here).
- :class:`Record`, representing a continuous waveform segment together
  with its metadata.
- :class:`Stream`, representing a collection of temporally ordered
  records belonging to the same source.
- :class:`StreamCollection`, grouping multiple streams. With
  ``max_duration`` it holds time-limited circular streams
  (:class:`shakelab.signals.circular.CircularStream`, experimental).

The module also provides basic signal-processing utilities including
filtering, resampling, tapering, Fourier-domain operations, temporal
windowing, convolution, correlation, and response correction.

Waveform objects are designed to be lightweight, largely independent of
external libraries, and suitable for scientific processing pipelines.

Conventions
-----------
- Times are :class:`~shakelab.libutils.timeN.Date` instances (UTC);
  sampling interval ``delta`` in seconds and sampling rate ``rate`` in
  Hz, with ``rate = 1 / delta``.
- The description of the channel (coordinates, orientation,
  instrument response) is the
  :class:`~shakelab.signals.metadata.ChannelEpoch` of the record
  (``record.head.meta``), shared by the records of the same epoch (see
  :mod:`shakelab.signals.header`); :meth:`Record.set_metadata` assigns
  it from a metadata collection. Locations are
  :class:`~shakelab.libutils.geodeticN.WgsPoint` instances, given as
  ``(longitude, latitude[, elevation])``.
- Time tolerances are fractions of the sampling interval:
  :data:`MERGE_TOLERANCE` when joining records,
  :data:`SNAP_TOLERANCE` when matching times to samples.
- The ``info()`` methods print a summary for interactive inspection;
  they are the only functions of the module that print.
"""

from __future__ import annotations

import re
from copy import deepcopy
from fractions import Fraction
from numbers import Integral, Number, Real
from typing import TYPE_CHECKING, Any, Iterator, Optional

import numpy as np
from scipy import integrate, signal
from scipy.signal import windows

from shakelab.libutils.timeN import Date
from shakelab.libutils.utils import warn_external
from shakelab.signals import fourier
from shakelab.signals import metadata
from shakelab.signals.codes import SidPattern, parse_sid_pattern
from shakelab.signals import response
from shakelab.signals import windowing
from shakelab.signals.header import Header

if TYPE_CHECKING:
    # Annotations only: spectrogram, spectrum and psd sit above this
    # module.
    from shakelab.libutils.geodeticN import WgsPoint
    from shakelab.signals.psd import PSD, PSDCollection
    from shakelab.signals.spectrogram import Spectrogram
    from shakelab.signals.spectrum import Spectrum, SpectrumCollection

__all__ = [
    "MERGE_TOLERANCE",
    "SNAP_TOLERANCE",
    "Header",
    "Record",
    "Stream",
    "StreamCollection",
    "tukey_window",
]

MERGE_TOLERANCE = 0.5
"""
Default tolerance for joining contiguous records, as a fraction of the
sampling interval: two records are contiguous when the start of the
second one is within half a sample of the expected time (as in
libmseed). It absorbs the limited time resolution of data formats
(e.g. 0.1 ms in MiniSEED 2).
"""

SNAP_TOLERANCE = 1e-6
"""
Default tolerance for snapping a time to a sample of the sampling grid,
as a fraction of the sampling interval: a time this close to a sample
coincides with it. It only absorbs floating-point rounding.
"""


# ----------------------------------------------------------------------------
# Record
# ----------------------------------------------------------------------------


class Record:
    """
    Continuous waveform segment.

    A Record contains a one-dimensional array of samples and the
    associated metadata stored in a :class:`Header`.

    Parameters
    ----------
    data : array-like, optional
        Waveform samples. Scalar values are converted to one-sample
        arrays. Data must be one-dimensional.
    delta : float, optional
        Sampling interval in seconds.
    time : Date, str or other Date input, optional
        Start time of the record, in any format accepted by
        :class:`~shakelab.libutils.timeN.Date`.
    location : WgsPoint or sequence of float, optional
        Coordinates of the sensor ``(longitude, latitude[,
        elevation])``, stored in the channel metadata (see
        :attr:`location`).
    sid : str, optional
        Source identifier ``NET.STA.LOC.CHA``.
    eid : str, optional
        Event identifier.
    units : str, optional
        Physical units of the waveform samples.

    Notes
    -----
    Numerical operators return independent Record objects and never
    modify their operands. Signal-processing methods generally operate
    in place unless explicitly documented otherwise.

    The channel metadata (``head.meta``) are shared with the copies of
    the record; :attr:`sid`, :attr:`location`, :attr:`orientation` and
    :attr:`response` replace them with an updated copy when assigned,
    so they never change other records.
    """

    def __init__(
        self,
        data: Any = None,
        delta: Optional[Real] = None,
        time: Any = None,
        location: Any = None,
        sid: Optional[str] = None,
        eid: Optional[str] = None,
        units: Optional[str] = None,
    ) -> None:
        self.head = Header(
            delta=delta,
            time=time,
            sid=sid,
            eid=eid,
            units=units,
            parent=self,
        )

        if location is not None:
            self.location = location

        self._data = np.array([], dtype=float)

        if data is not None:
            self.data = data

    def __len__(self) -> int:
        """
        Return the number of samples.
        """
        return self.nsamp

    def __getitem__(self, key: Any) -> Any:
        """
        Return one sample, or a record of consecutive samples.

        Parameters
        ----------
        key : int or slice
            An integer selects one sample. A slice with step 1 (or
            none) returns a new :class:`Record` with the selected
            samples, starting at the time of its first sample.

        Returns
        -------
        number or Record
            Selected sample, or independent record of the selected
            samples.

        Raises
        ------
        TypeError
            If the key is not an integer or a slice (NumPy indexing,
            such as lists or masks, is done on :attr:`data`).
        ValueError
            If the slice step is not 1: taking every n-th sample would
            change the sampling without an anti-alias filter (see
            :meth:`resample`).
        IndexError
            If the integer index is out of range.

        Notes
        -----
        Unlike a slice of :attr:`data`, which is a view, a sliced record
        is a copy: changing it leaves this record unchanged.
        """
        if isinstance(key, slice):
            if key.step not in (None, 1):
                raise ValueError(
                    "record slices must have step 1; use resample to "
                    "change the sampling, or record.data[::step] for "
                    "the samples"
                )

            start, stop, _ = key.indices(self.nsamp)
            stop = max(stop, start)

            if self.time is not None and start and self.delta is None:
                raise ValueError(
                    "sampling interval is required to slice a record "
                    "with a start time"
                )

            record = Record()
            record.head = self.head.copy(parent=record)
            record.data = self.data[start:stop]

            if self.time is not None and start:
                record.time = self.time + start * self.delta

            return record

        if isinstance(key, Integral) and not isinstance(
            key, (bool, np.bool_)
        ):
            return self.data[key]

        raise TypeError(
            "record indices must be integers or slices; use "
            "record.data[...] for NumPy indexing"
        )

    def __iter__(self) -> Iterator[Any]:
        """
        Iterate over the waveform samples.
        """
        return iter(self.data)

    def __contains__(self, value: Any) -> bool:
        """
        Tell whether a value is one of the waveform samples.

        As in indexing, the elements of a record are its samples: a
        number is compared with them. To ask whether a time falls
        within the record use :meth:`overlaps`.

        Raises
        ------
        TypeError
            If ``value`` is not a number.
        """
        if not self._is_numeric_scalar(value):
            raise TypeError(
                "only numbers can be searched among the samples of a "
                "record; use record.overlaps(time, time) for a time"
            )

        return bool(np.any(self.data == value))

    def __str__(self) -> str:
        return self.summary()

    @staticmethod
    def _is_numeric_scalar(value):
        """
        Return whether a value is a supported numerical scalar.
        """
        return (
            isinstance(value, Number)
            and not isinstance(value, (bool, np.bool_))
        )

    @property
    def data(self) -> np.ndarray:
        """
        One-dimensional waveform data.
        """
        return self._data

    @data.setter
    def data(self, value: Any) -> None:
        array = np.asarray(value)

        if array.ndim == 0:
            array = array.reshape(1)

        if array.ndim != 1:
            raise ValueError(
                "record data must be one-dimensional"
            )

        self._data = array.copy()

    @property
    def sid(self) -> Optional[str]:
        """
        Source identifier.
        """
        return self.head.sid

    @sid.setter
    def sid(self, value: Optional[str]) -> None:
        self.head.sid = value

    @property
    def eid(self) -> Optional[str]:
        """
        Event identifier.
        """
        return self.head.eid

    @eid.setter
    def eid(self, value: Optional[str]) -> None:
        self.head.eid = value

    @property
    def nsamp(self) -> int:
        """
        Number of waveform samples.
        """
        return self.data.size

    @property
    def delta(self) -> Optional[float]:
        """
        Sampling interval in seconds.
        """
        return self.head.delta

    @delta.setter
    def delta(self, value: Optional[Real]) -> None:
        self.head.delta = value

    @property
    def rate(self) -> Optional[float]:
        """
        Sampling rate in samples per second.
        """
        return self.head.rate

    @rate.setter
    def rate(self, value: Optional[Real]) -> None:
        self.head.rate = value

    @property
    def time(self) -> Optional[Date]:
        """
        Start time of the record.
        """
        return self.head.time

    @time.setter
    def time(self, value: Any) -> None:
        self.head.time = value

    @property
    def location(self) -> Optional[WgsPoint]:
        """
        Coordinates of the sensor, from the channel metadata.
        """
        return self.head.meta.location

    @location.setter
    def location(self, value: Any) -> None:
        self.head.meta = self.head.meta.replace(location=value)

    @property
    def orientation(self) -> Optional[metadata.Orientation]:
        """
        Orientation of the component (azimuth, dip), from the channel
        metadata.
        """
        return self.head.meta.orientation

    @orientation.setter
    def orientation(self, value: Any) -> None:
        self.head.meta = self.head.meta.replace(orientation=value)

    @property
    def response(self) -> Optional[response.StageSet]:
        """
        Instrument response, from the channel metadata.
        """
        return self.head.meta.response

    @response.setter
    def response(self, value: Optional[response.StageSet]) -> None:
        self.head.meta = self.head.meta.replace(response=value)

    def set_metadata(self, source: Any) -> None:
        """
        Assign the channel metadata.

        Parameters
        ----------
        source : ChannelEpoch or MetadataCollection
            Channel epoch, or collection from which the epoch of the
            record is selected by source identifier and start time
            (:meth:`MetadataCollection.get`). A copy is stored.

        Raises
        ------
        TypeError
            If the source type is unsupported.
        ValueError
            If a channel epoch belongs to another channel or is not
            valid at the start of the record, or if the record has no
            source identifier to select from a collection.
        KeyError
            If the collection has no epoch of the channel valid at the
            start of the record.

        Warns
        -----
        MetadataWarning
            If different metadata are replaced, if the declared sampling
            rate differs from the rate of the record, or if the record
            extends beyond the end of the epoch.

        Notes
        -----
        The metadata replace those of the record, source identifier
        included (an epoch without identifier takes the one of the
        record).
        """
        _set_metadata(self, source, {})

    @property
    def peak(self) -> Optional[float]:
        """
        Maximum absolute sample amplitude.

        Returns
        -------
        number or None
            Maximum absolute amplitude, or ``None`` for an empty record.
        """
        if not self.nsamp:
            return None

        return np.max(np.abs(self.data))

    def copy(self) -> Record:
        """
        Return an independent copy of the record.

        Returns
        -------
        Record
            Copy containing independent waveform data and header. The
            channel metadata are shared (see the class notes).
        """
        record = Record()

        record.head = self.head.copy(parent=record)
        record.data = self.data.copy()

        return record

    def records(self) -> list[Record]:
        """
        Return the record in a list.

        Records, streams and collections share this method, so that
        any waveform container can be handled as a sequence of
        records.

        Returns
        -------
        list of Record
            The record itself (not a copy).
        """
        return [self]

    def summary(self) -> str:
        """
        Return a description of the record as text.

        Returns
        -------
        str
            One line: source identifier, time span, sampling rate,
            number of samples, and the units and the event identifier
            when they are known.
        """
        return f"Record {self.sid}: {_record_line(self)}"

    def info(self) -> None:
        """
        Print the description of the record (see :meth:`summary`).
        """
        print(self.summary())

    def write(
        self,
        target: Any,
        *,
        format: Optional[str] = None,
        owrite: bool = False,
        **options: Any,
    ) -> None:
        """
        Write the record to one or more files.

        Parameters
        ----------
        target : str or path-like
            Output file, directory (with ``format``), or file name
            template (see :meth:`StreamCollection.write`).
        format : str, optional
            Waveform format; inferred from ``target`` if omitted.
        owrite : bool, optional
            If True, overwrite existing files. Default is False.
        **options
            Options of the format writer.

        Notes
        -----
        Writing is delegated to :func:`shakelab.signals.io.writer`.

        Examples
        --------
        >>> record.write("record.sac")
        """
        # Local import: io sits above this module.
        from shakelab.signals import io

        io.writer(self, target, format=format, owrite=owrite, **options)

    # -- arithmetic -------------------------------------------------

    # NumPy defers to the reflected operators of the record (a NumPy
    # number times a record is a record) and its functions are refused:
    # they would return the samples without the header.
    __array_ufunc__ = None

    def __array__(self, dtype: Any = None, copy: Any = None) -> np.ndarray:
        """
        Return the samples as an array (``numpy.asarray(record)``).
        """
        if copy is False and dtype is not None and (
            np.dtype(dtype) != self.data.dtype
        ):
            raise ValueError(
                "a copy is needed to convert the samples to that type"
            )

        array = self.data if dtype is None else self.data.astype(dtype)

        return array.copy() if copy else array

    def _stacked(self, value: Record, operation: str) -> Record:
        """
        Return the sample-by-sample sum or difference of two records.
        """
        if (
            self.delta is None
            or value.delta is None
            or not np.isclose(self.delta, value.delta, rtol=1e-9, atol=0.0)
        ):
            raise ValueError(
                "records have incompatible sampling intervals"
            )

        if self.nsamp != value.nsamp:
            raise ValueError(
                f"records have different numbers of samples "
                f"({self.nsamp} and {value.nsamp}); extract a common "
                "window first"
            )

        if (self.time is None) != (value.time is None) or (
            self.time is not None
            and abs(self._time_difference(value.time, self.time))
            > SNAP_TOLERANCE * self.delta
        ):
            raise ValueError(
                "records do not start at the same time; extract a common "
                "window first, or set the time of one record to align "
                "them explicitly"
            )

        record = self.copy()

        if operation == "+":
            record.data = self.data + value.data
        else:
            record.data = self.data - value.data

        return record

    def __add__(self, value: Any) -> Record:
        """
        Return a new record with the sum of the samples.

        Parameters
        ----------
        value : Number or Record
            A number added to every sample, or a record added sample by
            sample (a stack). The records must have the same sampling
            interval, number of samples and start time (within
            :data:`SNAP_TOLERANCE` samples, or both without time); the
            result has the header of this record.

        Returns
        -------
        Record
            Independent result record.

        Raises
        ------
        TypeError
            If the operand is unsupported.
        ValueError
            If the records are not aligned.

        Notes
        -----
        Records are joined in time by :meth:`append`, not by ``+``.
        """
        if self._is_numeric_scalar(value):
            record = self.copy()
            record.data = record.data + value
            return record

        if isinstance(value, Record):
            return self._stacked(value, "+")

        return NotImplemented

    def __radd__(self, value: Any) -> Record:
        """
        Return a number plus the samples (also ``sum`` of records).
        """
        if self._is_numeric_scalar(value):
            return self.__add__(value)

        return NotImplemented

    def __sub__(self, value: Any) -> Record:
        """
        Return a new record with the difference of the samples.

        Parameters
        ----------
        value : Number or Record
            A number subtracted from every sample, or a record
            subtracted sample by sample (aligned as for ``+``).

        Returns
        -------
        Record
            Independent result record.

        Raises
        ------
        TypeError
            If the operand is unsupported.
        ValueError
            If the records are not aligned.
        """
        if self._is_numeric_scalar(value):
            record = self.copy()
            record.data = record.data - value
            return record

        if isinstance(value, Record):
            return self._stacked(value, "-")

        return NotImplemented

    def __rsub__(self, value: Any) -> Record:
        """
        Return a number minus every sample.
        """
        if not self._is_numeric_scalar(value):
            return NotImplemented

        record = self.copy()
        record.data = value - record.data
        return record

    def __mul__(self, value: Any) -> Record:
        """
        Return a scaled or convolved record.

        Parameters
        ----------
        value : Number, response, Record or array-like
            Numerical scale factor; instrumental response, i.e. a
            stage, a stage set, a channel epoch or a metadata
            collection (see :meth:`convolve_response`); or a kernel,
            a record or a sequence of samples, convolved as by
            :meth:`convolve` with its defaults.

        Returns
        -------
        Record
            Independent result record.

        Raises
        ------
        TypeError
            If the operand is unsupported.
        """
        record = self.copy()

        if self._is_numeric_scalar(value):
            record.data = record.data * value
            return record

        if isinstance(value, _response_types()):
            record.convolve_response(value)
            return record

        if isinstance(value, (Record, np.ndarray, list, tuple)):
            record.convolve(value)
            return record

        return NotImplemented

    def __rmul__(self, value: Any) -> Record:
        """
        Return a number, a response or a kernel times the record.
        """
        return self.__mul__(value)

    def __truediv__(self, value: Any) -> Record:
        """
        Return a scaled, response-deconvolved or deconvolved record.

        Parameters
        ----------
        value : Number, response, Record or array-like
            Numerical divisor; instrumental response, i.e. a stage, a
            stage set, a channel epoch or a metadata collection (see
            :meth:`deconvolve_response`); or a kernel, a record or a
            sequence of samples, removed as by :meth:`deconvolve` with
            its defaults (regularized spectral deconvolution, the
            inverse of ``*`` with a kernel).

        Returns
        -------
        Record
            Independent result record.

        Raises
        ------
        TypeError
            If the operand is unsupported.
        ZeroDivisionError
            If the numerical divisor is zero.
        """
        record = self.copy()

        if self._is_numeric_scalar(value):
            if value == 0:
                raise ZeroDivisionError(
                    "cannot divide a Record by zero"
                )
            record.data = record.data / value
            return record

        if isinstance(value, _response_types()):
            record.deconvolve_response(value)
            return record

        if isinstance(value, (Record, np.ndarray, list, tuple)):
            record.deconvolve(value)
            return record

        return NotImplemented

    @property
    def starttime(self) -> Optional[Date]:
        """
        Time of the first sample.

        Returns
        -------
        Date or None
            Record start time.
        """
        return self.head.time

    @property
    def endtime(self) -> Optional[Date]:
        """
        Time of the final sample.

        Returns
        -------
        Date or None
            Time corresponding to the final waveform sample. ``None`` is
            returned when the record has no start time or contains no
            samples.
        """
        if self.time is None or self.nsamp == 0:
            return None

        return self.time + self.duration

    @property
    def duration(self) -> float:
        """
        Time span between the first and final sample, in seconds.

        Returns
        -------
        float
            Record duration. An empty or one-sample record has zero
            duration.

        Notes
        -----
        Duration is defined as:

        ``(nsamp - 1) * delta``

        It therefore represents the time difference between the first and
        final samples, not the total width of ``nsamp`` sampling intervals.
        """
        if self.nsamp <= 1:
            return 0.0

        if self.delta is None:
            raise ValueError(
                "sampling interval is required to calculate duration"
            )

        return (self.nsamp - 1) * self.delta

    def _require_time_axis(self):
        """
        Validate the metadata required for temporal operations.

        Raises
        ------
        ValueError
            If the sampling interval or start time is undefined.
        """
        if self.delta is None:
            raise ValueError(
                "sampling interval is required for temporal operations"
            )

        if self.time is None:
            raise ValueError(
                "start time is required for temporal operations"
            )

    @staticmethod
    def _time_difference(time_1, time_0):
        """
        Return the difference between two times in seconds.

        Parameters
        ----------
        time_1, time_0 : Date
            Times to subtract.

        Returns
        -------
        float
            ``time_1 - time_0`` in seconds.
        """
        return float(time_1 - time_0)

    def _relative_time(self, value, name):
        """
        Convert a temporal value to seconds from record start.

        Parameters
        ----------
        value : Date, str or Real
            Absolute time or relative time in seconds.
        name : str
            Parameter name used in error messages.

        Returns
        -------
        float
            Time in seconds relative to the first record sample.

        Raises
        ------
        TypeError
            If the temporal representation is unsupported.
        """
        if isinstance(value, Date):
            self._require_time_axis()
            return self._time_difference(value, self.time)

        if isinstance(value, str):
            self._require_time_axis()
            return self._time_difference(Date(value), self.time)

        if (
            isinstance(value, Real)
            and not isinstance(value, (bool, np.bool_))
        ):
            value = float(value)

            if not np.isfinite(value):
                raise ValueError(
                    f"{name} must be finite"
                )

            return value

        raise TypeError(
            f"{name} must be a Date, string, or relative time in "
            "seconds"
        )

    def _relative_time_window(
        self,
        starttime=None,
        endtime=None,
        duration=None,
    ):
        """
        Convert a requested time window to record-relative seconds.

        Parameters
        ----------
        starttime, endtime : Date, str, float or None
            Window bounds: both times, or both seconds from the record
            start (see :func:`_check_bound_kinds`).
        duration : float, optional
            Window length after ``starttime`` (or after the record
            start), instead of ``endtime``.

        Returns
        -------
        tuple of float
            Relative start and end times.

        Raises
        ------
        ValueError
            If the requested interval is invalid.
        """
        _check_bound_kinds(starttime, endtime, duration)
        duration = _window_duration(duration)

        relative_start = 0.0
        relative_end = self.duration

        if starttime is not None:
            relative_start = self._relative_time(
                starttime,
                "starttime",
            )

        if endtime is not None:
            relative_end = self._relative_time(
                endtime,
                "endtime",
            )

        if duration is not None:
            relative_end = relative_start + duration

        if relative_end < relative_start:
            raise ValueError(
                "endtime precedes starttime"
            )

        return relative_start, relative_end

    def overlaps(self, starttime: Any = None, endtime: Any = None) -> bool:
        """
        Check whether a time window intersects the record.

        Parameters
        ----------
        starttime : Date, str or float, optional
            Start of the requested window.
        endtime : Date, str or float, optional
            End of the requested window.

        Returns
        -------
        bool
            ``True`` if the window contains at least one record sample.
        """
        _check_bound_kinds(starttime, endtime, None)

        start = (
            -np.inf if starttime is None
            else self._relative_time(starttime, "starttime")
        )
        end = (
            np.inf if endtime is None
            else self._relative_time(endtime, "endtime")
        )

        if end < start:
            raise ValueError("endtime precedes starttime")

        if self.nsamp == 0:
            return False

        return not (end < 0.0 or start > self.duration)

    def time_axis(
        self,
        reference: Any = "relative",
        shift: float = 0.0,
    ) -> np.ndarray:
        """
        Generate the record time axis, in seconds.

        Parameters
        ----------
        reference : {"relative", "absolute"} or Date, optional
            Origin of the time axis:

            - ``"relative"`` (or ``"r"``): the record start time, so the
              axis starts from zero (default);
            - ``"absolute"`` (or ``"a"``): the internal epoch of
              :class:`~shakelab.libutils.timeN.Date`
              (0001-01-01T00:00:00Z);
            - a :class:`~shakelab.libutils.timeN.Date`, or any value
              accepted by it (e.g. an ISO 8601 string): seconds relative
              to that time, useful to align several records.
        shift : float, optional
            Additional shift in seconds.

        Returns
        -------
        numpy.ndarray
            Time coordinate of each waveform sample.

        Raises
        ------
        ValueError
            If the sampling interval is missing, or if an absolute or
            date reference is requested without a record start time.

        Notes
        -----
        Absolute times are about 6e10 seconds today, so in double
        precision they resolve only about 10 microseconds. A date
        reference keeps the full precision: the offset between the
        record start and the reference is computed exactly before
        conversion to float.
        """
        if self.delta is None:
            raise ValueError(
                "sampling interval is required to generate a time axis"
            )

        if (
            not isinstance(shift, Real)
            or isinstance(shift, (bool, np.bool_))
        ):
            raise TypeError("shift must be a real number")

        shift = float(shift)

        if not np.isfinite(shift):
            raise ValueError("shift must be finite")

        axis = np.arange(self.nsamp, dtype=float) * self.delta

        if isinstance(reference, str) and reference in ("relative", "r"):
            return axis + shift

        if self.time is None:
            raise ValueError(
                "start time is required for an absolute or date-"
                "referenced time axis"
            )

        if isinstance(reference, str) and reference in ("absolute", "a"):
            return axis + self.time.to_seconds() + shift

        try:
            origin = Date(reference)
        except (TypeError, ValueError) as error:
            raise ValueError(
                "reference must be 'relative', 'absolute' or a date"
            ) from error

        offset = float(self.time - origin)

        return axis + offset + shift

    @property
    def taxis(self) -> np.ndarray:
        """
        Relative time axis in seconds.
        """
        return self.time_axis()

    def append(
        self,
        record: Record,
        enforce: bool = False,
        fillvalue: float = 0.0,
        merge_tolerance: Optional[float] = None,
    ) -> None:
        """
        Append another record to the current record.

        The record must follow the current one without a gap or an
        overlap, unless ``enforce`` is True; records that cannot be
        joined are kept separate by :meth:`Stream.append`.

        Parameters
        ----------
        record : Record
            Record to append.
        enforce : bool, optional
            If ``False``, only directly contiguous records are appended.
            If ``True``, integer-sample gaps are filled and integer-sample
            overlaps are resolved by retaining the current record up to
            the first sample of the new record.
        fillvalue : scalar, optional
            Value used to fill gaps when ``enforce=True``.
        merge_tolerance : float, optional
            Maximum distance from an integer sample offset, expressed as
            a fraction of one sampling interval. Default is
            :data:`MERGE_TOLERANCE` (half a sample).

        Raises
        ------
        TypeError
            If ``record`` is not a Record.
        ValueError
            If metadata or sampling parameters are incompatible, or if
            the records are not contiguous (a gap, an overlap or an
            offset off the sampling grid) and ``enforce`` is False.

        Notes
        -----
        The method modifies the current record in place.

        The channel metadata must be the same; empty metadata (see
        :attr:`ChannelEpoch.empty`) are compatible with any, and the
        joined record keeps the non-empty ones.

        For overlapping records with ``enforce=True``, samples from the
        new record take precedence from its start time onward.
        """
        if self._join(record, enforce, fillvalue, merge_tolerance):
            return
        offset = self._time_difference(
            record.starttime, self.endtime + self.delta
        )
        if np.isclose(offset / self.delta, round(offset / self.delta),
                      rtol=0.0, atol=MERGE_TOLERANCE
                      if merge_tolerance is None else merge_tolerance):
            kind = "gap" if offset > 0 else "overlap"
            detail = f"{kind} of {abs(offset):.6g} s"
        else:
            detail = "offset off the sampling grid"
        raise ValueError(
            f"records are not contiguous ({detail}); join them with "
            f"enforce=True or keep them separate in a Stream"
        )

    def contiguous(
        self,
        record: Record,
        *,
        merge_tolerance: Optional[float] = None,
    ) -> bool:
        """
        Tell whether another record continues this one.

        A record continues this one when its first sample is the next
        sample of this record, without a gap or an overlap, with the
        same sampling interval and compatible channel metadata: the
        records that :meth:`append` joins without ``enforce``.

        Parameters
        ----------
        record : Record
            Record that may follow this one.
        merge_tolerance : float, optional
            Largest distance of the first sample of ``record`` from the
            next sample of this record, as a fraction of a sampling
            interval. Default is :data:`MERGE_TOLERANCE` (half a
            sample).

        Returns
        -------
        bool
            True if ``record`` continues this record. Records without
            samples, start time or sampling interval do not continue
            one another.

        Raises
        ------
        TypeError
            If ``record`` is not a Record, or ``merge_tolerance`` is not
            a real number.
        ValueError
            If ``merge_tolerance`` is negative or not finite.

        Examples
        --------
        >>> first.contiguous(second)
        True
        >>> first.append(second)        # joined without gaps
        """
        if not isinstance(record, Record):
            raise TypeError("record must be a Record instance")
        if merge_tolerance is None:
            merge_tolerance = MERGE_TOLERANCE
        if (
            not isinstance(merge_tolerance, Real)
            or isinstance(merge_tolerance, (bool, np.bool_))
        ):
            raise TypeError("merge_tolerance must be a real number")
        if not np.isfinite(merge_tolerance) or merge_tolerance < 0.0:
            raise ValueError(
                "merge_tolerance must be finite and non-negative"
            )

        if (
            self.nsamp == 0 or record.nsamp == 0
            or self.time is None or record.time is None
            or self.delta is None or record.delta is None
        ):
            return False
        if not np.isclose(self.delta, record.delta, rtol=1e-9, atol=0.0):
            return False
        if (
            self.sid is not None and record.sid is not None
            and self.sid != record.sid
        ):
            return False
        if not _compatible_meta(self.head.meta, record.head.meta):
            return False

        offset = self._time_difference(
            record.starttime, self.endtime + self.delta
        ) / self.delta
        return abs(offset) <= merge_tolerance

    def _join(
        self,
        record: Record,
        enforce: bool,
        fillvalue: float,
        merge_tolerance: Optional[float],
    ) -> bool:
        """Append ``record`` if possible; return whether it was joined."""
        if not isinstance(record, Record):
            raise TypeError(
                "record must be a Record instance"
            )

        if not isinstance(enforce, bool):
            raise TypeError("enforce must be a boolean")

        if merge_tolerance is None:
            merge_tolerance = MERGE_TOLERANCE

        if (
            not isinstance(merge_tolerance, Real)
            or isinstance(merge_tolerance, (bool, np.bool_))
        ):
            raise TypeError("merge_tolerance must be a real number")

        merge_tolerance = float(merge_tolerance)

        if not np.isfinite(merge_tolerance) or merge_tolerance < 0.0:
            raise ValueError(
                "merge_tolerance must be finite and non-negative"
            )

        if self.nsamp == 0:
            self.head = record.head.copy(parent=self)
            self.data = record.data.copy()
            return True

        if record.nsamp == 0:
            return True

        self._require_time_axis()
        record._require_time_axis()

        if not np.isclose(
            self.delta,
            record.delta,
            rtol=1e-9,
            atol=0.0,
        ):
            raise ValueError(
                "records have incompatible sampling intervals"
            )

        if (
            self.sid is not None
            and record.sid is not None
            and self.sid != record.sid
        ):
            raise ValueError(
                "records have different source identifiers"
            )

        meta = _merged_meta(self.head.meta, record.head.meta)

        expected_time = self.endtime + self.delta
        offset_time = self._time_difference(
            record.starttime,
            expected_time,
        )
        offset_samples = offset_time / self.delta
        sample_offset = int(round(offset_samples))

        if not np.isclose(
            offset_samples,
            sample_offset,
            rtol=0.0,
            atol=merge_tolerance,
        ):
            if enforce:
                raise ValueError(
                    "record offset is not aligned with the sampling grid"
                )

            return False

        if sample_offset == 0:
            self.data = np.concatenate(
                (self.data, record.data)
            )
            self.head.meta = meta
            return True

        if not enforce:
            return False

        if sample_offset > 0:
            gap = np.full(
                sample_offset,
                fillvalue,
                dtype=np.result_type(
                    self.data.dtype,
                    record.data.dtype,
                    type(fillvalue),
                ),
            )

            self.data = np.concatenate(
                (self.data, gap, record.data)
            )
            self.head.meta = meta
            return True

        overlap = -sample_offset

        if overlap >= self.nsamp:
            raise ValueError(
                "new record starts before the current record; sort the "
                "records first (sort) or join them with "
                "extract(merge=True, enforce=True)"
            )

        keep_samples = self.nsamp - overlap

        self.data = np.concatenate(
            (
                self.data[:keep_samples],
                record.data,
            )
        )
        self.head.meta = meta

        return True

    def _sample_window(
        self, starttime, endtime, snap_tolerance, duration=None
    ):
        """
        Return the indices of the first and last samples in a window.

        Parameters
        ----------
        starttime, endtime : Date, str, float or None
            Window bounds (see :meth:`cut`).
        snap_tolerance : float
            Snapping tolerance, as a fraction of the sampling interval.
        duration : float, optional
            Window length, instead of ``endtime`` (see :meth:`cut`).

        Returns
        -------
        tuple of int or None
            ``(first, last)`` sample indices, both included, or ``None``
            when no sample falls within the window.
        """
        if self.nsamp == 0:
            return None

        relative_start, relative_end = self._relative_time_window(
            starttime=starttime,
            endtime=endtime,
            duration=duration,
        )

        index_start = max(
            int(np.ceil(relative_start / self.delta - snap_tolerance)),
            0,
        )
        index_end = min(
            int(np.floor(relative_end / self.delta + snap_tolerance)),
            self.nsamp - 1,
        )

        if index_start > index_end:
            return None

        return index_start, index_end

    def _window_indices(self, starttime, endtime, duration, snap_tolerance):
        """
        Check a window and return the indices of its samples.

        See :meth:`_sample_window`; raises ``ValueError`` when no sample
        falls within the window.
        """
        snap_tolerance = _snap_tolerance(snap_tolerance)

        if self.delta is None:
            raise ValueError(
                "sampling interval is required to cut a record"
            )

        window = self._sample_window(
            starttime, endtime, snap_tolerance, duration
        )

        if window is None:
            raise ValueError(
                "no sample of the record falls within the requested "
                "time window"
            )

        return window

    def cut(
        self,
        starttime: Any = None,
        endtime: Any = None,
        *,
        duration: Optional[Real] = None,
        snap_tolerance: float = SNAP_TOLERANCE,
    ) -> None:
        """
        Cut the record, in place, to the samples within a time window.

        Parameters
        ----------
        starttime : Date, str or float, optional
            Start of the window. Numerical values are seconds from the
            record start. Default is the record start.
        endtime : Date, str or float, optional
            End of the window, included. Numerical values are seconds
            from the record start. Default is the record end.
        duration : float, optional
            Length of the window in seconds, after ``starttime`` (or
            after the record start), instead of ``endtime``.
        snap_tolerance : float, optional
            Times closer than this to a sample, as a fraction of one
            sampling interval, are treated as coinciding with it.
            Default is :data:`SNAP_TOLERANCE`.

        Raises
        ------
        TypeError
            If a bound is of an unsupported type, if one bound is a time
            and the other a number of seconds, or if ``snap_tolerance``
            or ``duration`` is not a real number.
        ValueError
            If the snap_tolerance or the duration is invalid, both
            ``endtime`` and ``duration`` are given, the sampling
            interval is missing, the window is reversed, or no sample
            of the record falls within the window.

        Notes
        -----
        The retained samples are those whose times lie within the
        window, bounds included: the first sample at or after
        ``starttime`` and the last sample at or before ``endtime``. The
        window does not need to be aligned with the sampling grid; the
        start time of the result is the time of its first sample.

        A time and a number of seconds are not mixed in one window:
        ``cut("2012-05-20T02:04:00", 30)`` would end 30 s after the
        record start, not after ``starttime``. A length after a time is
        given by ``duration``. An empty record is left unchanged.
        """
        if self.nsamp == 0:
            _snap_tolerance(snap_tolerance)
            return

        index_start, index_end = self._window_indices(
            starttime, endtime, duration, snap_tolerance
        )

        # The final requested sample is included.
        self.data = self.data[index_start:index_end + 1]

        if self.time is not None:
            self.time = self.time + index_start * self.delta

    def extract(
        self,
        starttime: Any = None,
        endtime: Any = None,
        *,
        duration: Optional[Real] = None,
        snap_tolerance: float = SNAP_TOLERANCE,
    ) -> Record:
        """
        Return an independent record with the samples of a time window.

        See :meth:`cut`, of which this is the non-destructive variant:
        the arguments, the errors and the window are the same. Only the
        samples of the window are copied.

        Parameters
        ----------
        starttime : Date, str or float, optional
            Start of the window.
        endtime : Date, str or float, optional
            End of the window, included.
        duration : float, optional
            Length of the window in seconds, instead of ``endtime``.
        snap_tolerance : float, optional
            Times closer than this to a sample, as a fraction of one
            sampling interval, are treated as coinciding with it.

        Returns
        -------
        Record
            Extracted record (a copy of an empty record is returned for
            an empty record).
        """
        if self.nsamp == 0:
            _snap_tolerance(snap_tolerance)
            return self.copy()

        index_start, index_end = self._window_indices(
            starttime, endtime, duration, snap_tolerance
        )

        return self[index_start:index_end + 1]

    def split(
        self,
        duration: Real,
        *,
        overlap: Optional[Real] = None,
    ) -> Stream:
        """
        Return the windows of the record as a Stream.

        Parameters
        ----------
        duration : float
            Duration of each window, in seconds (rounded to a number of
            samples, see :func:`shakelab.signals.windowing.window_size`).
        overlap : float, optional
            Fractional overlap between consecutive windows, in
            ``[0, 1)``. Default is no overlap. Passed by name.

        Returns
        -------
        Stream
            New stream with one record per complete window: copies of
            the samples, with the header of the record and the time of
            their first sample. Empty if the record is shorter than one
            window; the samples after the last complete window are left
            out.

        Raises
        ------
        ValueError
            If the record has no sampling interval, or the window
            arguments are invalid.

        Notes
        -----
        Windows that overlap are kept as separate records of the stream.
        Records that start at the same time with the same sampling
        interval give windows at the same times.
        """
        if self.delta is None:
            raise ValueError("sampling interval is required to split")

        size = windowing.window_size(self.delta, duration=duration)
        starts = windowing.window_starts(self.nsamp, size, overlap=overlap)
        stream = Stream(self.sid)
        stream._replace_records(
            self[int(start):int(start) + size] for start in starts
        )

        return stream

    def remove_mean(self) -> None:
        """
        Remove the arithmetic mean from the waveform data.

        Notes
        -----
        The operation is performed in place. Empty records are left
        unchanged.
        """
        if self.nsamp == 0:
            return

        self.data = self.data - np.mean(self.data)

    def detrend(self, kind: str = "linear") -> None:
        """
        Remove a trend from the waveform data.

        Parameters
        ----------
        kind : {"linear", "constant"}, optional
            ``"linear"`` (default) removes the least-squares straight
            line, ``"constant"`` the mean (as :meth:`remove_mean`).

        Raises
        ------
        TypeError
            If ``kind`` is not a string.
        ValueError
            If ``kind`` is unknown.

        Notes
        -----
        The operation is performed in place. Empty records are left
        unchanged. A linear trend (drift, offset of a tilted sensor) is
        removed before tapering and correcting the instrument response.
        """
        if not isinstance(kind, str):
            raise TypeError("kind must be a string")

        if kind not in ("linear", "constant"):
            raise ValueError("kind must be 'linear' or 'constant'")

        if self.nsamp == 0:
            return

        self.data = signal.detrend(
            np.asarray(self.data, dtype=float), type=kind
        )

    def filter(
        self,
        *,
        highpass: Optional[float] = None,
        lowpass: Optional[float] = None,
        order: int = 4,
        causal: bool = False,
    ) -> None:
        """
        Apply a Butterworth filter to the waveform data.

        Parameters
        ----------
        highpass : float, optional
            High-pass corner frequency in hertz.
        lowpass : float, optional
            Low-pass corner frequency in hertz.
        order : int, optional
            Butterworth filter order. Default is 4.
        causal : bool, optional
            If ``False``, filter forward and backward: zero phase, with
            the amplitude squared (-6 dB at the corners). If ``True``,
            filter once forward: a causal (and minimum-phase) filter,
            which delays the signal (-3 dB at the corners). Default is
            ``False``.

        Raises
        ------
        TypeError
            If a parameter has the wrong type.
        ValueError
            If no corner frequency is provided, if the filter parameters
            are invalid, or if the record is too short for zero-phase
            filtering.

        Notes
        -----
        The operation is performed in place. All parameters are passed
        by name. The filter is designed by
        :func:`shakelab.signals.fourier.butterworth_sos`;
        ``Spectrum.filter`` applies the same filter to a spectrum.
        """
        if self.nsamp == 0:
            return

        if self.delta is None:
            raise ValueError(
                "sampling interval is required for filtering"
            )

        if not isinstance(causal, bool):
            raise TypeError("causal must be a boolean")

        sos = fourier.butterworth_sos(
            self.rate,
            highpass=highpass,
            lowpass=lowpass,
            order=order,
        )

        if causal:
            self.data = signal.sosfilt(
                sos,
                self.data,
            )
            return

        try:
            self.data = signal.sosfiltfilt(
                sos,
                self.data,
            )
        except ValueError as error:
            raise ValueError(
                "record is too short for zero-phase filtering"
            ) from error

    def resample(
        self,
        new_delta: Real,
        method: str = "interp",
        antialias: bool = True,
    ) -> None:
        """
        Resample the waveform to a new sampling interval.

        Parameters
        ----------
        new_delta : float
            New sampling interval in seconds.
        method : {"scipy", "fft", "interp"}, optional
            Resampling method:

            - ``"scipy"`` or ``"fft"`` uses Fourier-domain resampling
              through :func:`scipy.signal.resample`. The ratio between
              the new and the old sampling interval must be a fraction
              with a denominator up to 1000 (e.g. 2, 1/2, 3/2).
            - ``"interp"`` uses linear interpolation.

            Default is ``"interp"``.
        antialias : bool, optional
            Apply a low-pass anti-alias filter before interpolation when
            downsampling. Fourier-domain resampling already performs the
            corresponding spectral truncation. Default is ``True``.

        Raises
        ------
        ValueError
            If the sampling interval or method is invalid, or if the
            record is too short for the requested anti-alias filter.

        Notes
        -----
        The operation is performed in place. The start time is preserved.

        The output samples cover the original record without
        extrapolation:

        ``new_nsamp = floor(duration / new_delta) + 1``

        so the final sample lies at or before the original final
        sample, by less than one new sampling interval.

        Fourier-domain resampling treats the record as periodic, so
        records that do not start and end smoothly (e.g. not tapered)
        show oscillations near their ends. Before the transform the
        record is extended with zeros by fewer samples than the
        denominator of the interval ratio, so that its total length is
        a whole number of new sampling intervals.
        """
        if (
            not isinstance(new_delta, Real)
            or isinstance(new_delta, (bool, np.bool_))
        ):
            raise TypeError(
                "new_delta must be a real number"
            )

        new_delta = float(new_delta)

        if not np.isfinite(new_delta):
            raise ValueError(
                "new_delta must be finite"
            )

        if new_delta <= 0.0:
            raise ValueError(
                "new_delta must be strictly positive"
            )

        if not isinstance(antialias, bool):
            raise TypeError(
                "antialias must be a boolean"
            )

        method = str(method).lower()

        if method not in ("scipy", "fft", "interp"):
            raise ValueError(
                "method must be 'scipy', 'fft', or 'interp'"
            )

        if self.delta is None:
            raise ValueError(
                "sampling interval is required for resampling"
            )

        if self.nsamp == 0:
            self.delta = new_delta
            return

        if np.isclose(
            self.delta,
            new_delta,
            rtol=1e-12,
            atol=0.0,
        ):
            self.delta = new_delta
            return

        if self.nsamp == 1:
            self.delta = new_delta
            return

        old_delta = self.delta
        old_duration = self.duration

        new_nsamp = int(
            np.floor(old_duration / new_delta + SNAP_TOLERANCE)
        ) + 1

        if method in ("scipy", "fft"):
            self.data = _fft_resample(
                self.data,
                old_delta,
                new_delta,
                new_nsamp,
            )

        else:
            data = self.data

            if antialias and new_delta > old_delta:
                new_nyquist = 0.5 / new_delta

                # Keep the cutoff slightly below the new Nyquist
                # frequency to provide a finite transition band.
                cutoff = 0.9 * new_nyquist

                sos = signal.butter(
                    4,
                    cutoff,
                    btype="lowpass",
                    fs=1.0 / old_delta,
                    output="sos",
                )

                try:
                    data = signal.sosfiltfilt(
                        sos,
                        data,
                    )
                except ValueError as error:
                    raise ValueError(
                        "record is too short for anti-alias filtering"
                    ) from error

            old_time = np.arange(
                self.nsamp,
                dtype=float,
            ) * old_delta

            new_time = np.arange(
                new_nsamp,
                dtype=float,
            ) * new_delta

            # Guard against floating-point rounding of the final time.
            new_time = np.minimum(
                new_time,
                old_duration,
            )

            if np.iscomplexobj(data):
                real = np.interp(
                    new_time,
                    old_time,
                    data.real,
                )
                imag = np.interp(
                    new_time,
                    old_time,
                    data.imag,
                )
                self.data = real + 1j * imag
            else:
                self.data = np.interp(
                    new_time,
                    old_time,
                    data,
                )

        self.delta = new_delta

    def taper(self, time: Any = 0.1) -> None:
        """
        Apply a Tukey (cosine) taper to the waveform.

        Parameters
        ----------
        time : float or tuple of float, optional
            Taper duration at each end of the record, in seconds, or
            the pair ``(start, end)`` of durations at the beginning and
            at the end (0 leaves that end unchanged). A negative value
            (not in a pair) applies a full cosine taper. Default is 0.1
            seconds.

        Raises
        ------
        TypeError
            If ``time`` is not a real number or a pair of them.
        ValueError
            If the sampling interval is missing, or a duration is not
            finite or, in a pair, negative.

        Notes
        -----
        The operation is performed in place. Each cosine part covers at
        most half the record: a longer duration gives the half cosine
        of a full (Hann) taper at that end.
        """
        if self.nsamp == 0:
            return

        if self.delta is None:
            raise ValueError(
                "sampling interval is required for tapering"
            )

        if isinstance(time, (tuple, list)):
            if len(time) != 2:
                raise ValueError(
                    "time must be a duration or a pair (start, end)"
                )
            start, end = (_taper_time(value) for value in time)
            if start < 0.0 or end < 0.0:
                raise ValueError(
                    "taper durations in a pair must be non-negative"
                )
            half = self.nsamp // 2
            window = np.ones(self.nsamp)
            if start > 0.0:
                window[:half] = tukey_window(
                    self.nsamp, self._taper_alpha(start)
                )[:half]
            if end > 0.0:
                window[half:] = tukey_window(
                    self.nsamp, self._taper_alpha(end)
                )[half:]
            self.data = self.data * window
            return

        time = _taper_time(time)

        if time < 0.0:
            alpha = 1.0
        elif time == 0.0:
            return
        else:
            alpha = self._taper_alpha(time)

        self.data = self.data * tukey_window(
            self.nsamp,
            alpha,
        )

    def _taper_alpha(self, time: float) -> float:
        """Tukey parameter of a cosine part of ``time`` seconds."""
        return min(2.0 * time / (self.nsamp * self.delta), 1.0)

    def zero_padding(self, time: Optional[float] = None) -> None:
        """
        Append zero-valued samples to the waveform.

        Parameters
        ----------
        time : float, optional
            Padding duration in seconds. If omitted, append the same
            number of samples currently contained in the record.

        Raises
        ------
        ValueError
            If the requested duration does not correspond to an integer
            number of samples.

        Notes
        -----
        The operation is performed in place.
        """
        if self.delta is None:
            raise ValueError(
                "sampling interval is required for zero padding"
            )

        if time is None:
            zero_count = self.nsamp

        else:
            if (
                not isinstance(time, Real)
                or isinstance(time, (bool, np.bool_))
            ):
                raise TypeError(
                    "time must be a real number"
                )

            time = float(time)

            if not np.isfinite(time):
                raise ValueError(
                    "time must be finite"
                )

            if time < 0.0:
                raise ValueError(
                    "time must be non-negative"
                )

            sample_count = time / self.delta
            zero_count = int(round(sample_count))

            if not np.isclose(
                sample_count,
                zero_count,
                rtol=0.0,
                atol=SNAP_TOLERANCE,
            ):
                raise ValueError(
                    "padding duration is not aligned with the "
                    "sampling grid"
                )

        if zero_count == 0:
            return

        zeros = np.zeros(
            zero_count,
            dtype=self.data.dtype,
        )

        self.data = np.concatenate(
            (self.data, zeros)
        )

    def shift(self, time: float, padding: bool = True) -> None:
        """
        Shift the waveform relative to its fixed time window.

        Parameters
        ----------
        time : float
            Time shift in seconds.
        padding : bool, optional
            If ``True``, temporarily append zeros to reduce circular
            wrap-around. Default is ``True``.

        Notes
        -----
        The operation is performed in place. The record start time is not
        changed: waveform samples are shifted within the existing time
        window.

        The Fourier-domain implementation supports fractional-sample
        shifts.
        """
        if self.nsamp == 0:
            return

        if self.delta is None:
            raise ValueError(
                "sampling interval is required for shifting"
            )

        if (
            not isinstance(time, Real)
            or isinstance(time, (bool, np.bool_))
        ):
            raise TypeError(
                "time must be a real number"
            )

        time = float(time)

        if not np.isfinite(time):
            raise ValueError(
                "time must be finite"
            )

        if not isinstance(padding, bool):
            raise TypeError(
                "padding must be a boolean"
            )

        original_nsamp = self.nsamp

        if padding:
            data = np.concatenate(
                (
                    self.data,
                    np.zeros(
                        original_nsamp,
                        dtype=self.data.dtype,
                    ),
                )
            )
        else:
            data = self.data

        if np.iscomplexobj(data):
            # The shift is linear: real and imaginary parts are shifted
            # separately by the real-valued Fourier implementation.
            shifted = (
                fourier.shift_time(data.real, self.delta, time)
                + 1j * fourier.shift_time(data.imag, self.delta, time)
            )
        else:
            shifted = fourier.shift_time(data, self.delta, time)

        self.data = shifted[:original_nsamp]

    def integrate(self, method: str = "fft") -> None:
        """
        Integrate the waveform in time.

        Parameters
        ----------
        method : {"fft", "cum"}, optional
            Integration method:

            - ``"fft"`` performs periodic Fourier-domain integration.
            - ``"cum"`` performs cumulative trapezoidal integration.

            Default is ``"fft"``.

        Notes
        -----
        The operation is performed in place.

        Fourier-domain integration removes the zero-frequency component,
        because a constant integration term cannot be determined from the
        waveform alone.
        """
        if self.delta is None:
            raise ValueError(
                "sampling interval is required for integration"
            )

        method = str(method).lower()

        if method not in ("fft", "cum"):
            raise ValueError(
                "method must be 'fft' or 'cum'"
            )

        if self.nsamp == 0:
            return

        if self.nsamp == 1:
            self.data = np.zeros(
                1,
                dtype=np.result_type(
                    self.data.dtype,
                    float,
                ),
            )
            return

        if method == "cum":
            self.data = integrate.cumulative_trapezoid(
                self.data,
                dx=self.delta,
                initial=0.0,
            )
            return

        self.data = _fft_derivative(
            self.data,
            order=-1,
            period=self.nsamp * self.delta,
        )

    def differentiate(self, method: str = "fft") -> None:
        """
        Differentiate the waveform in time.

        Parameters
        ----------
        method : {"fft", "grad"}, optional
            Differentiation method:

            - ``"fft"`` performs periodic Fourier-domain
              differentiation.
            - ``"grad"`` uses finite differences through
              :func:`numpy.gradient`.

            Default is ``"fft"``.

        Notes
        -----
        The operation is performed in place.
        """
        if self.delta is None:
            raise ValueError(
                "sampling interval is required for differentiation"
            )

        method = str(method).lower()

        if method not in ("fft", "grad"):
            raise ValueError(
                "method must be 'fft' or 'grad'"
            )

        if self.nsamp == 0:
            return

        if self.nsamp == 1:
            self.data = np.zeros(
                1,
                dtype=np.result_type(
                    self.data.dtype,
                    float,
                ),
            )
            return

        if method == "grad":
            self.data = np.gradient(
                self.data,
                self.delta,
            )
            return

        self.data = _fft_derivative(
            self.data,
            order=1,
            period=self.nsamp * self.delta,
        )

    @staticmethod
    def _as_waveform_data(value, name="data"):
        """
        Convert an input object to a one-dimensional waveform array.

        Parameters
        ----------
        value : Record or array-like
            Input waveform or kernel.
        name : str, optional
            Name used in error messages.

        Returns
        -------
        numpy.ndarray
            Independent one-dimensional array.

        Raises
        ------
        TypeError
            If the input cannot be converted to an array.
        ValueError
            If the resulting array is not one-dimensional or is empty.
        """
        if isinstance(value, Record):
            array = value.data
        else:
            try:
                array = np.asarray(value)
            except Exception as error:
                raise TypeError(
                    f"{name} must be a Record or an array-like "
                    "object"
                ) from error

        if array.ndim == 0:
            array = array.reshape(1)

        if array.ndim != 1:
            raise ValueError(
                f"{name} must be one-dimensional"
            )

        if array.size == 0:
            raise ValueError(
                f"{name} cannot be empty"
            )

        return array.copy()

    @staticmethod
    def _validate_signal_mode(mode):
        """
        Validate a SciPy convolution or correlation mode.
        """
        if mode not in ("full", "same", "valid"):
            raise ValueError(
                "mode must be 'full', 'same', or 'valid'"
            )

    @staticmethod
    def _validate_signal_method(method):
        """
        Validate a SciPy convolution or correlation method.
        """
        if method not in ("auto", "direct", "fft"):
            raise ValueError(
                "method must be 'auto', 'direct', or 'fft'"
            )

    def _replace_from_record(self, record):
        """
        Replace data and metadata using another Record.

        Parameters
        ----------
        record : Record
            Source record.

        Notes
        -----
        The header is copied and associated with the current Record,
        preventing stale parent references.
        """
        if not isinstance(record, Record):
            raise TypeError(
                "result must be a Record instance"
            )

        self.head = record.head.copy(parent=self)
        self.data = record.data.copy()

    def to_spectrum(self) -> Spectrum:
        """
        Convert the record to a frequency-domain Spectrum.

        Returns
        -------
        Spectrum
            Spectrum generated from the current record.

        Notes
        -----
        The conversion is implemented by
        :meth:`shakelab.signals.spectrum.Spectrum.from_record`; the
        spectrum receives a copy of the record header.
        """
        # Spectrum sits above Record in the import hierarchy: the
        # conversion is delegated with a local import.
        from shakelab.signals.spectrum import Spectrum

        return Spectrum.from_record(self)

    def psd(
        self,
        duration: Real,
        *,
        overlap: Optional[Real] = 0.5,
        window: Any = "hann",
        detrend: Optional[str] = "constant",
    ) -> PSD:
        """
        Return the power spectral density of the record (Welch).

        Parameters
        ----------
        duration : float
            Duration of the windows, in seconds: it sets the frequency
            step ``1 / duration``.
        overlap : float, optional
            Fractional overlap between consecutive windows, in
            ``[0, 1)``; None or 0 for no overlap. Default is 0.5.
            Passed by name.
        window : str, tuple or array-like, optional
            Taper (see :func:`shakelab.signals.windowing.taper`).
            Default is a Hann window. Passed by name.
        detrend : {"constant", "linear", None}, optional
            Trend removed from each window before the taper. Default is
            the mean. Passed by name.

        Returns
        -------
        PSD
            One-sided density in the units of the record squared per
            Hz, with the effective number of windows and the confidence
            intervals.

        Notes
        -----
        The estimate is implemented by
        :meth:`shakelab.signals.psd.PSD.from_record` (``split``,
        tapered windows, spectra and their mean power).
        """
        # The PSD sits above Record in the import hierarchy.
        from shakelab.signals.psd import PSD

        return PSD.from_record(
            self, duration, overlap=overlap, window=window,
            detrend=detrend,
        )

    def spectrogram(self, method: str = "wft", **options: Any) -> Spectrogram:
        """
        Return the time-frequency representation of the record.

        Parameters
        ----------
        method : {"wft", "cwt", "st"}, optional
            Windowed Fourier transform (default), Morlet wavelet
            transform or Stockwell transform.
        **options
            Options of the method (see
            :meth:`shakelab.signals.spectrogram.Spectrogram.from_record`).

        Returns
        -------
        Spectrogram
            Spectrogram with a copy of the record header.
        """
        # Spectrogram sits above Record in the import hierarchy: the
        # computation is delegated with a local import.
        from shakelab.signals.spectrogram import Spectrogram

        return Spectrogram.from_record(self, method, **options)

    @classmethod
    def from_spectrum(cls, spectrum: Spectrum) -> Record:
        """
        Return the record of a spectrum (the inverse transform).

        Parameters
        ----------
        spectrum : Spectrum
            Spectrum with a sampling interval.

        Returns
        -------
        Record
            New record with ``spectrum.nsamp`` samples and a copy of the
            header of the spectrum.

        Raises
        ------
        TypeError
            If ``spectrum`` is not a Spectrum.
        ValueError
            If the spectrum has no sampling interval.

        Notes
        -----
        The same as :meth:`shakelab.signals.spectrum.Spectrum.to_record`;
        :meth:`to_spectrum` is the inverse.
        """
        # Spectrum sits above Record in the import hierarchy.
        from shakelab.signals.spectrum import Spectrum

        if not isinstance(spectrum, Spectrum):
            raise TypeError("spectrum must be a Spectrum")

        return spectrum.to_record()

    def convolve(
        self,
        data: Any,
        mode: str = "full",
        method: str = "auto",
    ) -> None:
        """
        Convolve the waveform with another sequence.

        Parameters
        ----------
        data : Record or array-like
            Convolution kernel.
        mode : {"full", "same", "valid"}, optional
            Output-size mode accepted by :func:`scipy.signal.convolve`.
            Default is ``"full"``.
        method : {"auto", "direct", "fft"}, optional
            Convolution method. Default is ``"auto"``.

        Raises
        ------
        ValueError
            If the kernel is invalid or, when supplied as a Record, has
            an incompatible sampling interval.

        Notes
        -----
        The operation is performed in place.

        The record start time is preserved. A kernel is interpreted as a
        discrete filter whose first coefficient has zero lag. Its own
        start time, when supplied as a Record, is therefore ignored.
        """
        mode = str(mode).lower()
        method = str(method).lower()

        self._validate_signal_mode(mode)
        self._validate_signal_method(method)

        if self.nsamp == 0:
            return

        if isinstance(data, Record):
            if (
                self.delta is not None
                and data.delta is not None
                and not np.isclose(
                    self.delta,
                    data.delta,
                    rtol=1e-9,
                    atol=0.0,
                )
            ):
                raise ValueError(
                    "records have incompatible sampling intervals"
                )

        kernel = self._as_waveform_data(
            data,
            name="convolution kernel",
        )

        self.data = signal.convolve(
            self.data,
            kernel,
            mode=mode,
            method=method,
        )

    def deconvolve(
        self,
        data: Any,
        *,
        waterlevel: float = 60.0,
        method: str = "water",
    ) -> None:
        """
        Deconvolve a discrete kernel from the waveform.

        It is the inverse of :meth:`convolve` with ``mode="full"``: the
        waveform is taken as the full convolution of a signal with the
        kernel, and is replaced by an estimate of that signal, of
        ``nsamp - len(kernel) + 1`` samples.

        Parameters
        ----------
        data : Record or array-like
            Convolution kernel.
        waterlevel : float, optional
            Water level in dB below the maximum amplitude of the kernel
            spectrum. Default is 60.
        method : {"water", "sharp", "smooth"}, optional
            Regularization of the inverse of the kernel spectrum (see
            :func:`shakelab.signals.fourier.inverse_spectrum`). Default
            is ``"water"``.

        Raises
        ------
        TypeError
            If the kernel cannot be converted to a numeric array or the
            water level is not a real number.
        ValueError
            If the kernel is invalid, longer than the waveform, only
            zeros, or has an incompatible sampling interval, if the
            water level is not finite, or if the method is unknown.

        Notes
        -----
        The operation is performed in place, in the frequency domain:
        the spectrum of the waveform is multiplied by the regularized
        inverse of the spectrum of the kernel, both on an efficient
        length of at least ``nsamp`` samples (see
        :func:`shakelab.signals.fourier.fast_length`), on which the
        full convolution does not wrap around. Where the kernel
        spectrum is above the water level the result is the exact
        inverse; below it, the amplification is limited, so noise and
        spectral zeros of the kernel do not make the result diverge, as
        an exact polynomial division does, but the components that the
        kernel removes (e.g. at the zeros of a moving average) are not
        recovered. The start time is preserved
        (the first coefficient of the kernel has zero lag, as in
        :meth:`convolve`). All options are passed by name.
        """
        if (
            not isinstance(waterlevel, Real)
            or isinstance(waterlevel, (bool, np.bool_))
        ):
            raise TypeError("waterlevel must be a real number")

        if not np.isfinite(waterlevel):
            raise ValueError("waterlevel must be finite")

        if method not in ("water", "sharp", "smooth"):
            raise ValueError(
                "method must be 'water', 'sharp' or 'smooth'"
            )

        if self.nsamp == 0:
            return

        if isinstance(data, Record):
            if (
                self.delta is not None
                and data.delta is not None
                and not np.isclose(
                    self.delta,
                    data.delta,
                    rtol=1e-9,
                    atol=0.0,
                )
            ):
                raise ValueError(
                    "records have incompatible sampling intervals"
                )

        kernel = self._as_waveform_data(
            data,
            name="deconvolution kernel",
        )

        if kernel.dtype == bool or not np.issubdtype(
            kernel.dtype, np.number
        ):
            raise TypeError("deconvolution kernel must be numeric")

        if kernel.size > self.nsamp:
            raise ValueError(
                "deconvolution kernel cannot be longer than the "
                "waveform"
            )

        if np.all(kernel == 0):
            raise ValueError(
                "deconvolution kernel cannot contain only zeros"
            )

        nsamp = self.nsamp
        length = fourier.fast_length(nsamp)

        if np.iscomplexobj(self.data) or np.iscomplexobj(kernel):
            forward, backward = np.fft.fft, np.fft.ifft
        else:
            forward, backward = np.fft.rfft, np.fft.irfft

        inverse = fourier.inverse_spectrum(
            forward(kernel, length),
            waterlevel=float(waterlevel),
            method=method,
        )
        result = backward(
            forward(self.data, length) * inverse,
            length,
        )

        self.data = result[:nsamp - kernel.size + 1]

    def correlate(
        self,
        record: Any,
        mode: str = "full",
        method: str = "auto",
    ) -> tuple[np.ndarray, np.ndarray]:
        """
        Cross-correlate the waveform with another one.

        The record is not changed: the correlation is a function of the
        lag, not a waveform in time, and is returned with its lags.

        Parameters
        ----------
        record : Record or array-like
            Reference waveform, sampled as this record.
        mode : {"full", "same", "valid"}, optional
            Lags returned, as in :func:`scipy.signal.correlate`: every
            lag with some overlap (``"full"``, default), as many as the
            samples of this record, centred (``"same"``), or only those
            with complete overlap (``"valid"``).
        method : {"auto", "direct", "fft"}, optional
            Correlation method. Default is ``"auto"``.

        Returns
        -------
        lag : numpy.ndarray
            Lags in seconds. A positive lag means that this record is
            delayed with respect to the reference: the peak of the
            correlation is at the delay. When both have a start time,
            the difference of the start times is included, so the lag
            is between the absolute times of the two signals.
        value : numpy.ndarray
            Correlation (not normalized) at each lag.

        Raises
        ------
        ValueError
            If the record has no sampling interval, the reference is
            invalid or has an incompatible sampling interval.

        Examples
        --------
        >>> lag, value = x.correlate(reference)
        >>> delay = lag[np.argmax(value)]
        """
        mode = str(mode).lower()
        method = str(method).lower()

        self._validate_signal_mode(mode)
        self._validate_signal_method(method)

        if self.delta is None:
            raise ValueError(
                "sampling interval is required for a correlation"
            )

        offset = 0.0

        if isinstance(record, Record):
            if (
                record.delta is not None
                and not np.isclose(
                    self.delta,
                    record.delta,
                    rtol=1e-9,
                    atol=0.0,
                )
            ):
                raise ValueError(
                    "records have incompatible sampling intervals"
                )

            if self.time is not None and record.time is not None:
                offset = self._time_difference(self.time, record.time)

        reference = self._as_waveform_data(
            record,
            name="correlation reference",
        )

        if self.nsamp == 0:
            return np.zeros(0), np.zeros(0, dtype=self.data.dtype)

        value = signal.correlate(
            self.data,
            reference,
            mode=mode,
            method=method,
        )
        lag = signal.correlation_lags(
            self.nsamp, reference.size, mode=mode
        ) * self.delta + offset

        return lag, value

    def convolve_response(
        self, resp: Any = None, stages: Any = None
    ) -> None:
        """
        Apply an instrument response to the waveform.

        Parameters
        ----------
        resp : StageResponse, StageSet, ChannelEpoch or MetadataCollection
            Response object or response container. The applicable
            response is selected by source identifier and start time
            (see :func:`shakelab.signals.metadata.select_response`).
            Default: the response of the channel metadata
            (:attr:`response`).
        stages : str or sequence of str, optional
            Stage types to include, e.g. ``("gain", "paz")``; None
            (default) for the complete response.

        Raises
        ------
        ValueError
            If no response is available, or if the units of the data
            and the input units of the response are both declared and
            differ.

        Notes
        -----
        The operation is performed in place, in the frequency domain
        (see :meth:`shakelab.signals.spectrum.Spectrum.convolve_response`).
        The units become the output units of the response, if declared.
        """
        spectrum = self.to_spectrum()
        spectrum.convolve_response(resp, stages=stages)
        self._replace_from_record(spectrum.to_record())

    def deconvolve_response(
        self,
        resp: Any = None,
        waterlevel: float = 60.0,
        method: str = "water",
        stages: Any = None,
        prefilter: Optional[tuple] = None,
        padding: bool = False,
    ) -> None:
        """
        Remove an instrument response from the waveform.

        Parameters
        ----------
        resp : StageResponse, StageSet, ChannelEpoch or MetadataCollection
            Response object or response container. The applicable
            response is selected by source identifier and start time
            (see :func:`shakelab.signals.metadata.select_response`).
            Default: the response of the channel metadata
            (:attr:`response`).
        waterlevel : float, optional
            Water level in dB below the maximum of the response
            amplitude.
        method : {"water", "sharp", "smooth"}, optional
            Regularization of the inverse (see
            :func:`shakelab.signals.fourier.inverse_spectrum`).
        stages : str or sequence of str, optional
            Stage types to include, e.g. ``("gain", "paz")``; None
            (default) for the complete response.
        prefilter : tuple of float, optional
            Corner frequencies ``(f1, f2, f3, f4)`` in Hz of a band-pass
            window applied with the inverse response (see
            :func:`shakelab.signals.fourier.cosine_taper`). Default: no
            window.
        padding : bool, optional
            If True, the transform is computed on the record followed
            by at least as many zeros (to an efficient length, see
            :func:`shakelab.signals.fourier.fast_length`), so that the
            correction of one end does not wrap around onto the other;
            the record keeps its length. Use it only on detrended and
            tapered records: an offset or a trend ending against the
            zeros becomes a step, which the correction turns into large
            transients. Default is False.

        Raises
        ------
        TypeError
            If ``padding`` is not a boolean or ``prefilter`` is not a
            sequence of four real numbers.
        ValueError
            If no response is available, if the units of the data and
            the output units of the response are both declared and
            differ (e.g. data already corrected), or if the prefilter
            corners are invalid.

        Notes
        -----
        The operation is performed in place, in the frequency domain
        (see
        :meth:`shakelab.signals.spectrum.Spectrum.deconvolve_response`).
        The units become the input units of the response, if declared.
        The record should be detrended and tapered beforehand (see
        :meth:`detrend` and :meth:`taper`).
        """
        if not isinstance(padding, (bool, np.bool_)):
            raise TypeError("padding must be a boolean")

        # Spectrum sits above Record in the import hierarchy.
        from shakelab.signals.spectrum import Spectrum

        if self.delta is None:
            raise ValueError(
                "sampling interval is required to correct the response"
            )

        nsamp = self.nsamp
        length = fourier.fast_length(2 * nsamp) if padding else nsamp

        spectrum = Spectrum.from_samples(self.data, self.delta, length)
        spectrum.head = self.head.copy()
        spectrum.deconvolve_response(
            resp,
            waterlevel=waterlevel,
            method=method,
            stages=stages,
            prefilter=prefilter,
        )

        record = spectrum.to_record()
        record.data = record.data[:nsamp]
        self._replace_from_record(record)

    def remove_sensitivity(self, resp: Any = None) -> None:
        """
        Divide the waveform by the overall sensitivity, in place.

        Parameters
        ----------
        resp : StageGain, StageSet, ChannelEpoch or MetadataCollection
            Response object or response container (see
            :func:`shakelab.signals.metadata.select_sensitivity`).
            Default: the response of the channel metadata.

        Raises
        ------
        ValueError
            If no sensitivity is available, or if the units of the data
            and the output units of the sensitivity are both declared
            and differ (e.g. data already corrected).

        Notes
        -----
        A quick correction for instruments with a flat response in the
        band of interest; no frequency-domain processing is involved.
        The units become the input units of the sensitivity, if
        declared.
        """
        sens = metadata.select_sensitivity(
            self.head.meta if resp is None else resp,
            sid=self.sid,
            time=self.time,
        )
        _check_units(self.head.units, sens.output_units)
        self.data = self.data / sens.value
        if sens.input_units:
            self.head.units = sens.input_units


class Stream:
    """
    Collection of waveform records belonging to one source.

    A Stream groups one or more :class:`Record` objects sharing the same
    source identifier. Records may be contiguous, separated by gaps, or
    partially overlapping.

    Parameters
    ----------
    sid : str, optional
        Source identifier associated with the stream.

    Notes
    -----
    Records are stored in insertion order. Methods that require temporal
    ordering either sort explicitly or validate the current order.

    A Stream does not require all records to have an event identifier,
    but non-``None`` event identifiers should be unique when records are
    accessed by ``eid``.
    """

    def __init__(self, sid: Optional[str] = None) -> None:
        self.sid = sid
        self.record = self._new_record_container()

    def _new_record_container(self, records=None):
        """
        Create a new record container.

        Parameters
        ----------
        records : iterable of Record, optional
            Initial records.

        Returns
        -------
        list
            Container initialized with the provided records.
        """
        if records is None:
            records = []

        return list(records)

    def _replace_records(self, records):
        """
        Replace the current record container.

        Parameters
        ----------
        records : iterable of Record
            New records.
        """
        self.record = self._new_record_container(records)

    def __len__(self) -> int:
        """
        Return the number of records.
        """
        return len(self.record)

    def __iter__(self) -> Iterator[Record]:
        """
        Iterate over the records in insertion order.
        """
        return iter(self.record)

    def __contains__(self, item: Any) -> bool:
        """
        Tell whether a record is in the stream.

        A string is an event identifier (``"ev01" in stream``), as in
        indexing; any other object must be one of the stored records.
        """
        if isinstance(item, str):
            return item in self.eid
        return any(record is item for record in self.record)

    def __getitem__(self, key: Any) -> Any:
        """
        Return one record, or a stream of records.

        Parameters
        ----------
        key : int, slice or str
            An integer selects a record by position and a string by
            event identifier. A slice returns a new :class:`Stream`
            (also for a circular stream) with the same source
            identifier and the selected records.

        Returns
        -------
        Record or Stream
            Selected record, or stream of the selected records.

        Raises
        ------
        TypeError
            If the key type is unsupported.
        KeyError
            If a requested event identifier is not found or is
            ambiguous.

        Notes
        -----
        As for Python lists, a slice contains the stored records, not
        copies: changing them changes this stream. Use
        :meth:`Stream.copy` on the result for an independent selection.
        """
        if isinstance(key, str):
            return self.get_record(key)

        if isinstance(key, slice):
            stream = Stream(sid=self.sid)
            stream._replace_records(list(self.record)[key])
            return stream

        if isinstance(key, Integral) and not isinstance(
            key, (bool, np.bool_)
        ):
            return self.record[key]

        raise TypeError(
            "stream indices must be integers, slices, or event "
            "identifiers"
        )

    def __repr__(self) -> str:
        return f"Stream(sid={self.sid!r}, records={len(self.record)})"

    def __str__(self) -> str:
        return self.summary()

    @property
    def eid(self) -> list:
        """
        Event identifiers associated with the records.

        Returns
        -------
        list
            Event identifiers in record order. Missing identifiers are
            represented by ``None``.
        """
        return [
            record.eid
            for record in self.record
        ]

    @property
    def nsamp(self) -> int:
        """
        Total number of samples stored in the stream.

        Returns
        -------
        int
            Sum of the sample counts of all records.
        """
        return sum(
            record.nsamp
            for record in self.record
        )

    @property
    def starttime(self) -> Optional[Date]:
        """
        Earliest record start time.

        Returns
        -------
        Date or None
            Earliest available start time, or ``None`` for an empty
            stream.

        Raises
        ------
        ValueError
            If one or more records have no start time.
        """
        if not self.record:
            return None

        times = [
            record.starttime
            for record in self.record
        ]

        if any(time is None for time in times):
            raise ValueError(
                "all records must have a start time"
            )

        return min(times)

    @property
    def endtime(self) -> Optional[Date]:
        """
        Latest record end time.

        Returns
        -------
        Date or None
            Latest available end time, or ``None`` for an empty stream.

        Raises
        ------
        ValueError
            If one or more records have no valid time axis.
        """
        if not self.record:
            return None

        times = [
            record.endtime
            for record in self.record
        ]

        if any(time is None for time in times):
            raise ValueError(
                "all records must have a valid time axis"
            )

        return max(times)

    @property
    def duration(self) -> float:
        """
        Time from the first to the last sample of the stream.

        Returns
        -------
        float
            ``endtime - starttime`` in seconds, gaps included; zero
            when there are no records.
        """
        if self.starttime is None:
            return 0.0

        return float(self.endtime - self.starttime)

    @property
    def peak(self) -> Optional[float]:
        """
        Largest absolute sample of the records.

        Returns
        -------
        float or None
            Maximum of :attr:`Record.peak` over the records, or ``None``
            when there are no samples.
        """
        peaks = [
            record.peak
            for record in self.records()
            if record.peak is not None
        ]

        return max(peaks) if peaks else None

    def _record_indices(self, eid):
        """
        Return all record indices matching an event identifier.

        Parameters
        ----------
        eid : str
            Event identifier to find.

        Returns
        -------
        list of int
            Matching record indices.
        """
        return [
            index
            for index, record in enumerate(self.record)
            if record.eid == eid
        ]

    def get_record(self, eid: str) -> Record:
        """
        Return the record associated with an event identifier.

        Parameters
        ----------
        eid : str
            Event identifier.

        Returns
        -------
        Record
            Matching record.

        Raises
        ------
        TypeError
            If ``eid`` is not a string.
        KeyError
            If no record matches the identifier or if the identifier is
            associated with multiple records.
        """
        if not isinstance(eid, str):
            raise TypeError(
                "eid must be a string"
            )

        indices = self._record_indices(eid)

        if not indices:
            raise KeyError(
                f"event identifier not found: {eid}"
            )

        if len(indices) > 1:
            raise KeyError(
                f"event identifier is not unique: {eid}"
            )

        return self.record[indices[0]]

    def summary(self) -> str:
        """
        Return a description of the stream as text.

        Returns
        -------
        str
            A first line with the source identifier, the number of
            records, the time span and the number of samples, then one
            indented line per record (as :meth:`Record.summary`).
        """
        name = type(self).__name__
        max_duration = getattr(self, "max_duration", None)

        if max_duration is not None:
            name += f" (circular, {max_duration:g} s)"

        if not self.record:
            return f"{name} {self.sid}: no records"

        lines = [
            f"{name} {self.sid}: {_count(len(self), 'record')}, "
            f"{_span_text(self.record)}, "
            f"{_count(self.nsamp, 'sample')}",
        ]
        width = len(str(len(self) - 1))

        for index, record in enumerate(self.record):
            lines.append(
                f"  {index:>{width}}  {_record_line(record)}"
            )

        return "\n".join(lines)

    def info(self) -> None:
        """
        Print the description of the stream (see :meth:`summary`).
        """
        print(self.summary())

    def copy(self) -> Stream:
        """
        Return an independent copy of the stream.

        Returns
        -------
        Stream
            Stream containing independent copies of all records.
        """
        stream = self.__class__(
            sid=deepcopy(self.sid),
        )

        stream._replace_records(
            record.copy()
            for record in self.record
        )

        return stream

    def records(self) -> list[Record]:
        """
        Return the records of the stream.

        Returns
        -------
        list of Record
            Stored records (not copies), in stream order.
        """
        return list(self.record)

    def append(
        self,
        record: Record,
        enforce: bool = False,
        fillvalue: float = 0.0,
        merge_tolerance: Optional[float] = None,
    ) -> None:
        """
        Append a record to the stream.

        Parameters
        ----------
        record : Record
            Record to append.
        enforce : bool, optional
            If ``False``, merge the record with the last stream record
            only when they are directly contiguous. If ``True``, allow
            integer-sample gaps and overlaps to be resolved by
            :meth:`Record.append`. Default is ``False``.
        fillvalue : scalar, optional
            Value used to fill gaps when ``enforce=True``.
        merge_tolerance : float, optional
            Maximum distance from an integer sample offset, expressed as
            a fraction of one sampling interval. Default is
            :data:`MERGE_TOLERANCE`.

        Raises
        ------
        TypeError
            If ``record`` is not a Record or ``enforce`` is not a
            boolean.
        ValueError
            If the record source identifier is incompatible with the
            stream or if record merging fails.

        Notes
        -----
        The stream stores a copy of the record, so the record passed
        by the caller is never modified, neither when it is stored nor
        when later records are merged with it.

        Records are preserved in insertion order. The new record is
        merged only with the final record currently stored in the
        stream, and only if their channel metadata are compatible (see
        :meth:`Record.append`); records of different epochs remain
        separate. To guarantee meaningful temporal merging, the stream
        should be sorted before appending out-of-order data.

        A record whose samples are already stored (in one stored
        record, at the same times, with the same values, sampling and
        event identifier) is not added again: appending the same data
        twice leaves the stream unchanged.
        """
        if not isinstance(record, Record):
            raise TypeError(
                "record must be a Record instance"
            )

        if not isinstance(enforce, bool):
            raise TypeError(
                "enforce must be a boolean"
            )

        if self.sid is None:
            self.sid = record.sid

        if (
            self.sid is not None
            and record.sid is not None
            and self.sid != record.sid
        ):
            raise ValueError(
                "record source identifier does not match the stream"
            )

        if self._is_stored(record):
            return

        record = record.copy()

        if record.sid is None:
            record.sid = self.sid

        if not self.record or not _compatible_meta(
            self.record[-1].head.meta, record.head.meta
        ):
            self.record.append(record)
            return

        merged = self.record[-1]._join(
            record, enforce, fillvalue, merge_tolerance
        )

        if not merged:
            self.record.append(record)

    def _is_stored(self, record: Record) -> bool:
        """
        Tell whether the samples of a record are already stored.
        """
        if record.nsamp == 0 or record.time is None or record.delta is None:
            return False

        for stored in self.record:
            if (
                stored.time is None
                or stored.delta is None
                or stored.eid != record.eid
                or not np.isclose(
                    stored.delta, record.delta, rtol=1e-9, atol=0.0
                )
            ):
                continue

            offset = (
                Record._time_difference(record.time, stored.time)
                / stored.delta
            )
            index = int(round(offset))

            if (
                abs(offset - index) > SNAP_TOLERANCE
                or index < 0
                or index + record.nsamp > stored.nsamp
            ):
                continue

            if np.array_equal(
                stored.data[index:index + record.nsamp], record.data
            ) and _compatible_meta(stored.head.meta, record.head.meta):
                return True

        return False

    def remove(self, key: Any) -> Record:
        """
        Remove a record from the stream.

        Parameters
        ----------
        key : int or str
            Integer index or event identifier.

        Returns
        -------
        Record
            Removed record.

        Raises
        ------
        TypeError
            If the key type is unsupported.
        IndexError
            If the integer index is out of range.
        KeyError
            If the event identifier is not found or is ambiguous.
        """
        if isinstance(key, str):
            indices = self._record_indices(key)

            if not indices:
                raise KeyError(
                    f"event identifier not found: {key}"
                )

            if len(indices) > 1:
                raise KeyError(
                    f"event identifier is not unique: {key}"
                )

            key = indices[0]

        elif isinstance(key, (bool, np.bool_)) or not isinstance(
            key, Integral
        ):
            raise TypeError(
                "record key must be an integer or an event identifier"
            )

        records = list(self.record)
        removed = records.pop(key)
        self._replace_records(records)

        return removed

    def sort(self, reverse: bool = False) -> None:
        """
        Sort records by start time.

        Parameters
        ----------
        reverse : bool, optional
            If ``True``, sort records from latest to earliest. Default is
            ``False``.

        Raises
        ------
        TypeError
            If ``reverse`` is not a boolean.
        ValueError
            If one or more records have no start time.

        Notes
        -----
        Sorting is performed in place.
        """
        if not isinstance(reverse, bool):
            raise TypeError(
                "reverse must be a boolean"
            )

        if any(
            record.starttime is None
            for record in self.record
        ):
            raise ValueError(
                "all records must have a start time"
            )

        records = sorted(
            self.record,
            key=lambda record: record.starttime,
            reverse=reverse,
        )

        self._replace_records(records)

    def _absolute_window(self, starttime, endtime, duration):
        """
        Convert a window to absolute dates (or None).

        Numerical bounds are seconds from the start of the stream (its
        earliest record); ``duration`` counts from ``starttime``, or
        from the start of the stream.
        """
        _check_bound_kinds(starttime, endtime, duration)
        duration = _window_duration(duration)

        start = self._absolute_time(starttime, "starttime")
        end = self._absolute_time(endtime, "endtime")

        if duration is not None:
            if start is None:
                start = self._absolute_time(0.0, "starttime")
            end = start + duration

        if start is not None and end is not None and end < start:
            raise ValueError("endtime precedes starttime")

        return start, end

    def _absolute_time(self, value, name):
        """
        Convert a window bound to an absolute Date.

        Numerical values are seconds from the start of the stream;
        ``None`` is returned unchanged.
        """
        if value is None or isinstance(value, Date):
            return value

        if isinstance(value, str):
            return Date(value)

        if _is_seconds(value):
            value = float(value)

            if not np.isfinite(value):
                raise ValueError(f"{name} must be finite")

            if self.starttime is None:
                raise ValueError(
                    "relative times require a stream with records"
                )

            return self.starttime + value

        raise TypeError(
            f"{name} must be a Date, string, or relative time in "
            "seconds"
        )

    def _window_records(self, start, end, snap_tolerance):
        """
        Independent copies of the parts of the records in a window.

        ``start`` and ``end`` are absolute dates (or None); records
        without samples in the window are skipped.
        """
        snap_tolerance = _snap_tolerance(snap_tolerance)
        selected = []

        for record in self.record:
            if record._sample_window(start, end, snap_tolerance) is None:
                continue

            selected.append(
                record.extract(start, end, snap_tolerance=snap_tolerance)
            )

        return selected

    @staticmethod
    def _merged_record(records, enforce, fillvalue, merge_tolerance):
        """
        Join records into one, in place on the first of them.

        Raises ``ValueError`` when there are no records or two of them
        cannot be joined under the requested policy.
        """
        if not isinstance(enforce, bool):
            raise TypeError(
                "enforce must be a boolean"
            )

        if not records:
            raise ValueError(
                "no sample of the stream falls within the requested "
                "time window"
            )

        output = records[0]

        for record in records[1:]:
            merged = output._join(
                record, enforce, fillvalue, merge_tolerance
            )

            if not merged:
                raise ValueError(
                    "selected records are not contiguous; use "
                    "enforce=True or merge=False"
                )

        return output

    def cut(
        self,
        starttime: Any = None,
        endtime: Any = None,
        *,
        duration: Optional[Real] = None,
        snap_tolerance: float = SNAP_TOLERANCE,
    ) -> None:
        """
        Cut every record, in place, to a time window.

        Parameters
        ----------
        starttime : Date, str or float, optional
            Start of the window. Numerical values are seconds from the
            start of the stream (its earliest record).
        endtime : Date, str or float, optional
            End of the window, included. Numerical values are seconds
            from the start of the stream.
        duration : float, optional
            Length of the window in seconds, after ``starttime`` (or
            after the start of the stream), instead of ``endtime``.
        snap_tolerance : float, optional
            Times closer than this to a sample, as a fraction of one
            sampling interval, coincide with it. Default is
            :data:`SNAP_TOLERANCE`.

        Raises
        ------
        TypeError
            If a bound is of an unsupported type, or one bound is a time
            and the other a number of seconds.
        ValueError
            If the window is reversed, or both ``endtime`` and
            ``duration`` are given.

        Notes
        -----
        Records without samples in the window are removed, so the
        stream may become empty. See :meth:`Record.cut` for the window.
        """
        start, end = self._absolute_window(starttime, endtime, duration)
        snap_tolerance = _snap_tolerance(snap_tolerance)
        kept = []

        for record in self.record:
            if record._sample_window(start, end, snap_tolerance) is None:
                continue

            record.cut(start, end, snap_tolerance=snap_tolerance)
            kept.append(record)

        self._replace_records(kept)

    def extract(
        self,
        starttime: Any = None,
        endtime: Any = None,
        *,
        duration: Optional[Real] = None,
        merge: bool = False,
        enforce: bool = False,
        fillvalue: float = 0.0,
        snap_tolerance: float = SNAP_TOLERANCE,
        merge_tolerance: Optional[float] = None,
    ) -> Any:
        """
        Extract the samples of the records within a time window.

        Parameters
        ----------
        starttime : Date, str or float, optional
            Start of the requested time window. Numerical values are
            seconds from the start of the stream (its earliest record).
        endtime : Date, str or float, optional
            End of the requested time window, included. Numerical
            values are seconds from the start of the stream.
        duration : float, optional
            Length of the window in seconds, after ``starttime`` (or
            after the start of the stream), instead of ``endtime``.
        merge : bool, optional
            If ``False``, return a new Stream containing all extracted
            record segments. If ``True``, merge the selected segments
            into one Record. Default is ``False``.
        enforce : bool, optional
            When ``merge=True``, allow integer-sample gaps and overlaps
            to be resolved by :meth:`Record.append`. Default is
            ``False``.
        fillvalue : scalar, optional
            Value used to fill gaps when ``merge=True`` and
            ``enforce=True``.
        snap_tolerance : float, optional
            Times closer than this to a sample, as a fraction of one
            sampling interval, coincide with it. Default is
            :data:`SNAP_TOLERANCE`.
        merge_tolerance : float, optional
            Tolerance for joining the extracted segments when
            ``merge=True``. Default is :data:`MERGE_TOLERANCE`.

        Returns
        -------
        Stream or Record
            A new Stream of independent segments (empty when no record
            has samples in the window); with ``merge=True``, one
            Record.

        Raises
        ------
        TypeError
            If ``merge`` or ``enforce`` is not a boolean, a bound is of
            an unsupported type, or one bound is a time and the other a
            number of seconds.
        ValueError
            If the window is reversed, both ``endtime`` and ``duration``
            are given, or, with ``merge=True``, no record has samples in
            the window or the segments cannot be joined under the
            requested policy.

        Notes
        -----
        Records without samples in the window are skipped. A record of
        one event is extracted with ``stream[eid].extract(...)``; the
        records of some events with :meth:`select`.
        """
        if not isinstance(merge, bool):
            raise TypeError(
                "merge must be a boolean"
            )

        if not isinstance(enforce, bool):
            raise TypeError(
                "enforce must be a boolean"
            )

        start, end = self._absolute_window(starttime, endtime, duration)
        selected = self._window_records(start, end, snap_tolerance)

        if merge:
            return self._merged_record(
                selected, enforce, fillvalue, merge_tolerance
            )

        stream = Stream(sid=deepcopy(self.sid))
        stream._replace_records(selected)

        return stream

    def to_spectrum(self) -> SpectrumCollection:
        """
        Return the spectra of the records.

        Returns
        -------
        SpectrumCollection
            New collection with the spectrum of every record (see
            :meth:`Record.to_spectrum`), in the order of the records: a
            stream with gaps gives one spectrum per segment.
        """
        # Spectrum sits above Record in the import hierarchy.
        from shakelab.signals.spectrum import SpectrumCollection

        return SpectrumCollection._from_spectra(
            record.to_spectrum() for record in self.record
        )

    def psd(
        self,
        duration: Real,
        *,
        overlap: Optional[Real] = 0.5,
        window: Any = "hann",
        detrend: Optional[str] = "constant",
    ) -> PSD:
        """
        Return the power spectral density of the channel (Welch).

        The windows of every record (the segments between gaps) are
        averaged in one estimate; the options are those of
        :meth:`Record.psd`.

        Returns
        -------
        PSD
            Estimate of :meth:`shakelab.signals.psd.PSD.from_stream`.
        """
        # The PSD sits above Record in the import hierarchy.
        from shakelab.signals.psd import PSD

        return PSD.from_stream(
            self, duration, overlap=overlap, window=window,
            detrend=detrend,
        )

    def split(
        self,
        duration: Real,
        *,
        overlap: Optional[Real] = None,
    ) -> Stream:
        """
        Return the windows of every record (see :meth:`Record.split`).

        Returns
        -------
        Stream
            New stream with the windows of the records, in the order of
            the records.
        """
        stream = Stream(self.sid)
        stream._replace_records(
            window
            for record in self.record
            for window in record.split(duration, overlap=overlap)
        )

        return stream

    def select(
        self,
        sid: Any = None,
        starttime: Any = None,
        endtime: Any = None,
        *,
        eid: Any = None,
        duration: Optional[Real] = None,
    ) -> Stream:
        """
        Return the records of some events, within a time window.

        Parameters
        ----------
        sid : str or sequence of str, optional
            Source identifier pattern, or list of patterns (see
            :meth:`StreamCollection.select`). Default: no selection by
            channel.
        starttime : Date or str, optional
            Start of the time window. Default: no lower bound.
        endtime : Date or str, optional
            End of the time window, included. Default: no upper bound.
        eid : str or sequence of str, optional
            Event identifier, or list of them, with the wildcards ``*``
            (any text) and ``?`` (one character). Records without event
            identifier match no pattern. Default: all records.
        duration : float, optional
            Length of the window in seconds after ``starttime``, instead
            of ``endtime``.

        Returns
        -------
        Stream
            New stream (a standard Stream also for a circular stream)
            with copies of the selected records, cut to the window.

        Raises
        ------
        TypeError
            If a pattern is not a string, or a window bound is not a
            Date or a string.
        ValueError
            If a pattern or the window is invalid.

        Examples
        --------
        >>> stream.select(eid="2012-*")
        >>> stream.select(eid=["ev01", "ev03"],
        ...               starttime="2012-05-20T02:03:00", duration=60)
        """
        patterns = None if sid is None else _sid_patterns(sid, "sid")
        events = _eid_patterns(eid)
        start, end = _time_bounds(starttime, endtime, duration)

        stream = Stream(sid=deepcopy(self.sid))
        stream._replace_records(
            _select_records(
                self.record, patterns, start, end, copy=True,
                events=events,
            )
        )

        return stream

    # -- processing applied to every record -----------------------------

    def remove_mean(self) -> None:
        """
        Remove the mean from every record (see :meth:`Record.remove_mean`).
        """
        for record in self.record:
            record.remove_mean()

    def detrend(self, kind: str = "linear") -> None:
        """
        Remove a trend from every record (see :meth:`Record.detrend`).
        """
        for record in self.record:
            record.detrend(kind=kind)

    def filter(
        self,
        *,
        highpass: Optional[float] = None,
        lowpass: Optional[float] = None,
        order: int = 4,
        causal: bool = False,
    ) -> None:
        """
        Filter every record (see :meth:`Record.filter`).
        """
        for record in self.record:
            record.filter(
                highpass=highpass,
                lowpass=lowpass,
                order=order,
                causal=causal,
            )

    def resample(
        self,
        new_delta: Real,
        method: str = "interp",
        antialias: bool = True,
    ) -> None:
        """
        Resample every record (see :meth:`Record.resample`).
        """
        for record in self.record:
            record.resample(
                new_delta,
                method=method,
                antialias=antialias,
            )

    def taper(self, time: Any = 0.1) -> None:
        """
        Taper every record (see :meth:`Record.taper`).
        """
        for record in self.record:
            record.taper(time=time)

    def shift(self, time: float, padding: bool = True) -> None:
        """
        Shift the samples of every record (see :meth:`Record.shift`).
        """
        for record in self.record:
            record.shift(time, padding=padding)

    def integrate(self, method: str = "fft") -> None:
        """
        Integrate every record (see :meth:`Record.integrate`).
        """
        for record in self.record:
            record.integrate(method=method)

    def differentiate(self, method: str = "fft") -> None:
        """
        Differentiate every record (see :meth:`Record.differentiate`).
        """
        for record in self.record:
            record.differentiate(method=method)

    def zero_padding(self, time: Optional[float] = None) -> None:
        """
        Pad every record with zeros (see :meth:`Record.zero_padding`).
        """
        for record in self.record:
            record.zero_padding(time)

    def convolve(
        self,
        data: Any,
        mode: str = "full",
        method: str = "auto",
    ) -> None:
        """
        Convolve every record (see :meth:`Record.convolve`).
        """
        for record in self.record:
            record.convolve(data, mode=mode, method=method)

    def deconvolve(
        self,
        data: Any,
        *,
        waterlevel: float = 60.0,
        method: str = "water",
    ) -> None:
        """
        Deconvolve every record (see :meth:`Record.deconvolve`).
        """
        for record in self.record:
            record.deconvolve(
                data, waterlevel=waterlevel, method=method
            )

    def convolve_response(
        self, resp: Any = None, stages: Any = None
    ) -> None:
        """
        Apply an instrumental response to all records.

        Parameters
        ----------
        resp : StageResponse, StageSet, ChannelEpoch or MetadataCollection
            Response object or response container. Default: the
            response of the channel metadata of each record.
        stages : str or sequence of str, optional
            See :meth:`Record.convolve_response`.

        Notes
        -----
        The operation is performed in place. Response selection is
        delegated to :meth:`Record.convolve_response`.
        """
        for record in self.record:
            record.convolve_response(resp, stages=stages)

    def deconvolve_response(
        self,
        resp: Any = None,
        waterlevel: float = 60.0,
        method: str = "water",
        stages: Any = None,
        prefilter: Optional[tuple] = None,
        padding: bool = False,
    ) -> None:
        """
        Remove an instrumental response from all records.

        Parameters
        ----------
        resp : StageResponse, StageSet, ChannelEpoch or MetadataCollection
            Response object or response container. Default: the
            response of the channel metadata of each record.
        waterlevel : float, optional
            See :meth:`Record.deconvolve_response`.
        method : {"water", "sharp", "smooth"}, optional
            See :meth:`Record.deconvolve_response`.
        stages : str or sequence of str, optional
            See :meth:`Record.deconvolve_response`.
        prefilter : tuple of float, optional
            See :meth:`Record.deconvolve_response`.
        padding : bool, optional
            See :meth:`Record.deconvolve_response`.

        Notes
        -----
        The operation is performed in place. Response selection is
        delegated to :meth:`Record.deconvolve_response`.
        """
        for record in self.record:
            record.deconvolve_response(
                resp,
                waterlevel=waterlevel,
                method=method,
                stages=stages,
                prefilter=prefilter,
                padding=padding,
            )

    def remove_sensitivity(self, resp: Any = None) -> None:
        """
        Divide all records by the overall sensitivity, in place.

        See :meth:`Record.remove_sensitivity`.
        """
        for record in self.record:
            record.remove_sensitivity(resp)

    def overlaps(self, starttime: Any = None, endtime: Any = None) -> bool:
        """
        Check whether a time window intersects a record of the stream.

        Parameters
        ----------
        starttime, endtime : Date, str or float, optional
            Bounds of the window; numbers are seconds from the start of
            the stream, as in :meth:`extract`.

        Returns
        -------
        bool
            ``True`` if the window intersects at least one record.
        """
        start, end = self._absolute_window(starttime, endtime, None)

        return any(record.overlaps(start, end) for record in self.record)

    # -- arithmetic -------------------------------------------------

    def _mapped(self, operation: Any) -> Stream:
        """
        Return a new Stream with ``operation`` applied to each record.
        """
        stream = Stream(self.sid)
        stream._replace_records(
            operation(record) for record in self.record
        )

        return stream

    def _arithmetic(self, value: Any, operation: Any, response: bool):
        """
        Apply a record operator with a number (or a response) operand.
        """
        if Record._is_numeric_scalar(value) or (
            response and isinstance(value, _response_types())
        ):
            return self._mapped(lambda record: operation(record, value))

        return NotImplemented

    def __add__(self, value: Any) -> Stream:
        """
        Return a new Stream with a number added to every sample.
        """
        return self._arithmetic(value, lambda r, v: r + v, False)

    def __radd__(self, value: Any) -> Stream:
        """
        Return a number plus every sample.
        """
        return self._arithmetic(value, lambda r, v: v + r, False)

    def __sub__(self, value: Any) -> Stream:
        """
        Return a new Stream with a number subtracted from every sample.
        """
        return self._arithmetic(value, lambda r, v: r - v, False)

    def __rsub__(self, value: Any) -> Stream:
        """
        Return a number minus every sample.
        """
        return self._arithmetic(value, lambda r, v: v - r, False)

    def __mul__(self, value: Any) -> Stream:
        """
        Return a new Stream scaled by a number or convolved with a
        response (see :meth:`Record.__mul__`).
        """
        return self._arithmetic(value, lambda r, v: r * v, True)

    def __rmul__(self, value: Any) -> Stream:
        """
        Return a number or a response times the stream.
        """
        return self.__mul__(value)

    def __truediv__(self, value: Any) -> Stream:
        """
        Return a new Stream divided by a number or deconvolved by a
        response (see :meth:`Record.__truediv__`).
        """
        return self._arithmetic(value, lambda r, v: r / v, True)

    def write(
        self,
        target: Any,
        *,
        format: Optional[str] = None,
        owrite: bool = False,
        **options: Any,
    ) -> None:
        """
        Write the stream to one or more files.

        Parameters
        ----------
        target : str or path-like
            Output file, directory (with ``format``), or file name
            template (see :meth:`StreamCollection.write`).
        format : str, optional
            Waveform format; inferred from ``target`` if omitted.
        owrite : bool, optional
            If True, overwrite existing files. Default is False.
        **options
            Options of the format writer.

        Notes
        -----
        Writing is delegated to :func:`shakelab.signals.io.writer`.

        Examples
        --------
        >>> stream.write("IV.MODE..HNZ.mseed")
        """
        # Local import: io sits above this module.
        from shakelab.signals import io

        io.writer(self, target, format=format, owrite=owrite, **options)

    def set_metadata(self, source: Any) -> None:
        """
        Assign the channel metadata of all records.

        Parameters
        ----------
        source : ChannelEpoch or MetadataCollection
            Channel epoch, or collection from which the epoch of each
            record is selected (see :meth:`Record.set_metadata`).

        Notes
        -----
        The records of the same epoch share one copy of it. A record
        without an epoch in a collection is left unchanged; a single
        :class:`~shakelab.signals.metadata.MetadataWarning` lists the
        channels concerned.
        """
        _set_metadata_records(self.record, source)


class StreamCollection:
    """
    Collection of waveform streams.

    A StreamCollection groups :class:`Stream` objects by source
    identifier. Depending on ``max_duration``, newly created streams are
    either standard Stream objects or time-limited CircularStream
    objects.

    Parameters
    ----------
    max_duration : float, optional
        Maximum duration, in seconds, retained by each CircularStream.
        If ``None``, standard Stream objects are used.
    """

    def __init__(self, max_duration: Optional[Real] = None) -> None:
        if max_duration is not None:
            if (
                isinstance(max_duration, bool)
                or not isinstance(max_duration, Real)
            ):
                raise TypeError(
                    "max_duration must be a real number or None"
                )

            max_duration = float(max_duration)

            if not np.isfinite(max_duration):
                raise ValueError(
                    "max_duration must be finite"
                )

            if max_duration <= 0.0:
                raise ValueError(
                    "max_duration must be strictly positive"
                )

        self.max_duration = max_duration
        self.stream = []

    def __len__(self) -> int:
        """
        Return the number of streams.
        """
        return len(self.stream)

    def __iter__(self) -> Iterator[Stream]:
        """
        Iterate over streams in insertion order.
        """
        return iter(self.stream)

    def __contains__(self, item: Any) -> bool:
        """
        Tell whether a stream is in the collection.

        A string is a source identifier (``"IV.MODE..HNZ" in data``),
        as in indexing; any other object must be one of the stored
        streams.
        """
        if isinstance(item, str):
            return item in self.sid
        return any(stream is item for stream in self.stream)

    def __getitem__(self, key: Any) -> Any:
        """
        Return one stream, or a collection of streams.

        Parameters
        ----------
        key : int, slice or str
            An integer selects a stream by position and a string by
            source identifier. A slice returns a new
            :class:`StreamCollection` with the selected streams.

        Returns
        -------
        Stream or StreamCollection
            Selected stream, or collection of the selected streams.

        Raises
        ------
        TypeError
            If the key type is unsupported.
        KeyError
            If a source identifier is not found or is ambiguous.

        Notes
        -----
        As for Python lists, a slice contains the stored streams, not
        copies. Use :meth:`StreamCollection.copy` on the result for an
        independent selection.
        """
        if isinstance(key, str):
            return self.get_stream(key)

        if isinstance(key, slice):
            collection = self.__class__(max_duration=self.max_duration)
            collection.stream = self.stream[key]
            return collection

        if isinstance(key, Integral) and not isinstance(
            key, (bool, np.bool_)
        ):
            return self.stream[key]

        raise TypeError(
            "collection indices must be integers, slices, or "
            "source identifiers"
        )

    def __repr__(self) -> str:
        return f"StreamCollection(streams={len(self.stream)})"

    def __str__(self) -> str:
        return self.summary()

    @property
    def sid(self) -> list:
        """
        Source identifiers associated with the streams.

        Returns
        -------
        list
            Source identifiers in stream order.
        """
        return [
            stream.sid
            for stream in self.stream
        ]

    @property
    def nsamp(self) -> int:
        """
        Total number of samples stored in the collection.

        Returns
        -------
        int
            Sum of the sample counts of all streams.
        """
        return sum(
            stream.nsamp
            for stream in self.stream
        )

    @property
    def starttime(self) -> Optional[Date]:
        """
        Earliest start time of the streams.

        Returns
        -------
        Date or None
            Earliest start time, or ``None`` for a collection without
            records.

        Raises
        ------
        ValueError
            If one or more records have no start time.
        """
        times = [
            stream.starttime
            for stream in self.stream
            if stream.record
        ]

        return min(times) if times else None

    @property
    def endtime(self) -> Optional[Date]:
        """
        Latest end time of the streams.

        Returns
        -------
        Date or None
            Latest end time, or ``None`` for a collection without
            records.

        Raises
        ------
        ValueError
            If one or more records have no valid time axis.
        """
        times = [
            stream.endtime
            for stream in self.stream
            if stream.record
        ]

        return max(times) if times else None

    @property
    def duration(self) -> float:
        """
        Time from the first to the last sample of the collection.

        Returns
        -------
        float
            ``endtime - starttime`` in seconds, gaps included; zero
            when there are no records.
        """
        if self.starttime is None:
            return 0.0

        return float(self.endtime - self.starttime)

    @property
    def peak(self) -> Optional[float]:
        """
        Largest absolute sample of the records.

        Returns
        -------
        float or None
            Maximum of :attr:`Record.peak` over the records, or ``None``
            when there are no samples.
        """
        peaks = [
            record.peak
            for record in self.records()
            if record.peak is not None
        ]

        return max(peaks) if peaks else None

    @property
    def common_window(self) -> Optional[tuple[Date, Date]]:
        """
        Time window covered by every stream of the collection.

        Returns
        -------
        tuple of Date or None
            ``(starttime, endtime)``: the latest start and the earliest
            end of the streams, or ``None`` if the streams do not all
            overlap or the collection has no records. Only the extent
            of each stream counts: gaps inside it remain gaps (see
            :meth:`extract` with ``merge=True`` and ``enforce=True``).

        Examples
        --------
        >>> common = collection.extract(*collection.common_window,
        ...                             merge=True)
        """
        streams = [stream for stream in self.stream if stream.record]

        if not streams:
            return None

        start = max(stream.starttime for stream in streams)
        end = min(stream.endtime for stream in streams)

        if end < start:
            return None

        return start, end

    def _stream_indices(self, sid):
        """
        Return all stream indices matching a source identifier.

        Parameters
        ----------
        sid : str
            Source identifier to find.

        Returns
        -------
        list of int
            Matching stream indices.
        """
        return [
            index
            for index, stream in enumerate(self.stream)
            if stream.sid == sid
        ]

    def get_stream(self, sid: str) -> Stream:
        """
        Return the stream associated with a source identifier.

        Parameters
        ----------
        sid : str
            Source identifier.

        Returns
        -------
        Stream
            Matching stream.

        Raises
        ------
        TypeError
            If ``sid`` is not a string.
        KeyError
            If the source identifier is not found or is ambiguous.
        """
        if not isinstance(sid, str):
            raise TypeError(
                "sid must be a string"
            )

        indices = self._stream_indices(sid)

        if not indices:
            raise KeyError(
                f"source identifier not found: {sid}"
            )

        if len(indices) > 1:
            raise KeyError(
                f"source identifier is not unique: {sid}"
            )

        return self.stream[indices[0]]

    def _new_stream(self, sid):
        """
        Create a stream suitable for this collection.

        Parameters
        ----------
        sid : str
            Source identifier assigned to the new stream.

        Returns
        -------
        Stream
            Standard or circular stream, depending on the collection
            configuration.
        """
        if self.max_duration is None:
            return Stream(sid=sid)

        # Local import prevents a circular dependency because
        # circular.py imports Stream from this module.
        from shakelab.signals.circular import CircularStream

        return CircularStream(
            sid=sid,
            max_duration=self.max_duration,
        )

    def _get_or_create_stream(self, sid):
        """
        Return an existing stream or create a new one.

        Parameters
        ----------
        sid : str
            Source identifier.

        Returns
        -------
        Stream
            Existing or newly created stream.
        """
        indices = self._stream_indices(sid)

        if len(indices) > 1:
            raise KeyError(
                f"source identifier is not unique: {sid}"
            )

        if indices:
            return self.stream[indices[0]]

        stream = self._new_stream(sid)
        self.stream.append(stream)

        return stream

    def summary(self) -> str:
        """
        Return a description of the collection as text.

        Returns
        -------
        str
            A first line with the number of streams and records and the
            time span, then one indented line per stream: source
            identifier, number of records, sampling rate, time span and
            number of samples (the records are described by
            :meth:`Stream.summary`).
        """
        name = "StreamCollection"

        if self.max_duration is not None:
            name += f" (circular, {self.max_duration:g} s)"

        records = self.records()

        if not self.stream:
            return f"{name}: no streams"

        head = (
            f"{name}: {_count(len(self), 'stream')}, "
            f"{_count(len(records), 'record')}"
        )

        if records:
            head += f", {_span_text(records)}"

        lines = [head]
        width = max(len(str(stream.sid)) for stream in self.stream)

        for stream in self.stream:
            if not stream.record:
                lines.append(f"  {str(stream.sid):<{width}}  no records")
                continue

            lines.append(
                f"  {str(stream.sid):<{width}}  "
                f"{_count(len(stream), 'record')}, "
                f"{_rates_text(stream.record)}, "
                f"{_span_text(stream.record)}, "
                f"{_count(stream.nsamp, 'sample')}"
            )

        return "\n".join(lines)

    def info(self) -> None:
        """
        Print the description of the collection (see :meth:`summary`).
        """
        print(self.summary())

    def copy(self) -> StreamCollection:
        """
        Return an independent copy of the collection.

        Returns
        -------
        StreamCollection
            Collection containing independent copies of all streams and
            records.
        """
        collection = self.__class__(
            max_duration=self.max_duration,
        )

        collection.stream = [
            stream.copy()
            for stream in self.stream
        ]

        return collection

    def records(self) -> list[Record]:
        """
        Return the records of all streams.

        Returns
        -------
        list of Record
            Stored records (not copies), stream by stream.

        Examples
        --------
        >>> for record in collection.records():
        ...     print(record.sid, record.time)
        """
        return [record for stream in self.stream for record in stream]

    def append(
        self,
        data: Any,
        enforce: bool = False,
        fillvalue: float = 0.0,
        merge_tolerance: Optional[float] = None,
    ) -> None:
        """
        Append a record, a stream or a collection to the collection.

        Parameters
        ----------
        data : Record, Stream or StreamCollection
            Data to append; the records of a collection are appended
            stream by stream (the other collection is not changed).
        enforce : bool, optional
            Policy passed to the destination stream append method.
            Default is ``False``.
        fillvalue : scalar, optional
            Value used to fill gaps by standard Stream objects when
            ``enforce=True``.
        merge_tolerance : float, optional
            Tolerance for joining contiguous records, as a fraction of
            the sampling interval. Default is :data:`MERGE_TOLERANCE`.

        Raises
        ------
        TypeError
            If ``data`` is not a Record, Stream or StreamCollection, or
            if ``enforce`` is not a boolean.
        ValueError
            If a source identifier is missing or incompatible.

        Notes
        -----
        The destination stream stores copies of the appended records,
        so the caller's records are never modified. Records already
        stored are not added again (see :meth:`Stream.append`).
        """
        if not isinstance(data, (Record, Stream, StreamCollection)):
            raise TypeError(
                "data must be a Record, Stream or StreamCollection "
                "instance"
            )

        if not isinstance(enforce, bool):
            raise TypeError(
                "enforce must be a boolean"
            )

        if isinstance(data, StreamCollection):
            for stream in list(data):
                self.append(
                    stream,
                    enforce=enforce,
                    fillvalue=fillvalue,
                    merge_tolerance=merge_tolerance,
                )
            return

        sid = data.sid

        if sid is None:
            raise ValueError(
                "source identifier is required to append data"
            )

        target = self._get_or_create_stream(sid)

        if isinstance(data, Record):
            target.append(
                data,
                enforce=enforce,
                fillvalue=fillvalue,
                merge_tolerance=merge_tolerance,
            )
            return

        for record in data:
            if (
                record.sid is not None
                and record.sid != sid
            ):
                raise ValueError(
                    "record source identifier does not match its stream"
                )

            target.append(
                record,
                enforce=enforce,
                fillvalue=fillvalue,
                merge_tolerance=merge_tolerance,
            )

    def remove(self, key: Any) -> Stream:
        """
        Remove a stream from the collection.

        Parameters
        ----------
        key : int or str
            Integer index or source identifier.

        Returns
        -------
        Stream
            Removed stream.

        Raises
        ------
        TypeError
            If the key type is unsupported.
        IndexError
            If the integer index is out of range.
        KeyError
            If the source identifier is not found or is ambiguous.
        """
        if isinstance(key, str):
            indices = self._stream_indices(key)

            if not indices:
                raise KeyError(
                    f"source identifier not found: {key}"
                )

            if len(indices) > 1:
                raise KeyError(
                    f"source identifier is not unique: {key}"
                )

            key = indices[0]

        elif isinstance(key, (bool, np.bool_)) or not isinstance(
            key, Integral
        ):
            raise TypeError(
                "stream key must be an integer or source identifier"
            )

        return self.stream.pop(key)

    def sort(self, sort_records: bool = True, reverse: bool = False) -> None:
        """
        Sort streams by source identifier.

        Parameters
        ----------
        sort_records : bool, optional
            If ``True``, also sort records within each stream. Default is
            ``True``.
        reverse : bool, optional
            If ``True``, sort the streams by descending source identifier
            and, with ``sort_records``, the records of each stream by
            descending start time. Default is ``False``.

        Raises
        ------
        TypeError
            If either argument is not a boolean.

        Notes
        -----
        CircularStream objects cannot be reverse-sorted internally.
        Therefore, using both ``sort_records=True`` and ``reverse=True``
        on a circular collection raises the error defined by
        CircularStream.sort().
        """
        if not isinstance(sort_records, bool):
            raise TypeError(
                "sort_records must be a boolean"
            )

        if not isinstance(reverse, bool):
            raise TypeError(
                "reverse must be a boolean"
            )

        def stream_key(stream):
            if stream.sid is None:
                return ""

            return str(stream.sid)

        self.stream.sort(
            key=stream_key,
            reverse=reverse,
        )

        if sort_records:
            for stream in self.stream:
                stream.sort(reverse=reverse)

    def select(
        self,
        sid: Any = None,
        starttime: Any = None,
        endtime: Any = None,
        *,
        eid: Any = None,
        duration: Optional[Real] = None,
    ) -> StreamCollection:
        """
        Return the data of some channels and events, within a window.

        Parameters
        ----------
        sid : str or sequence of str, optional
            Source identifier pattern, or list of patterns, matched
            code by code (see :mod:`shakelab.signals.codes`), e.g.
            ``"IV.*..HN?"``, ``"IV.{MODE,MIRA}"`` or ``"IV"`` (every
            channel of IV). Default: all channels.
        starttime : Date or str, optional
            Start of the time window. Default: no lower bound.
        endtime : Date or str, optional
            End of the time window, included. Default: no upper bound.
        eid : str or sequence of str, optional
            Event identifier, or list of them, with the wildcards ``*``
            (any text) and ``?`` (one character). Records without event
            identifier match no pattern. Default: all records.
        duration : float, optional
            Length of the window in seconds after ``starttime``, instead
            of ``endtime``.

        Returns
        -------
        StreamCollection
            New collection (of standard streams) with copies of the
            selected records, cut to the window. Records without
            samples in the window are left out, as are channels left
            without records; with no match the collection is empty.

        Raises
        ------
        TypeError
            If a pattern is not a string, or a window bound is not a
            Date or a string.
        ValueError
            If a pattern is invalid, the window is reversed, both
            ``endtime`` and ``duration`` are given, ``duration`` is
            given without ``starttime``, or a record without start time
            would have to be cut.

        Notes
        -----
        The selection is the one of :func:`shakelab.signals.io.reader`:
        ``reader(source, select=p, starttime=a, endtime=b)`` gives the
        same data as ``reader(source).select(p, starttime=a,
        endtime=b)``. Window bounds are absolute times, as in the
        reader.

        Examples
        --------
        >>> data.select("IV.*..HN?")
        >>> data.select(["IV.MODE", "IV.MIRA..HN?"],
        ...             starttime="2012-05-20T02:03:00", duration=180)
        >>> data.select(eid="IT-2012-*")
        """
        patterns = None if sid is None else _sid_patterns(sid, "sid")
        events = _eid_patterns(eid)
        start, end = _time_bounds(starttime, endtime, duration)

        collection = StreamCollection()

        for stream in self.stream:
            records = _select_records(
                stream.record, patterns, start, end, copy=True,
                events=events,
            )

            if records:
                selected = Stream(sid=stream.sid)
                selected._replace_records(records)
                collection.stream.append(selected)

        return collection

    def cut(
        self,
        starttime: Any = None,
        endtime: Any = None,
        *,
        duration: Optional[Real] = None,
        snap_tolerance: float = SNAP_TOLERANCE,
    ) -> None:
        """
        Cut every stream, in place, to a time window.

        Parameters
        ----------
        starttime : Date or str, optional
            Start of the window. Default: the start of each stream.
        endtime : Date or str, optional
            End of the window, included. Default: the end of each
            stream.
        duration : float, optional
            Length of the window in seconds after ``starttime``, instead
            of ``endtime``.
        snap_tolerance : float, optional
            Times closer than this to a sample, as a fraction of one
            sampling interval, coincide with it. Default is
            :data:`SNAP_TOLERANCE`.

        Raises
        ------
        TypeError
            If a bound is not a Date or a string.
        ValueError
            If the window is reversed, both ``endtime`` and ``duration``
            are given, or ``duration`` is given without ``starttime``.

        Notes
        -----
        The bounds are absolute times: numbers of seconds would count
        from a different start in each stream. Records without samples
        in the window are removed, and so are the streams left empty.
        """
        start, end = _time_bounds(
            starttime, endtime, duration, collection=True
        )

        for stream in self.stream:
            stream.cut(start, end, snap_tolerance=snap_tolerance)

        self.stream = [stream for stream in self.stream if len(stream)]

    def extract(
        self,
        starttime: Any = None,
        endtime: Any = None,
        *,
        duration: Optional[Real] = None,
        merge: bool = False,
        enforce: bool = False,
        fillvalue: float = 0.0,
        snap_tolerance: float = SNAP_TOLERANCE,
        merge_tolerance: Optional[float] = None,
    ) -> StreamCollection:
        """
        Extract the waveform data of every stream within a time window.

        Parameters
        ----------
        starttime : Date or str, optional
            Start of the requested time window. Default: the start of
            each stream.
        endtime : Date or str, optional
            End of the requested time window, included. Default: the
            end of each stream.
        duration : float, optional
            Length of the window in seconds after ``starttime``, instead
            of ``endtime``.
        merge : bool, optional
            If ``True``, merge the selected records into one Record per
            stream. Default is ``False``.
        enforce : bool, optional
            Allow gaps and overlaps to be resolved when merging.
        fillvalue : scalar, optional
            Value used to fill gaps when merging with
            ``enforce=True``.
        snap_tolerance : float, optional
            Times closer than this to a sample, as a fraction of one
            sampling interval, coincide with it. Default is
            :data:`SNAP_TOLERANCE`.
        merge_tolerance : float, optional
            Tolerance for joining segments when ``merge=True``. Default
            is :data:`MERGE_TOLERANCE`.

        Returns
        -------
        StreamCollection
            New collection (of standard streams) holding the extracted
            data of every stream that has samples in the window; with
            ``merge=True`` each stream holds one record.

        Raises
        ------
        TypeError
            If ``merge`` or ``enforce`` is not a boolean, or a bound is
            not a Date or a string.
        ValueError
            If the window is reversed, both ``endtime`` and ``duration``
            are given, ``duration`` is given without ``starttime``, or
            the segments of a stream cannot be joined.

        Notes
        -----
        The bounds are absolute times: numbers of seconds would count
        from a different start in each stream. One channel is extracted
        with ``collection[sid].extract(...)``, some channels or events
        with :meth:`select`.
        """
        if not isinstance(merge, bool):
            raise TypeError(
                "merge must be a boolean"
            )

        if not isinstance(enforce, bool):
            raise TypeError(
                "enforce must be a boolean"
            )

        start, end = _time_bounds(
            starttime, endtime, duration, collection=True
        )
        collection = StreamCollection()

        for stream in self.stream:
            selected = stream._window_records(start, end, snap_tolerance)

            if not selected:
                continue

            if merge:
                selected = [
                    Stream._merged_record(
                        selected, enforce, fillvalue, merge_tolerance
                    )
                ]

            result = Stream(sid=deepcopy(stream.sid))
            result._replace_records(selected)
            collection.stream.append(result)

        return collection

    # -- processing applied to every stream -----------------------------

    def to_spectrum(self) -> SpectrumCollection:
        """
        Return the spectra of the records of every stream.

        Returns
        -------
        SpectrumCollection
            New collection with the spectrum of every record (see
            :meth:`Record.to_spectrum`), stream by stream in the order
            of the collection, then record by record.
        """
        # Spectrum sits above Record in the import hierarchy.
        from shakelab.signals.spectrum import SpectrumCollection

        return SpectrumCollection._from_spectra(
            record.to_spectrum()
            for stream in self.stream
            for record in stream.record
        )

    def psd(
        self,
        duration: Real,
        *,
        overlap: Optional[Real] = 0.5,
        window: Any = "hann",
        detrend: Optional[str] = "constant",
    ) -> PSDCollection:
        """
        Return the power spectral density of every channel (Welch).

        The options are those of :meth:`Record.psd`.

        Returns
        -------
        PSDCollection
            One PSD per stream (see :meth:`Stream.psd`); streams without
            a complete window are left out with a warning.
        """
        # The PSD sits above Record in the import hierarchy.
        from shakelab.signals.psd import PSDCollection

        return PSDCollection.from_collection(
            self, duration, overlap=overlap, window=window,
            detrend=detrend,
        )

    def split(
        self,
        duration: Real,
        *,
        overlap: Optional[Real] = None,
    ) -> StreamCollection:
        """
        Return the windows of every stream (see :meth:`Record.split`).

        Returns
        -------
        StreamCollection
            New collection with one stream of windows per channel;
            streams without complete windows are left out.

        Notes
        -----
        Each record is split from its own first sample. To have windows
        at the same times on every channel, cut the collection to the
        common window first: ``collection.cut(*collection.common_window)``.
        """
        collection = StreamCollection()
        collection.stream = [
            stream
            for stream in (
                stream.split(duration, overlap=overlap)
                for stream in self.stream
            )
            if len(stream)
        ]

        return collection

    def remove_mean(self) -> None:
        """
        Remove the mean from every record (see :meth:`Record.remove_mean`).
        """
        for stream in self.stream:
            stream.remove_mean()

    def detrend(self, kind: str = "linear") -> None:
        """
        Remove a trend from every record (see :meth:`Record.detrend`).
        """
        for stream in self.stream:
            stream.detrend(kind=kind)

    def filter(
        self,
        *,
        highpass: Optional[float] = None,
        lowpass: Optional[float] = None,
        order: int = 4,
        causal: bool = False,
    ) -> None:
        """
        Filter every record (see :meth:`Record.filter`).
        """
        for stream in self.stream:
            stream.filter(
                highpass=highpass,
                lowpass=lowpass,
                order=order,
                causal=causal,
            )

    def resample(
        self,
        new_delta: Real,
        method: str = "interp",
        antialias: bool = True,
    ) -> None:
        """
        Resample every record (see :meth:`Record.resample`).
        """
        for stream in self.stream:
            stream.resample(
                new_delta,
                method=method,
                antialias=antialias,
            )

    def taper(self, time: Any = 0.1) -> None:
        """
        Taper every record (see :meth:`Record.taper`).
        """
        for stream in self.stream:
            stream.taper(time=time)

    def shift(self, time: float, padding: bool = True) -> None:
        """
        Shift the samples of every record (see :meth:`Record.shift`).
        """
        for stream in self.stream:
            stream.shift(time, padding=padding)

    def integrate(self, method: str = "fft") -> None:
        """
        Integrate every record (see :meth:`Record.integrate`).
        """
        for stream in self.stream:
            stream.integrate(method=method)

    def differentiate(self, method: str = "fft") -> None:
        """
        Differentiate every record (see :meth:`Record.differentiate`).
        """
        for stream in self.stream:
            stream.differentiate(method=method)

    def zero_padding(self, time: Optional[float] = None) -> None:
        """
        Pad every record with zeros (see :meth:`Record.zero_padding`).
        """
        for stream in self.stream:
            stream.zero_padding(time)

    def convolve(
        self,
        data: Any,
        mode: str = "full",
        method: str = "auto",
    ) -> None:
        """
        Convolve every record (see :meth:`Record.convolve`).
        """
        for stream in self.stream:
            stream.convolve(data, mode=mode, method=method)

    def deconvolve(
        self,
        data: Any,
        *,
        waterlevel: float = 60.0,
        method: str = "water",
    ) -> None:
        """
        Deconvolve every record (see :meth:`Record.deconvolve`).
        """
        for stream in self.stream:
            stream.deconvolve(
                data, waterlevel=waterlevel, method=method
            )

    def convolve_response(
        self, resp: Any = None, stages: Any = None
    ) -> None:
        """
        Apply an instrumental response to all streams.

        Parameters
        ----------
        resp : StageResponse, StageSet, ChannelEpoch or MetadataCollection
            Response container passed to each stream. Default: the
            response of the channel metadata of each record.
        stages : str or sequence of str, optional
            See :meth:`Record.convolve_response`.

        Notes
        -----
        The operation is performed in place.
        """
        for stream in self.stream:
            stream.convolve_response(resp, stages=stages)

    def deconvolve_response(
        self,
        resp: Any = None,
        waterlevel: float = 60.0,
        method: str = "water",
        stages: Any = None,
        prefilter: Optional[tuple] = None,
        padding: bool = False,
    ) -> None:
        """
        Remove an instrumental response from all streams.

        Parameters
        ----------
        resp : StageResponse, StageSet, ChannelEpoch or MetadataCollection
            Response container passed to each stream. Default: the
            response of the channel metadata of each record.
        waterlevel : float, optional
            See :meth:`Record.deconvolve_response`.
        method : {"water", "sharp", "smooth"}, optional
            See :meth:`Record.deconvolve_response`.
        stages : str or sequence of str, optional
            See :meth:`Record.deconvolve_response`.
        prefilter : tuple of float, optional
            See :meth:`Record.deconvolve_response`.
        padding : bool, optional
            See :meth:`Record.deconvolve_response`.

        Notes
        -----
        The operation is performed in place.
        """
        for stream in self.stream:
            stream.deconvolve_response(
                resp,
                waterlevel=waterlevel,
                method=method,
                stages=stages,
                prefilter=prefilter,
                padding=padding,
            )

    def remove_sensitivity(self, resp: Any = None) -> None:
        """
        Divide all streams by the overall sensitivity, in place.

        See :meth:`Record.remove_sensitivity`.
        """
        for stream in self.stream:
            stream.remove_sensitivity(resp)

    def overlaps(self, starttime: Any = None, endtime: Any = None) -> bool:
        """
        Check whether a time window intersects a record of the collection.

        Parameters
        ----------
        starttime, endtime : Date or str, optional
            Bounds of the window, absolute times as in :meth:`extract`.

        Returns
        -------
        bool
            ``True`` if the window intersects at least one record.
        """
        start, end = _time_bounds(starttime, endtime, collection=True)

        return any(
            record.overlaps(start, end) for record in self.records()
        )

    def set_metadata(self, source: Any) -> None:
        """
        Assign the channel metadata of all records.

        Parameters
        ----------
        source : ChannelEpoch or MetadataCollection
            Normally a collection, from which the epoch of each record
            is selected (see :meth:`Record.set_metadata`).

        Notes
        -----
        The records of the same epoch share one copy of it. A record
        without an epoch in the collection is left unchanged; a single
        :class:`~shakelab.signals.metadata.MetadataWarning` lists the
        channels concerned.
        """
        _set_metadata_records(
            (record for stream in self.stream for record in stream), source
        )

    # -- arithmetic -------------------------------------------------

    def _mapped(self, operation: Any) -> StreamCollection:
        """
        Return a new collection with ``operation`` applied to each record.
        """
        collection = StreamCollection()
        collection.stream = [
            stream._mapped(operation) for stream in self.stream
        ]

        return collection

    def _arithmetic(self, value: Any, operation: Any, response: bool):
        """
        Apply a record operator with a number (or a response) operand.
        """
        if Record._is_numeric_scalar(value) or (
            response and isinstance(value, _response_types())
        ):
            return self._mapped(lambda record: operation(record, value))

        return NotImplemented

    def __add__(self, value: Any) -> StreamCollection:
        """
        Return a new StreamCollection with a number added to every sample.
        """
        return self._arithmetic(value, lambda r, v: r + v, False)

    def __radd__(self, value: Any) -> StreamCollection:
        """
        Return a number plus every sample.
        """
        return self._arithmetic(value, lambda r, v: v + r, False)

    def __sub__(self, value: Any) -> StreamCollection:
        """
        Return a new collection with a number subtracted from every sample.
        """
        return self._arithmetic(value, lambda r, v: r - v, False)

    def __rsub__(self, value: Any) -> StreamCollection:
        """
        Return a number minus every sample.
        """
        return self._arithmetic(value, lambda r, v: v - r, False)

    def __mul__(self, value: Any) -> StreamCollection:
        """
        Return a new StreamCollection scaled by a number or convolved with a
        response (see :meth:`Record.__mul__`).
        """
        return self._arithmetic(value, lambda r, v: r * v, True)

    def __rmul__(self, value: Any) -> StreamCollection:
        """
        Return a number or a response times the collection.
        """
        return self.__mul__(value)

    def __truediv__(self, value: Any) -> StreamCollection:
        """
        Return a new StreamCollection divided by a number or deconvolved by a
        response (see :meth:`Record.__truediv__`).
        """
        return self._arithmetic(value, lambda r, v: r / v, True)

    def read(
        self,
        source: Any = None,
        *,
        list_file: Any = None,
        format: Optional[str] = None,
        metadata: Any = None,
        **options: Any,
    ) -> None:
        """
        Read waveform data into the collection.

        The records read are added to the collection; to read into a new
        collection use :func:`shakelab.signals.io.reader`.

        Parameters
        ----------
        source : str, path-like or sequence, optional
            File, wildcard pattern, directory, or sequence of them.
        list_file : str or path-like, optional
            Text file listing the files to read, one per line.
        format : str, optional
            Waveform format; inferred from each file name if omitted.
        metadata : MetadataCollection, ChannelEpoch, path or sequence, optional
            Channel metadata assigned to the records read; the records
            already in the collection are not modified.
        **options
            Options of the format reader (e.g. ``byte_order`` for SAC,
            ``mseed_backend`` for MiniSEED).

        Notes
        -----
        Reading is delegated to :func:`shakelab.signals.io.reader`,
        which documents the arguments in full.

        Examples
        --------
        >>> collection.read("waveforms.mseed", metadata="station.xml")
        >>> collection.read(list_file="waveforms.txt")
        """
        # Local import: io sits above this module.
        from shakelab.signals import io

        io.reader(
            source,
            list_file=list_file,
            format=format,
            metadata=metadata,
            stream_collection=self,
            **options,
        )

    def write(
        self,
        target: Any,
        *,
        format: Optional[str] = None,
        owrite: bool = False,
        **options: Any,
    ) -> None:
        """
        Write the collection to one or more files.

        Parameters
        ----------
        target : str or path-like
            Output file, directory (with ``format``), or file name
            template with the fields of
            :func:`shakelab.signals.io.writer` (``{net}``, ``{sta}``,
            ``{loc}``, ``{cha}``, ``{start}``, ...).
        format : str, optional
            Waveform format; inferred from ``target`` if omitted.
        owrite : bool, optional
            If True, overwrite existing files. Default is False.
        **options
            Options of the format writer (e.g. ``encoding`` for
            MiniSEED, ``byte_order`` for SAC).

        Notes
        -----
        Writing is delegated to :func:`shakelab.signals.io.writer`,
        which documents the arguments in full.

        Examples
        --------
        >>> collection.write("waveforms.mseed", encoding=11)
        >>> collection.write("{net}.{sta}.{loc}.{cha}.sac")
        >>> collection.write("output/", format="sac")
        """
        # Local import: io sits above this module.
        from shakelab.signals import io

        io.writer(self, target, format=format, owrite=owrite, **options)


# ----------------------------------------------------------------------------
# Helpers
# ----------------------------------------------------------------------------


def _count(number: int, noun: str) -> str:
    """
    Return a count with its noun, in the plural when needed.
    """
    return f"{number} {noun}" + ("" if number == 1 else "s")


def _span_text(records: Any) -> str:
    """
    Return the time span of records as text, ignoring missing times.
    """
    starts = [r.starttime for r in records if r.starttime is not None]
    ends = [r.endtime for r in records if r.endtime is not None]

    if not starts:
        return "no start time"

    end = max(ends) if ends else min(starts)

    return f"{min(starts)} - {end}"


def _rates_text(records: Any) -> str:
    """
    Return the sampling rates of records as text.
    """
    rates = sorted({r.rate for r in records if r.rate is not None})

    if not rates:
        return "no sampling rate"

    return "/".join(f"{rate:g}" for rate in rates) + " Hz"


def _record_line(record: Record) -> str:
    """
    Return the description of a record without its source identifier.
    """
    parts = [
        _span_text([record]),
        _rates_text([record]),
        _count(record.nsamp, "sample"),
    ]

    if record.head.units is not None:
        parts.append(f"units {record.head.units}")

    if record.eid is not None:
        parts.append(f"event {record.eid}")

    return ", ".join(parts)


def _is_seconds(value: Any) -> bool:
    """Tell whether a window bound is a number of seconds."""
    return isinstance(value, Real) and not isinstance(
        value, (bool, np.bool_)
    )


def _check_bound_kinds(starttime: Any, endtime: Any, duration: Any) -> None:
    """
    Check that the bounds of a window are of one kind.

    Both bounds are times (Date or string) or both numbers of seconds;
    ``endtime`` and ``duration`` are alternatives.
    """
    if (
        starttime is not None
        and endtime is not None
        and _is_seconds(starttime) != _is_seconds(endtime)
    ):
        raise TypeError(
            "starttime and endtime must both be times or both be "
            "seconds; for a length after starttime use duration"
        )

    if endtime is not None and duration is not None:
        raise ValueError("give endtime or duration, not both")


def _window_duration(value: Any) -> Optional[float]:
    """Check a window length in seconds; None is returned unchanged."""
    if value is None:
        return None

    if not _is_seconds(value):
        raise TypeError("duration must be a real number of seconds")

    value = float(value)

    if not np.isfinite(value) or value < 0.0:
        raise ValueError("duration must be finite and non-negative")

    return value


def _snap_tolerance(value: Any) -> float:
    """Check a snapping tolerance and return it as a float."""
    if not _is_seconds(value):
        raise TypeError("snap_tolerance must be a real number")

    value = float(value)

    if not np.isfinite(value) or value < 0.0:
        raise ValueError("snap_tolerance must be finite and non-negative")

    return value


def _eid_patterns(value: Any) -> Optional[list]:
    """
    Regular expressions of event identifier patterns, or None.

    A pattern is a string with the wildcards ``*`` (any text) and ``?``
    (one character); every other character is literal.
    """
    if value is None:
        return None

    if isinstance(value, str):
        value = [value]
    elif not isinstance(value, (list, tuple)):
        raise TypeError("eid must be a pattern or a list of patterns")

    patterns = []
    for item in value:
        if not isinstance(item, str):
            raise TypeError("eid patterns must be strings")
        text = re.escape(item).replace(r"\*", ".*").replace(r"\?", ".")
        patterns.append(re.compile(text, re.DOTALL))

    return patterns


def _sid_patterns(value: Any, name: str) -> list[SidPattern]:
    """
    Patterns of a source identifier pattern or list of patterns.

    ``name`` is the argument named in the error message.
    """
    if isinstance(value, str):
        value = [value]
    elif not isinstance(value, (list, tuple)):
        raise TypeError(f"{name} must be a pattern or a list of patterns")

    patterns = []
    for item in value:
        patterns.extend(parse_sid_pattern(item))

    return patterns


def _time_bounds(
    starttime: Any,
    endtime: Any,
    duration: Any = None,
    collection: bool = False,
) -> tuple[Optional[Date], Optional[Date]]:
    """
    Bounds of an absolute time window, as dates (or None).

    ``duration`` (seconds after ``starttime``, which it requires) is an
    alternative to ``endtime``. With ``collection`` the error for a
    number explains why a collection refuses it.
    """
    bounds = []

    for name, value in (("starttime", starttime), ("endtime", endtime)):
        if value is not None and not isinstance(value, (Date, str)):
            hint = (
                "; seconds would count from a different start in each "
                "stream (use a Date, or duration for a length)"
                if collection and _is_seconds(value) else ""
            )
            raise TypeError(
                f"{name} must be a Date or an ISO 8601 string{hint}"
            )
        bounds.append(None if value is None else Date(value))

    _check_bound_kinds(starttime, endtime, duration)
    duration = _window_duration(duration)

    if duration is not None:
        if bounds[0] is None:
            raise ValueError("duration requires starttime")
        bounds[1] = bounds[0] + duration

    if None not in bounds and bounds[0] > bounds[1]:
        raise ValueError("the end of the time window precedes its start")

    return bounds[0], bounds[1]


def _eid_matches(eid: Optional[str], patterns: list) -> bool:
    """Tell whether an event identifier matches one of the patterns."""
    return eid is not None and any(
        pattern.fullmatch(eid) for pattern in patterns
    )


def _select_records(
    records: Any,
    patterns: Optional[list[SidPattern]],
    start: Optional[Date],
    end: Optional[Date],
    copy: bool = False,
    events: Optional[list] = None,
) -> list[Record]:
    """
    Records of the selected channels and events, cut to a time window.

    Records without samples in the window are left out. With ``copy``
    the records kept are copies, otherwise they are cut in place.
    ``events`` are the patterns of :func:`_eid_patterns`.
    """
    kept = []

    for record in records:
        if patterns is not None and not any(
            pattern.matches(record.sid) for pattern in patterns
        ):
            continue

        if events is not None and not _eid_matches(record.eid, events):
            continue

        if start is not None or end is not None:
            if record.time is None:
                raise ValueError(
                    f"{record.sid}: a record without start time cannot "
                    "be cut to a time window"
                )

            if record.nsamp == 0 or (
                (start is not None and record.endtime < start)
                or (end is not None and record.time > end)
            ):
                continue

            try:
                if copy:
                    record = record.extract(start, end)
                else:
                    record.cut(start, end)
            except ValueError:
                continue    # no sample within the window

        elif copy:
            record = record.copy()

        kept.append(record)

    return kept


def _taper_time(value: Any) -> float:
    """Check a taper duration and return it as a float."""
    if not isinstance(value, Real) or isinstance(value, (bool, np.bool_)):
        raise TypeError("time must be a real number")
    value = float(value)
    if not np.isfinite(value):
        raise ValueError("time must be finite")
    return value


def tukey_window(N: int, alpha: float = 0.5) -> np.ndarray:
    """
    Return a Tukey (tapered cosine) window.

    Parameters
    ----------
    N : int
        Number of points.
    alpha : float, optional
        Fraction of the window inside the cosine tapered region; 0
        gives a rectangular window, 1 a Hann window.

    Returns
    -------
    numpy.ndarray
        Window values; equivalent to
        :func:`scipy.signal.windows.tukey`.
    """
    return windows.tukey(N, alpha)


def _response_types():
    """Return the response classes accepted by Record operators."""
    return (
        response.StageResponse,
        response.StageSet,
        metadata.ChannelEpoch,
        metadata.MetadataCollection,
    )


def _fft_derivative(data, order, period):
    """
    Differentiate (order 1) or integrate (order -1) periodic data.

    The zero-frequency component is removed and, for an even number of
    samples, the Nyquist component is set to zero, as in the former
    ``scipy.fftpack.diff``. Complex data are processed part by part.
    """
    data = np.asarray(data)

    if np.iscomplexobj(data):
        return (
            _fft_derivative(data.real, order, period)
            + 1j * _fft_derivative(data.imag, order, period)
        )

    nsamp = data.size
    spectrum = np.fft.rfft(data)
    omega = 2.0 * np.pi * np.arange(spectrum.size) / period

    factor = np.zeros(spectrum.size, dtype=complex)
    factor[1:] = (1j * omega[1:]) ** order

    if nsamp % 2 == 0:
        factor[-1] = 0.0

    return np.fft.irfft(spectrum * factor, nsamp)


def _fft_resample(data, old_delta, new_delta, new_nsamp):
    """
    Resample data in the Fourier domain to a new sampling interval.

    Parameters
    ----------
    data : numpy.ndarray
        Samples at interval ``old_delta``.
    old_delta, new_delta : float
        Old and new sampling intervals.
    new_nsamp : int
        Number of output samples to return.

    Returns
    -------
    numpy.ndarray
        Resampled data.

    Raises
    ------
    ValueError
        If the interval ratio is not a simple fraction.
    """
    ratio = Fraction(new_delta / old_delta).limit_denominator(1000)

    if not np.isclose(
        float(ratio),
        new_delta / old_delta,
        rtol=1e-9,
        atol=0.0,
    ):
        raise ValueError(
            "Fourier resampling requires the ratio of the sampling "
            "intervals to be a simple fraction; use method='interp'"
        )

    # new_delta / old_delta = down / up: a block of `down` old samples
    # spans `up` new samples.
    down = ratio.numerator
    up = ratio.denominator

    nsamp = data.size
    padded = -(-nsamp // down) * down

    if padded > nsamp:
        data = np.concatenate(
            (data, np.zeros(padded - nsamp, dtype=data.dtype))
        )

    resampled = signal.resample(data, padded // down * up)

    return resampled[:new_nsamp]


# ----------------------------------------------------------------------------
# Metadata helpers
# ----------------------------------------------------------------------------


def _set_metadata_records(records, source):
    """
    Assign the channel metadata of several records (see
    :meth:`Stream.set_metadata`).

    The records share one cache, hence one copy per epoch. Records
    without an epoch in a collection are left unchanged and reported
    together in one warning.
    """
    cache: dict = {}
    missing = set()
    for record in records:
        try:
            _set_metadata(record, source, cache)
        except KeyError:
            missing.add(record.sid)

    if missing:
        warn_external(
            f"no metadata for {len(missing)} channel(s), left unchanged: "
            + ", ".join(sorted(missing)),
            metadata.MetadataWarning,
        )


def _set_metadata(record, source, cache):
    """
    Assign the channel metadata of a record (see
    :meth:`Record.set_metadata`).

    ``cache`` maps the selected epochs to the copies stored in the
    records, so that the records of one call share one copy per epoch.
    A ``KeyError`` is raised if a collection has no epoch for the
    record.
    """
    epoch = _resolve_epoch(source, record.sid, record.time, cache)

    current = record.head.meta
    sid = epoch.sid or "record"

    if not current.empty and current is not epoch:
        key = ("conflicts", id(current), id(epoch))
        if key not in cache:
            cache[key] = current.conflicts(epoch)
        if cache[key]:
            warn_external(
                f"{sid}: the existing metadata are replaced (different "
                f"{', '.join(cache[key])})",
                metadata.MetadataWarning,
            )

    if (
        epoch.sample_rate
        and record.rate is not None
        and not np.isclose(record.rate, epoch.sample_rate, rtol=1e-4)
    ):
        warn_external(
            f"{sid}: sampling rate {record.rate} Hz differs from the "
            f"declared {epoch.sample_rate} Hz",
            metadata.MetadataWarning,
        )

    if (
        epoch.endtime is not None
        and record.endtime is not None
        and record.endtime >= epoch.endtime
    ):
        warn_external(
            f"{sid}: the record extends beyond the end of the metadata "
            f"epoch ({epoch.endtime}); the epoch valid at its start is "
            "used",
            metadata.MetadataWarning,
        )

    record.head.meta = epoch


def _resolve_epoch(source, sid, time, cache):
    """Return the copy of the epoch applicable to a record."""
    if isinstance(source, metadata.MetadataCollection):
        if sid is None:
            raise ValueError(
                "a source identifier is required to select the metadata"
            )
        stored = source.get(sid, time)

    elif isinstance(source, metadata.ChannelEpoch):
        stored = source
        if (
            stored.sid is not None
            and sid is not None
            and stored.sid != sid
        ):
            raise ValueError(
                f"the metadata of {stored.sid} cannot be applied to {sid}"
            )
        if time is not None and not stored.match(time):
            raise ValueError(
                f"the epoch {stored._interval()} of {stored.sid} is not "
                f"valid at {time}"
            )

    else:
        raise TypeError(
            "metadata must be a ChannelEpoch or a MetadataCollection"
        )

    key = ("copy", id(stored), sid)
    if key not in cache:
        epoch = stored.copy()
        if epoch.sid is None:
            epoch.sid = sid
        cache[key] = epoch

    return cache[key]


def _merged_meta(first, second):
    """
    Return the channel metadata of two joined records.

    Empty metadata are compatible with any; otherwise the metadata
    must be equal.

    Raises
    ------
    ValueError
        If the metadata differ.
    """
    if first is second or second.empty:
        return first

    if first.empty:
        if second.sid is None and first.sid is not None:
            return second.replace(sid=first.sid)
        return second

    if first.sid != second.sid:
        if first.sid is None:
            first = first.replace(sid=second.sid)
        elif second.sid is None:
            second = second.replace(sid=first.sid)

    if first == second:
        return first

    raise ValueError("records have different channel metadata")


def _compatible_meta(first, second):
    """Return whether two records can be joined (see _merged_meta)."""
    try:
        _merged_meta(first, second)
    except ValueError:
        return False
    return True


def _check_units(units, expected):
    """
    Raise if the units of the data differ from those expected by a
    response (both declared).
    """
    if units and expected and not response.same_units(units, expected):
        raise ValueError(
            f"the data are in {units}, the response expects {expected}: "
            "the data may be already corrected"
        )
