# Changelog

All notable changes to ShakeLab are recorded in this file: new
features, changes of behavior, deprecations, removals and scientific
corrections. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/).

## [Unreleased]

### Added

- `Record.contiguous(record, *, merge_tolerance=None)`: whether another
  record continues this one without a gap or an overlap (same sampling
  interval, compatible identifiers and channel metadata, first sample
  on the next sample within the merge tolerance), that is, whether
  `append` joins it without `enforce`. The SeedLink client and the
  array data of YARRAY use it in place of a private helper of
  `signals.base`.
- `signals.psd`: the power spectral density by Welch's method.
  `Record.psd(duration, *, overlap=0.5, window="hann",
  detrend="constant")` and `Stream.psd(...)` return a `PSD`, the
  one-sided density in the units of the data squared per Hz on the DFT
  grid of the windows, averaged over the tapered windows of `split`
  (the windows of all the records of a stream), with `windows`,
  `effective_windows`, `dof`, `db` and `confidence(level)` (chi-square
  intervals with twice the effective number of windows as degrees of
  freedom); `StreamCollection.psd(...)` returns a `PSDCollection`, one
  PSD per channel, with the rule of the containers and `select`.
  Previously the PSD was obtained from `CrossSpectra` on one channel
  or from a spectrogram with `scaling="psd"`, which give the same
  values.
- `CrossSpectra.from_collection(collection, freq, *, ...)`: the
  cross-spectral matrices of the channels of a `StreamCollection`
  (one synchronized record per stream: same sampling interval, start
  time and number of samples), with the options of `from_data` and the
  source identifiers as channel labels.
- `signals.spectrum.SpectrumCollection`: a sequence of spectra (the
  channels of an event, the windows of a noise recording) with the
  rule of the containers (an integer gives a spectrum, a slice a new
  collection, `append` of copies), `select(sid, starttime, endtime, *,
  eid, duration)` as `StreamCollection.select` (spectra are not cut),
  the processing methods and operators of `Spectrum` applied to every
  spectrum, `frequency`, `data` and `amplitude` as arrays, statistics
  across the spectra of one channel (`mean` of amplitude, power or
  complex values, arithmetic or geometric; `std`, `median`,
  `percentile` of the amplitudes) and `to_stream_collection()`.
  `Stream.to_spectrum()` and `StreamCollection.to_spectrum()` return
  one, with the spectrum of every record. `Spectrum.power` gives the
  squared modulus.
- End-to-end scientific regression of opt-in source trace export through
  GMPE, impact and JSON artifact serialization, confirming unchanged
  ground motion and damage outputs.

- Record provider-level source provenance, finite rupture geometry,
  scaling estimates, assumptions, and per-evaluation distance origins
  in the new ShakeScenario `results/source_trace.json` artifact.

- Reuse bounded, thread-safe, instance-local finite-source resolutions
  across GMPE evaluations for matching source inputs; preserve override
  isolation and do not cache site-specific distances.

- Activate opt-in magnitude scaling in finite GMPE providers via the
  constrained rupture builder, sharing final geometry between GMPE
  rupture parameters and distance calculations. Temporarily treat
  magnitude-type labels as equivalent without numerical conversion.

- Resolve one immutable source snapshot per GMPE evaluation, shared by
  rupture-context and finite-distance construction (without caching or
  automatic magnitude scaling yet).

- Validate optional GMPE `source_scaling` configuration, including
  model capabilities, styles, strict calibration and dispersion options;
  automatic rupture activation remains a separate implementation phase.

- Automatic rectangular rupture construction with explicit constraints,
  optional magnitude scaling and parameter provenance.

- Leonard2014 active crustal and stable continental magnitude-area
  relations and HanksBakun2002 bilinear magnitude-area scaling.

- Named scaling-relation factory and TMG2017 rupture dimension laws.
  Remove the obsolete hazard magnitude scaling module.

- Independent WC1994 magnitude scaling and area-preserving rectangular
  dimensions in groundmotion.scaling.

- Integrate rectangular finite source geometry in GMPE providers and
  enable finite geometry selection through the scenario interface.

- Independent rectangular rupture geometry and analytic local-frame
  Rrup, Rjb, Rx and Ry0 distances in `groundmotion.rupture`.

- Explicit GMPE source geometry selection at provider and event levels;
  native and point modes, with finite geometry reserved for future work.

- Provider-level GMPE source and site parameters with independent
  precedence and consistent source geometry inputs.

- Optional point-source distance approximations for ShakeScenario GMPE
  providers, including strike-dependent offsets for preliminary tests.

- ShakeScenario client flags for hypocentral elevation, focal angles
  and additional GMPE source parameters, with the same request
  construction available through `ShakeScenarioClient.submit_scenario()`.

### Changed

- `signals.fdsnws.Client.get_events`: `shakelab.seismicity`, which
  holds the catalogue classes, is a declared optional dependency of
  `shakelab.signals`, imported by this method only; where it is
  missing the method raises an `ImportError` that suggests writing
  the QuakeML reply with `target` (which does not need it), before
  any request.
- `signals.seedlink.read`, `signals.fdsnws.Client.get_waveforms` and
  `get_metadata` return their results sorted as `signals.io.reader`
  does, whatever the order of the server or of arrival: streams by
  source identifier and their records by time (also those of a given
  `stream_collection`), channel epochs by source identifier and start
  time, stations by code. Previously `seedlink.read` kept the order of
  arrival and `get_metadata` the order of the reply (StationXML and
  text could differ). `seedlink.records` keeps the order of arrival.
- `signals.seedlink.read` accepts `stream_collection`, the collection
  to which the records are added, as the other readers of waveforms.
- `slab-fdsn`: the options of the library that were missing on the
  command line: `--minradius` for `events`; `--region`, `--center`,
  `--minradius` and `--maxradius` for `metadata`; `--minimumlength`
  and `--longestonly` for `waveforms`; `--retries` for every
  subcommand that queries a server.
- `signals.seedlink`: the client methods take what they register by
  position and their options by name only, as the writers and
  `filter`: `set_buffer(collection=None, *, max_duration)`,
  `set_archive(target, *, rotate, layout)`, `on_record(func, *,
  sensitivity)`, `every(interval, func, *, clock)`, and
  `Archive(target, *, rotate, layout)`. The destination of the archives
  is `target`, as in the other writers: `set_archive(target, ...)`,
  `archive(address, select, target, ...)` (previously `path`). Calls
  such as `client.every(10, func, "data")` or `set_archive(path,
  "1h")` raise `TypeError`: write `clock="data"`, `rotate="1h"`.
- `signals.seedlink`: the path templates of the archives have the
  fields of the file name templates of `signals.io.writer`, with the
  same values: also `{sid}` (`NET.STA.LOC.CHA`) and `{start}` (short
  for `{time:%Y%m%dT%H%M%S}`); `{time}`, `{start}`, `{year}` and
  `{jday}` are the start of the data of the file, the rotation interval
  here, the record there. `{start}`, like `{time}`, needs `rotate`.
- `signals.seedlink.read`, `records` and `archive` accept the
  connection options of the client, `keepalive` and `reconnect`
  (previously they used the defaults), besides `port`, `protocol` and
  `timeout`.
- `signals.io.reader` recognizes text tables from their content, with
  any extension (`.txt`, `.dat`, `.asc`... or none), when they describe
  themselves: a column of times (`time`, `t`, `date`, `seconds`... or
  dates in the first column) or the sampling rate or interval among
  the `key: value` lines, as the tables written by `asciiwrite` (new
  `libio.ascii.is_ascii`, tried after the other formats). Other tables
  still need the extension `.csv` or `format="ascii"`.
- `signals.io` imports the format modules of `libio` with the module
  and keeps them in its table of formats (they were imported by name
  when a file of their format was read, which hid the dependencies);
  only the libmseed backend is imported when first used, and without
  the package `cymseed3` it raises an `ImportError` that suggests
  `mseed_backend="python"`.

- `signals.libio`, the format modules, follow the rule of the writers
  of `io` and of the methods of the objects: the data come first and
  the file second, and every other argument is given by name. The
  writers are `mswrite(data, target, *, encoding, reclen, msformat,
  owrite)` (both backends), `sacwrite(record, target, *, byte_order,
  version, owrite)`, `dynawrite(record, target, *, fmt, owrite)`,
  `simpleasciiwrite(data, target, *, style, columns, owrite)`,
  `asciiwrite(data, target, *, time, delimiter, fmt, owrite)` and
  `msrawwrite(records, target, *, byte_order, reclen, encoding,
  owrite)` (only `msrawwrite` had the data first); the readers take
  `stream_collection` and their options by name (`msread(source, *,
  stream_collection)`, `sacread(source, *, byte_order)`,
  `tdmsread(source, *, ...)`...), as do `tdms_to_matrix`, the methods
  `Sac.read`, `from_bytes`, `to_bytes`, `write`, `Dyna.to_text`,
  `write`, `TdmsFile.read`, `from_bytes`, `MSRecord.from_bytes`,
  `to_bytes`, `from_shakelab` and `SimpleAscii.to_text`. Migration:
  swap the first two arguments of the writers and name the options
  (`sacwrite(record, "z.sac", byte_order="le")`); `io.reader`,
  `io.writer` and the methods of records and collections do not
  change.
- `signals.libio`, the format classes: the header dictionary is
  `header` in every class (`Sac.head` is now `Sac.header`); the
  classes are built from the header and the data,
  `Sac(header=None, data=None, data2=None)` and `MSRecord(header=None,
  data=None)` as `Dyna` and `SimpleAscii` (they took the header fields
  as keywords, `Sac(KSTNM="MODE")`). `MSRecord.to_bytes` returns the
  bytes of a complete record and raises if the samples do not fit (it
  returned a tuple with the number of samples, and `allow_partial`
  is no longer public); the record length is `reclen` everywhere: the
  property `MSRecord.reclen` (was `record_length`) and the arguments of
  `msrawwrite`, `to_bytes` and `from_shakelab`.
- `signals.libio.simpleascii`: a `SimpleAscii` object is one segment.
  `simpleasciirawread(source)` returns the segments of a file (it was
  `SimpleAscii.read`) and `simpleasciirawwrite(segments, target, *,
  style, columns, owrite)` writes them (it replaces
  `SimpleAscii.write`, which wrote one segment); `SimpleAscii.from_text`
  returns the segment of a text of one segment (it returned a list;
  texts of several segments raise `ValueError`).

- `signals.io.reader` warns (`IoWarning`, one for the call, listing the
  channels and their files) when records of a channel read from
  different files overlap in time with different samples, as the
  acceleration, velocity and displacement of an event folder of ESM;
  they were put in the same stream without notice. Repeated samples
  (the same file twice, overlapping parts of one record) give no
  warning.
- MiniSEED: `msread` and `read_mseed_bytes` no longer take
  `byte_order` (it was accepted by the Python backend only, and
  `reader(..., byte_order=...)` failed with libmseed); both backends
  detect the byte order of each record, and `msrawread`, `msrawiter`
  and `MSRecord.from_bytes` still impose one. `read_mseed_bytes` has
  no other options (`**options` removed).
- `tdmsread`: `network`, `station` and `location` default to None (empty
  codes), as in `asciiread`; the identifiers do not change.
- `signals.io.writer`: in file name templates, `{time}` without a
  format is written as `{start}` (`20120520T020323`); it gave the text
  of a `datetime`, with blanks and colons (`2012-05-20
  02:03:23+00:00`). The error for records of a one-record-per-file
  format with the same name suggests `{time:%Y%m%dT%H%M%S.%f}` when the
  template already has the start time (it suggested adding `{start}`).

- `Spectrogram.cut(starttime, endtime, *, duration, fmin, fmax)` cuts
  in place and returns None, and the new `Spectrogram.extract` with the
  same arguments returns a cut copy, as `cut` and `extract` of records:
  `cut(..., inplace=False)` is removed (use `extract`), the two time
  bounds must both be dates or both seconds from the start of the
  record (`TypeError`; a number after a date counted from the start of
  the record), `duration` gives a length after `starttime`, and
  `fmin`, `fmax` are passed by name.
- `cwt_transform` and `st_transform` return `(freq, time, coeff)`, as
  `wft_transform` (they returned `(freq, coeff)`); `time` is the time
  of the samples, in seconds from the first one. Write `freq, time,
  coeff = cwt_transform(...)` (or `freq, _, coeff`).
- `st_transform` (and `Spectrogram` with `"st"`) warns when distinct
  requested frequencies fall on the same DFT frequency and fewer
  frequencies are returned (it merged them silently).
- `Spectrogram.summary()` (and `str`, `info()`) gives one line in the
  form of `Record.summary()`: `Spectrogram <sid>: <method>, <scaling>,
  <n> frequencies, <fmin> - <fmax> Hz, <n> times, <first> - <last>`
  (it read `source identifier ..., method ..., ... times from ...`).
- `split(duration, *, overlap=None)` on `Record`, `Stream` and
  `StreamCollection` returns the windows as new records: a `Stream`
  for a record or a stream, a `StreamCollection` (one stream of
  windows per channel) for a collection. It replaces
  `windowing.split_record(record, duration, overlap)`, which returned a
  list: write `record.split(duration, overlap=...)` (iterate over the
  stream, or `list(...)`, where a list is needed). `windowing` keeps
  the primitives on arrays and no longer imports `base`.
- `Spectrum` operators follow those of `Record`: `+` and `-` with
  numbers and with spectra on the same frequency axis (the spectrum of
  the sum of the time series; they raised `TypeError`), `*` and `/`
  with an instrumental response (a stage, a `StageSet`, a
  `ChannelEpoch` or a `MetadataCollection`), applied or removed as by
  `convolve_response` and `deconvolve_response` with their defaults.
  NumPy numbers on the left keep the `Spectrum` (`np.float64(2) *
  spectrum` returned an array of values), and NumPy functions applied
  to a spectrum raise `TypeError` (apply them to `spectrum.data`). A
  number divided by a spectrum stays undefined (use `invert`).
- `Spectrum.logsmooth` is renamed `Spectrum.smooth`, as the
  primitive `fourier.smooth`, and its options are passed by name:
  `smooth(*, method="gaussian", sigma=None, truncation=None,
  bandwidth=None, phase=True)`. `sigma` and `truncation` (defaults 0.2
  and 3) belong to the Gaussian kernel and `bandwidth` (default 40) to
  the Konno-Ohmachi window: an option of the other method raises
  `TypeError` (it was ignored; `logsmooth(0.1,
  method="konno-ohmachi")` did not use the 0.1). The same applies to
  `fourier.smooth`, `smooth_amplitude` and `smooth_amplitude_phase`,
  whose `method` and options are now passed by name.
- `Spectrum` indices are integers: `spectrum[k]` is the value at the
  frequency index `k` and iteration goes over the values; slices,
  lists and masks raise `TypeError` (they returned arrays of values:
  a part of a spectrum is not a spectrum, its frequency axis starts at
  0 Hz). Use `spectrum.data[...]`.
- `Spectrum.summary()` (and `str`, `info()`) gives one line in the
  form of `Record.summary()`: `Spectrum <sid>: <n> frequencies, 0 -
  <fmax> Hz, step <df> Hz, from <n> samples at <rate> Hz[, units ...
  (time series)][, event ...]` (it read `source identifier ...,
  frequency step ... Hz, time series of ... samples at ... s`).
- `Record.from_spectrum(spectrum)` is a classmethod that builds a new
  record, as `Spectrum.from_record`: it replaced the samples and the
  header of the record it was called on and accepted any object with a
  `to_record` method. Write `record = Record.from_spectrum(spectrum)`
  (or `spectrum.to_record()`); other objects raise `TypeError`.
- `Spectrum.filter` applies the filter of `Record.filter`: the digital
  Butterworth filter at the sampling rate of the spectrum, `|H|^2`
  with zero phase (-6 dB at the corners, as the forward-backward
  filter of the records) and `H` with `causal=True`. It applied the
  analog amplitude `|H|` (-3 dB) and, for a band-pass, the product of
  an analog high-pass and low-pass: the same arguments gave different
  filters on records and spectra; filtering a spectrum and going back
  to the samples now gives the filtered record, apart from the edge
  effects. Corners are validated as in `Record.filter` (below the
  Nyquist frequency, `highpass < lowpass`; they were not checked), and
  `method="sharp"` with `causal=True` raises a `ValueError` (it ignored
  `causal`). The filter is designed by the new
  `fourier.butterworth_sos` and `fourier.butterworth_response`;
  `fourier.butterworth` stays as the analog filter.
- The options of `filter` are passed by name on `Record`, `Stream`,
  `StreamCollection` and `Spectrum`: `filter(highpass=0.1,
  lowpass=20.0)` (`filter(0.1, 20.0)` raises a `TypeError`;
  `filter(5.0)` was a high-pass).
- `Record.deconvolve(data, *, waterlevel=60.0, method="water")` is a
  regularized spectral deconvolution, the inverse of `convolve` with
  `mode="full"`: the spectrum of the record is multiplied by the
  regularized inverse of the kernel spectrum
  (`fourier.inverse_spectrum`), and the record keeps
  `nsamp - len(kernel) + 1` samples. It was the exact polynomial
  division of `scipy.signal.deconvolve`, which diverges with noise
  (with the kernel `[1, 1.1]` a noise of 1e-9 grew to 1e72), and
  returned the remainder: it now returns None, as the other processing
  methods. `Stream.deconvolve` and `StreamCollection.deconvolve` take
  the same options. Dividing a record by a record or a sequence now
  deconvolves (`deconvolve` with its defaults) instead of raising a
  `TypeError`.
- `signals.response` stages read and write JSON as the other objects:
  `StageResponse.to_dict()` gives `{"stage_type", "stage_number",
  "data"}` (the form of the stages in the JSON files of the metadata,
  which are unchanged; the parameters alone are given by the new
  `parameters()`); `from_dict` and `from_json` are classmethods that
  build the stage (they modified an existing stage and returned None),
  choosing the class from the stage type when called on
  `StageResponse`, and accepting the parameters alone when called on
  a stage class (files written before); `to_json(target, *,
  owrite=False)` no longer overwrites a file silently. To set several
  parameters, pass them to the constructor.
- `signals.response` transfer functions: one primitive per family,
  with the same form: `paz_transfer_function(normalization_factor,
  poles, zeros, frequency)` (`freq` renamed),
  `analog_transfer_function(numerator, denominator, frequency)`
  (formerly `polynomial_transfer_function`) and
  `digital_transfer_function(numerator, denominator, frequency,
  sample_rate)`, used by `StageCoefficients`. `fir_transfer_function`
  is removed: it was not used, computed on a grid of its own instead
  of the frequencies given, and returned a tuple.
- `ChannelEpoch.overlaps` and `StationEpoch.overlaps` take a time
  window, `(starttime=None, endtime=None, *, duration=None)`, as the
  waveform objects (ends of the window included, the epoch ends just
  before its end time); they took another epoch: use
  `epoch.overlaps(other.starttime, other.endtime)`.
- `signals.metadata.MetadataCollection` follows the other
  collections:
  - `write(target, format=None, *, owrite=False)`: the format is
    inferred from the extension (JSON only) and an existing file is
    replaced only with `owrite=True` (it was overwritten silently;
    the first argument was `file`).
  - `select(sid=None, starttime=None, endtime=None, *, duration=None)`
    keeps the epochs valid at some time of a window, ends included,
    and takes a pattern or a list of patterns (only a pattern before);
    `time=` is removed: for an instant give the same date twice, or
    use `get(sid, time)`. `stations(code=None, starttime=None,
    endtime=None, *, duration=None)` likewise.
  - A slice gives a new collection with copies of the epochs (a
    list before); keys other than identifiers, integers and slices
    raise `TypeError`.
  - `append` also takes a collection; `extend` is removed (use
    `append`).
  - `summary()` starts with `MetadataCollection:` and lists each
    station followed by its channel epochs (all the stations came
    before all the epochs).
- `signals.response.StageSet` is a sequence of its stages, like the
  other containers: `len`, iteration, `in` (a stored stage) and
  integer indices work on the stages in order of application, and a
  slice gives a new `StageSet` with copies of the stages (without the
  declared sensitivity). An integer is now a position, no longer a
  stage number: `response[1]` gave the first stage numbered 1 and is
  now the second stage; use `response.get_stage(n)`, which returns
  the list of all the stages with that number (it returned the first
  one only: in StationXML a number holds a filter and its gain).
- `signals.metadata.MetadataCollection`: `in` also takes a
  `ChannelEpoch`, compared by value with the stored epochs (the
  collection holds copies); operands other than a source identifier or
  an epoch raise `TypeError`.

- Make GMPE source-trace recording opt-in for generic library users,
  expose public `resolve_source()`, and let ShakeScenario enable
  provenance collection explicitly per job runtime.

- Rename ShakeScenario supplementary source inputs to `--source` and
  `source_parameters`; validate finite values and focal angles centrally.

- `signals.base.Record` operators are operations on signals: `+` and
  `-` between records add or subtract aligned records sample by
  sample (same sampling interval, number of samples and start time,
  else `ValueError`), `*` with a record or a sequence convolves (as
  `convolve`), and dividing by a record or a sequence deconvolves (as
  `deconvolve`). `record_a + record_b` joined the records in time: use
  `append`.
- NumPy numbers and arrays as left operands keep the `Record`
  (`np.float64(2) * record` returned a bare array of samples without
  times), and NumPy functions on a record raise a `TypeError` (apply
  them to `record.data`); `np.asarray(record)` gives the samples
  without a Python call per sample.
- `StreamCollection.merge` is removed: `StreamCollection.append` takes
  a collection as well. `Stream.append` (hence the collections) does
  not add a record whose samples are already stored (same times,
  values, sampling and event identifier): merging the same data twice
  stored them twice. The error of `enforce=True` for a record that
  starts before the last stored one suggests sorting.
- `StreamCollection` with a number gives a new collection (`TypeError`
  before), and works also on circular collections (the result has
  standard streams).

- `signals.base.Record.correlate` no longer replaces the samples of
  the record: it returns `(lag, value)`, the lags in seconds and the
  correlation. A positive lag means that the record is delayed with
  respect to the reference; when both are records with a start time,
  the difference of the start times is included. The record kept its
  start time with a lag-domain sequence as samples, whose lag axis had
  to be built by the caller.
- `filter(minphase=...)` is now `filter(causal=...)` on `Record`,
  `Stream`, `StreamCollection` and `Spectrum`, and
  `fourier.butterworth(..., causal=...)`: the option chooses between a
  zero-phase and a causal filter (the causal Butterworth filter is also
  minimum phase).
- `starttime` and `endtime` can be given by position right after the
  channels in `Stream.select` and `StreamCollection.select`
  (`select(sid, starttime, endtime, *, eid, duration)`; `eid` is now
  keyword-only) and in SeedLink `read`, `records` and
  `Client.get_data` (`read(address, select, starttime, endtime, *,
  duration, ...)`), as already in `cut`, `extract`, `overlaps` and the
  FDSN client; they stay keyword-only where nothing selects channels
  (`io.reader`, `Client.run`, `Client.start`).
- `str()` and `info()` of `Record`, `Stream` and `StreamCollection`
  give a new description: one line for a record (source identifier,
  time span, sampling rate, samples, units and event when known), and
  one line per element for streams and collections.

- `signals.base.Record` indexing follows the rule of streams and
  collections: an integer gives one sample, a slice a new `Record` of
  the consecutive samples (a copy, starting at the time of its first
  sample). A slice was a NumPy view of the samples. Slices with a step
  other than 1 raise a `ValueError` (they would change the sampling
  without an anti-alias filter), and other keys (lists, masks) a
  `TypeError`: NumPy indexing is done on `record.data`.
- `signals.base.Record` iterates over its samples with its own
  `__iter__` (it relied on indexing), and `x in record` compares a
  number with the samples using NumPy; another operand raises a
  `TypeError` (`"ev01" in record` returned False).
- Time windows of `signals.base`: `cut` (in place, returns None) and
  `extract` (a copy) exist on `Record`, `Stream` and
  `StreamCollection`, with a new `duration` (seconds after
  `starttime`) instead of `endtime`; the options after the window are
  keyword-only. `Record.cut` has no `inplace` any more (use
  `extract`), and `Record.extract` copies only the samples of the
  window (it copied the whole record first).
- The two bounds of a window are both times or both numbers of
  seconds: `record.extract("2012-05-20T02:04:00", 30)` raises a
  `TypeError` that points to `duration`; the number was read as
  seconds from the start of the record, not from the time.
- `StreamCollection.extract` and `cut` take absolute times only: a
  number was read as seconds from the start of each stream, so that
  channels starting at different times were cut to different windows.
  `StreamCollection.extract` has no `sid` and no `eid` any more (use
  `collection[sid].extract(...)` or `select`), and always returns a
  collection.
- `Stream.extract` returns a Stream, or a Record with `merge=True`; it
  has no `eid` any more (use `stream[eid].extract(...)` or `select`).
  With `merge=True` and no sample in the window it raises a
  `ValueError` (it returned None), as `Record.extract` does.
- `signals.circular.CircularStream.cut` raises `NotImplementedError`:
  the buffer keeps its own window.
- `signals.base.StreamCollection.read` and
  `signals.metadata.MetadataCollection.read` add the content of a file
  to the collection and return None, as every method that changes an
  object. `StreamCollection.read` returned the collection;
  `MetadataCollection.read` replaced the content unless
  `append=True`, and has no `append` any more (a new collection is
  made by the constructor or `io.metadata_reader`).
- `signals.base.Record.append` returns None and raises a `ValueError`
  that says why (gap, overlap or offset off the sampling grid) when the
  records cannot be joined without `enforce=True`. It returned False
  and left the record unchanged, so that data could be lost without
  notice. `Stream.append` still keeps such records separate.
- Existing files: every writer of `signals` and YARRAY gives the same
  error, `FileExistsError("<file> exists (use owrite=True)")` (new
  `libutils.utils.check_target`); `io`, the format writers and
  `libutils.ascii` said "File exists: <file>". The commands
  `slab-fdsn`, `slab-seedlink` and `slab-yarray` suggest `--owrite`
  (new `libutils.utils.command_message`). `slab-seedlink get` raises
  this error for an existing file (it was a `ValueError`) and takes
  `--owrite`, which replaces the file.
- `signals.seedlink.Client.info()` prints a description of the client
  (address, state, server and protocol, patterns, buffer, archive,
  callbacks, metadata, state file), followed by the reception status of
  the channels; it printed the status only. New `Client.summary()`
  returns the text.
- `signals.seedlink`: time windows are `starttime` and `endtime`, as in
  the rest of the library (they were `start` and `end`) in `read`,
  `records`, `Client.run`, `Client.start` and `Client.get_data`, and in
  the attributes of `SeedLinkEvent` and `StreamInfo`. They are
  keyword-only, as the arguments after `select` of `read`, `records`
  and after `path` of `archive`. The command line keeps `--start` and
  `--end`, as `slab-fdsn` and `slab-yarray`.
- Server addresses (new `libutils.address.parse_address`, used by
  every network client): `signals.seedlink.Client`, `read`, `records`
  and `archive` take the server as one address `HOST[:PORT]` (IPv6 in
  brackets) in place of `host` and `port`, as on the command line;
  `port=` stays, keyword-only, and takes precedence over the port in
  the address. Before, `Client("host:18001")` was accepted with the
  port in the host name and failed only when connecting.
  `signals.fdsnws.Client` takes addresses without a scheme
  (`Client("example.org:8080")`, `https` by default; servers that
  serve plain HTTP only need `http://`) and `port=`; an HTTPS
  connection to a server that answers in plain HTTP gives an
  `FdsnError` that suggests the `http://` address, without retries.
  `slab-seedlink` and `slab-fdsn` take `--port`.
- `signals.libio.ascii.asciiread` and `signals.libio.tdms.tdmsread`,
  `tdms_to_matrix`: the time of the first sample is
  `first_sample_time` (it was `start`), distinct from the time window
  `starttime`, `endtime` of `io.reader`. `asciiwrite` writes the key
  `first_sample_time`; `start` and the other keys are still read.
- `signals.fdsnws.Client.get_waveforms`: `metadata` also takes metadata
  already at hand (a `MetadataCollection` or StationXML files), which
  are attached and used by `correct` without a request to the station
  service. `slab-fdsn waveforms --metadata FILE --correct` downloads
  the metadata once (it downloaded them twice).
- `signals.seedlink.Client.get_data` and `Client.on_record` take
  `sensitivity=True` to give copies of the records divided by the
  sensitivity of the channel metadata (physical units without the
  whole response correction); channels without a sensitivity are left
  out with one `MetadataWarning` each. The buffer keeps the samples as
  received.
- `signals.circular.CircularStream.remove_sensitivity` is refused, as
  the other processing methods: the records arriving later stayed in
  counts, and the joined copy mixed units under the units of the first
  record.
- `signals.fdsnws`: an unknown data center name that looks like an
  address (`"192.168.1.10:8080"`) gives an error that suggests the
  `http://` scheme.
- `signals.base.Record.taper` (and `Stream.taper`,
  `StreamCollection.taper`) takes a pair `(start, end)` of durations to
  taper the two ends differently (0 leaves an end unchanged).
- `signals.base.Stream` and `StreamCollection` support `in` with the
  keys of indexing: `"ev1" in stream` (event identifier),
  `"IV.MODE..HNZ" in collection` (source identifier), or a stored
  object. Before, a string was compared with the records or streams
  and the result was always False.
- `signals.libio.sac`: `sacwrite`, `Sac.write` and `Sac.to_bytes`
  take `version=7` to write the double-precision footer of SAC 102
  (sampling interval, times and coordinates in double precision);
  version 6 remains the default.

- Documentation: `docs/development.md` version 2.8 records the rules
  on silent omissions and on ShakeLab exceptions (§16), the
  conventions for time windows, server addresses and given metadata
  (§17), and the shared modules of a subpackage (§21); version 2.9 the
  conventions for existing files, return values and `info()` (§17).
- Documentation: guide to the SeedLink client
  (`docs/signals/seedlink.md`: the protocol in versions 3.1 and 4.0,
  selection, the order and thread of the destinations and callbacks,
  buffers, reconnection and resumption, archives, data and wall-clock
  time; `read`, `archive`, `records`, `Client`, `slab-seedlink`), with
  a figure of the receiving thread
  (`docs/figures/scripts/signals_seedlink.py`); the guide to input and
  output now states how the archive templates of SeedLink differ from
  those of `io.writer`.
- Documentation: guide to the FDSN web services
  (`docs/signals/fdsnws.md`: the services and their replies, data
  centers and the registry, translation of channel patterns, corrected
  downloads with margins, long windows in chunks, retries and errors;
  `Client`, waveforms, metadata, events, availability, `slab-fdsn`).
- Documentation: guide to input and output (`docs/signals/io.md`:
  supported formats and what they keep, conversion to records,
  recognition of the format from the content, SDS archives, file name
  templates, MiniSEED backends and encodings; `reader`, `writer`,
  `read_mseed_bytes`, `metadata_reader`, the format modules of `libio`
  used directly, metadata in waveform files), with three figures
  (`docs/figures/scripts/signals_io.py`).
- Documentation: guide to spectra and spectrograms
  (`docs/signals/spectral.md`: scaling of the Fourier transform,
  resolution, leakage and smoothing, power spectral densities and
  Welch averaging, windowed, wavelet and Stockwell transforms with
  their edge effects, cross-spectral matrices; `Spectrum`,
  `Spectrogram`, Fourier primitives, windows and cross-spectra), with
  six figures (`docs/figures/scripts/signals_spectral.py`).
- Documentation: guide to channel metadata and instrument responses
  (`docs/signals/response.md`: stages and their conventions,
  normalization, digital stages and time corrections, water level,
  prefilter and padding, metadata collections and epochs, correction
  of data, validation against evalresp), with six figures
  (`docs/figures/scripts/signals_response.py`).
- Documentation: entry point `docs/README.md` (ideas behind ShakeLab,
  subpackages, map of the documentation), overviews of `signals` and
  `exploration` (`docs/signals/signals.md`,
  `docs/exploration/exploration.md`) and a navigation line at the top
  of every document; figures of the guides in `docs/figures/`, made by
  the scripts in `docs/figures/scripts/` (`make_figures.py`) from the
  test data, the first six in the waveforms guide; organization of
  `docs/` and figures in `docs/development.md` §23 (version 2.5; figures
  are didactic, version 2.6).
- Documentation: guide to the waveform containers of `signals`
  (`docs/signals/waveforms.md`: time and sampling, records, streams and
  collections, tolerances, views and copies, processing, workflows,
  validation and limits); the README of `signals` states that a stream
  keeps its records in insertion order.
- Documentation: READMEs of `signals` (overview, quick start, common
  tasks, command line, formats, structure, conventions), of
  `signals/libio` (with the common scheme of the format modules and
  how to add a format), of `signals/seedlink` and of `signals/fdsnws`;
  docstrings of the packages `shakelab.signals` and
  `shakelab.signals.libio`, which replace the placeholder files (the
  stray attribute `shakelab.signals.name` is removed).
- `exploration.yarray`: `slab-yarray` has three symmetric subcommands,
  `beamforming`, `fdd` and `response`; the beamforming, run before
  without a subcommand, is now `slab-yarray beamforming` (a subcommand
  is required). The options to show and save figures are the same in
  all three (`--show` also as `--no-show`).
- Documentation: YARRAY guide and README reviewed as a whole (FDD in
  the overview, layers and modules, scope of `slab-yarray`, contents
  with subsections, guidance and processing times of the FDD and of
  the enhanced FDD).
- Documentation: package names written as words are in capitals
  (YARRAY) also in docstrings, comments and messages of the code
  (`docs/development.md` §23, version 2.4).

- `exploration.yarray`: result files are JSON Lines instead of pickle
  (format version 2; no pickle is read or written). The first line is
  a header with the kind (`"beamforming"`, `"fdd"`), the complete
  configuration, the frequencies and the units (FDD: also the channels
  and coordinates); each result written is one line, so that appending
  (`append=True`, the `output` of the monitors, `slab-yarray
  --append`) adds a line and checks the header. Beamforming lines hold
  block times, stations and coordinates of the blocks and the table of
  the maxima (with velocity and slowness); FDD lines the first
  singular value and vector of every block. The spectra of the
  beamforming and all the singular values and kept vectors of the FDD
  go to compressed `.npz` files (folder `<name>_arrays`), written and
  read by default (`write(..., arrays=False)`, `BeamformingResult(file,
  arrays=False)`, `FDDResult(file, arrays=False)`; a result read
  without arrays keeps only the first singular value and vector). A
  name ending in `.json` is refused. `io.write_result`,
  `io.read_result`, `io.read_result_header`, `io.result_path` and
  `io.write_table` replace `write_result_state` and
  `read_result_states`.

- `exploration.yarray`: `ArrayMonitor` is now the base of the
  real-time monitors and is not used directly (TypeError);
  `BeamformingMonitor(config, window, ...)` is the former
  `ArrayMonitor`, with the same options. The worker thread is named
  after the class.
- `exploration.yarray`: station positions are optional. `StationData`
  takes `coordinates=None` (a coordinate covariance or a location then
  is an error) and has `has_position`; `ArrayData.add` adds the
  stations without metadata location or explicit coordinates without
  a position, instead of raising; `ArrayData.has_positions` is new and
  `ArrayData.coordinates` raises ValueError if a position is unknown.
  `Beamformer.process`, `ArrayGeometry` and `ArrayResponse` need every
  position (ValueError naming the stations); the FDD does not, and
  writes NaN coordinates for the channels without a position. In the
  array file `coordinates` is optional. `set_reference` leaves the
  stations without a position unchanged.

- Documentation: the equations of the YARRAY guide are written in
  LaTeX and rendered by GitHub (displayed `math` blocks and inline
  symbols; vectors and matrices in Unicode bold, which GitHub shows
  in bold); package names written as words are in capitals (YARRAY).
  The rule is in `docs/development.md` §23.
- Conventions (`docs/conventions.md` §5, version 1.0): stochastic
  functions and configurations take a parameter `seed` (an integer,
  None for a fresh non-reproducible generator, or a
  `numpy.random.Generator`) and never use the global random state;
  `docs/development.md` records the conventions of the API (argument
  names, time windows, selection, enumerations, `info()`), of the
  command-line tools (`slab-<name>`) and of the tests already in use.
- Packaging: new optional extra `plot` (matplotlib, for the figures of
  `shakelab.graphics`), also in `all`; the error raised by
  `graphics.yarray` without matplotlib names it.
- Documentation: folder READMEs are introductions for users, with a
  common model of numbered sections (`docs/development.md` §23,
  version 2.3); the README of `exploration.yarray` is the first one
  written to it. The guide of YARRAY gains the format of the array
  file (§9), the design choices (§16) and the validation against the
  August 2026 code (§17), and updated processing times.
- Documentation and examples follow the structure of the package: the
  guide of YARRAY moves to `docs/exploration/yarray.md`, its examples
  to `examples/exploration/yarray/`, without the prefix `yarray_`
  (`01_array.py` to `16_profiling.py`).
- `exploration.yarray`: new component modes `"rayleigh_angular"`
  (ARTBF) and `"rayleigh_direct"` (ARDS, one matrix of the three
  components per block) of Wathelet (2024), with Capon or Bartlett:
  normalized steering in the ellipticity angle, power of the radial
  and vertical motion maximized over the angle exactly (eigenvector
  of a real 2 x 2 quadratic form; no grid, no Newton search), angles
  in (-90, 90] (ellipticity None for purely horizontal motion);
  `slab-yarray --components`; `plot_ellipticity` and the ellipticity
  density accept them. The RTBF (`"rayleigh_joint"`) uses the same
  quadratic forms: identical results, about ten times faster.
- `exploration.yarray`: the sign convention of the Rayleigh ellipticity
  is documented and tested on physical particle motion (positive for
  prograde, negative for retrograde motion, as Wathelet et al., 2018;
  fundamental mode of a homogeneous half-space: `e = -0.68`); the
  ellipticity labels of `graphics.yarray` say so ("> 0 prograde").
- `exploration.yarray.maximum_density` (and `BeamformingResult.density`):
  new coordinate `"ellipticity_angle"` for the Rayleigh joint
  processing (degrees, periodic kernels of the ellipticity-grid step),
  new selection `velocity=(minimum, maximum)` of the maxima (e.g. one
  mode), `MaximumDensity.velocity_range` and `MaximumDensity.ellipticity`;
  `graphics.yarray.plot_density` shows the angle with the signed
  ellipticity on a right axis; `slab-yarray --density-coordinate
  ellipticity_angle`.
- `signals.seedlink.Client.get_data` returns standard streams with the
  contiguous records of each channel joined, also for a circular buffer
  (`set_buffer(max_duration=...)`, which keeps every packet as a
  separate record): the copy can be processed and used by
  `exploration.yarray.ArrayMonitor`.
- `exploration.yarray.ArrayData` joins contiguous segments of a channel
  that together cover the time window (only the part in the window is
  copied).
- Requires `cymseed3>=0.2.1`, published with binary wheels for Linux,
  macOS and Windows: ShakeLab installs on Windows without a C compiler
  (cymseed3 0.2.0 was a source distribution only and did not build
  there).
- `signals.spectrogram`: the transforms (`wft_transform`,
  `cwt_transform`, `st_transform`) are calibrated by default
  (`scaling="amplitude"`): a sinusoid of amplitude A gives coefficients
  of modulus A with every method (the wavelet transform used wavelets
  of unit energy, whose modulus grows as 1/sqrt(f); the windowed
  Fourier transform was not scaled; the Stockwell transform gave A/2).
  `scaling="energy"` (`cwt_transform`) and `scaling=None` keep the
  former values; `wft_transform` also offers `scaling="psd"` (one-sided
  power spectral density). All transforms return the frequency first
  and keep the time axis in the position of the transformed axis (the
  windowed Fourier transform returned the windows second, the
  Stockwell transform moved time last). `wft_transform` centres the
  windows on the samples by default and covers the whole series
  (`centred=False` for windows inside the data only; the last part of
  the series was dropped), refers the phase to the window centre
  (as the other transforms and SciPy's `ShortTimeFFT`, with which it
  agrees) and takes `nfft`. `st_transform` takes `freq=` to compute
  only some frequencies (memory grew as n² with all of them: about
  6 GB for 18000 samples, 30 MB with 100 frequencies). `power_to_db`
  takes `reference` and `floor` (dynamic range in dB below the
  maximum) instead of the absolute `eps`. `morlet_wavelet` takes
  `norm=`.

- `signals.fdsnws` rewritten as a subpackage, on the standard library
  only (`urllib`; `requests` is no longer used by it). `Client(datacenter,
  *, station, dataselect, event, availability, timeout, retries)`
  replaces `FDSNClient`: data centers by name (the FDSN registry of
  November 2026, with the address of each service; names without
  regard to case, former names such as `IRIS`, `ORFEUS`, `RESIF`
  accepted) or by host address, and services with non-standard
  paths. `get_waveforms(select, starttime, endtime, ...)` returns a
  `StreamCollection` (empty without data) or writes the MiniSEED
  records as received (`target=`); `metadata=True` assigns the channel
  metadata; `correct=True` corrects the response on a padded window
  (detrend, taper, zero padding, `prefilter`, `waterlevel`), applies
  the optional `highpass`/`lowpass` filter and cuts the window, so
  that the edge effects fall outside it (the old `get_waveform` cut
  the window first, filtered and deconvolved it). `chunk=` splits long
  windows; several patterns or windows are sent with POST;
  `stream_collection=` adds to an existing collection.
  `get_metadata` returns a `MetadataCollection` (levels station,
  channel, response; `text=True` for the light text format, read by
  `signals.stationtext`); `get_events` returns an `EqDatabase`;
  `get_availability` (new) returns `TimeSpan`s; `version()` (new).
  Channels are selected with the patterns of `signals.codes`, filtered
  again by the client: an empty location is requested as `--` (it
  selected every location), sets `[...]` become lists. Geographic
  constraints follow ShakeLab: `region=(lonmin, lonmax, latmin,
  latmax)`, `center=(lon, lat)`, `radius`, `depth` in km,
  `magnitude=(min, max)`. Times are sent with microseconds and real
  numbers in decimal notation. Errors raise `FdsnError` with the
  message of the server (they were logged and returned as None);
  timeouts and busy servers are retried with growing waits, other
  errors not; replies are compressed; POST requests follow 307/308
  redirects; certificates are verified with `SSL_CERT_FILE`, certifi
  or the system certificates.
- `libutils.timeN.Date` accepts ISO 8601 strings without the time
  (`2026-10-30`, midnight) or without the seconds (`2026-10-30T15:25`),
  and with a space instead of `T` between date and time (as RFC 3339
  allows).
- The SeedLink client decodes MiniSEED 2 packets with libmseed
  (cymseed3), as the other MiniSEED readers, unless
  `signals.io.USE_LIBMSEED` is False: the pure-Python decoder took
  about 6 ms per 512-byte record.
- New command `slab-fdsn` (also `python -m shakelab.signals.fdsnws`)
  with the subcommands `waveforms`, `metadata`, `events`,
  `availability` and `datacenters`.

- `signals.libio.cymseed` rewritten for cymseed3 0.2.0 (now required:
  `cymseed3>=0.2.0`). It writes MiniSEED 2 and 3 in every encoding (1,
  3, 4, 5, 10, 11) itself, without falling back to the pure-Python
  backend and without the MiniSEED 3 limit to integer encodings;
  `mswrite` also writes to binary file objects. `msread` reads paths
  through `mmap` without copies and keeps the sample types decoded by
  libmseed (float32 is no longer converted to float64; integers are
  int32, also for int16 records), with the times in nanoseconds (MiniSEED 3 keeps them); the
  invalid records skipped by libmseed are reported as `MSeedWarning`.
  With `encoding=None` libmseed chooses the encoding of each segment
  with the rule of the pure-Python backend. New tests in
  `tests/signals/libio/test_cymseed.py` (round trips, exchange with
  the pure-Python backend, MiniSEED 3 SeedLink packets).
- `COPYING` and `COPYING.LESSER` updated to the current FSF texts
  (`https` links; the license terms are unchanged).
- `signals.io` revised. `reader(source, *, list_file, format,
  metadata, stream_collection, **options)` takes `source` in place of
  `file_path`; `source` and `list_file` can be given together, and the
  lines of a list file can also be patterns or directories. Files of
  unknown format found in directories or patterns are skipped with one
  `IoWarning` (hidden files are ignored); a file given by name must
  have a known format; a missing file or a pattern without matches
  raises `FileNotFoundError`. Files without a known extension (e.g.
  the daily files of an SDS archive) or with `.asc` (DYNA or Simple
  ASCII) are recognized from their first bytes (MiniSEED 2 and 3, SAC,
  TDMS, DYNA, Simple ASCII; never pickle). `writer(data, target, *,
  format, owrite, **options)` takes `data` and `target` in place of
  `input_data` and `file_path`; `target` can be a file, a directory
  (one file per channel, or per record for SAC and DYNA) or a file
  name template with the fields of the SeedLink archives (`{net}`,
  `{sta}`, `{loc}`, `{cha}`, `{time}` with a `strftime` format,
  `{year}`, `{jday}`) and `{sid}` and `{start}`; no file is written if
  one of them exists and `owrite` is False. `writer(record, "x.sac")` now
  writes the file (it created a directory `x.sac`), and DYNA files
  (`.asc`) can be written.
  `byte_order` and `mseed_backend` are options of the format readers
  and writers; options not accepted by a format raise `TypeError`
  (`byte_order` was ignored by the libmseed backend). The arguments
  after `source` (`target` for `writer`) are keyword-only.
  `get_mseed_module` is no longer public and does not print the
  backend in use; `mseed_backend` no longer accepts booleans.
  `StreamCollection.read` and `write` take the same arguments.
- `signals.libio.mseed.mswrite`, `msrawwrite` and
  `signals.libio.cymseed.mswrite` refuse to overwrite an existing file
  unless `owrite=True`, as the other writers; `mswrite` also accepts a
  Record or a Stream.
- Metadata warnings issued while reading or assigning metadata point
  to the line of the user's code.
- `signals.libio.tdms` rewritten: `TdmsFile.read(source, scaled=True)`
  (path, bytes or binary file; files mapped in memory) and
  `TdmsFile.info()` replace `tdms_read`, `tdms_info` and
  `tdms_list_groups`; `tdmsread(source, stream_collection, group,
  scaled, rate, start, network, station, location, channel_prefix,
  dtype)` replaces `tdms_to_stream` (empty network and station codes
  by default, previously `XX` and `DAS`); `tdms_to_matrix` takes
  `group`, `rate` and `start` in place of `group_name`,
  `sampling_rate` and `start_time` (provisional, until the DAS
  containers are designed). New: channels of text, timestamps, floats
  with units and complex numbers; NI scales (linear, polynomial, sums
  and differences; other scales give a warning and the raw values);
  LabVIEW waveform properties of the channels (`wf_increment`,
  `wf_start_time`, `wf_start_offset`, `unit_string`); channel
  properties in `record.head.extra["tdms"]`.
- `signals.metadata.MetadataCollection.select` and `stations` match
  patterns code by code (`signals.codes`): a joker no longer spans
  the dots (`"*Z"` becomes `"*.*.*.*Z"`), missing trailing codes match
  anything (`"IV"` is every channel of IV) and `{A,B}` alternatives
  are accepted.
- **License**: ShakeLab is now released under the GNU Lesser General
  Public License v3.0 or later (previously AGPL v3 in the source
  headers and GPL v3 in the license file). The license texts are in
  `COPYING.LESSER` and `COPYING`.
- Python 3.10 or later is required.
- `pyproject.toml` is the single source of package metadata, version
  and dependencies; `setup.py`, `requirements.txt` and `version.txt`
  were removed. The installed version is available as
  `shakelab.__version__`.
- `libutils.timeN.Date` stores an absolute UTC instant as integer
  nanoseconds from the internal epoch `0001-01-01T00:00:00Z`; it
  supports years before 1 (proleptic Gregorian calendar), NumPy
  scalars, stricter validation, and numeric offsets on ISO 8601 output.
- `libutils.geodeticN`: vectorized distance and transform functions,
  validated `WgsPoint`, longitudes accepted in `[-180, 180)` or
  `[0, 360)`, antimeridian-safe polygons and meshes, explicit `rng`
  for random sampling, CSV and 3-D GeoJSON I/O.
- `libutils.ascii.AsciiTable` and `libutils.json` were rewritten with
  the same API; errors are reported with exceptions instead of
  printed messages.
- `libutils.utils.a_round` returns a rounded copy instead of modifying
  its input.
- `signals.Spectrum` moved from `signals.fourier` to the new module
  `signals.spectrum`; `signals.fourier` now holds only array functions.
  The constructor takes spectral values (`Spectrum(data, delta,
  nsamp)`); spectra of time series are built with
  `Spectrum.from_record`, `Spectrum.from_samples` or
  `Record.to_spectrum`. `nsamp` is stored explicitly. Removed the
  `norm` option and `set_data`/`fft`/`ifft` methods (replaced by the
  constructor, `from_samples` and `to_samples`); `resample` renamed
  `interpolate`; `filter(filt_type=...)` renamed `filter(method=...)`
  with `minphase`.
- `signals.fourier.butterworth(freq, corner, order, btype, minphase)`:
  explicit filter type instead of negative orders.
- Instrument response correction: the water level is now relative, in
  dB below the maximum of the response amplitude (default 60 dB), and
  set once for the whole response with
  `deconvolve_response(resp, waterlevel=..., method=...)` on `Record`,
  `Stream`, `StreamCollection` and `Spectrum`. The correction uses the
  complete response (all stages, digital filters included, each at its
  own sampling rate) instead of stage by stage; a subset is chosen with
  `stages=...`, e.g. `stages=("gain", "paz")` for the analog part. The
  units of the data become the input (deconvolution) or output
  (convolution) units of the response. `fourier.inverse_spectrum`
  follows the same relative definition, with the new default method
  `"water"` (amplitude clipped to the water level, phase kept).
- `signals.response` no longer depends on waveform classes: stages
  provide `transfer_function(freq, delta=None)` and stage sets the
  product over the selected stages (`ACTIVE_STAGES` replaced by the
  `stages` argument). Digital stages (FIR, digital coefficients,
  digital poles and zeros) are evaluated at their own input sampling
  rate and include the time correction declared by the datalogger
  (conventions of SEED v2.4, Appendix C). `StageFIR` renamed
  `StageCoefficients`, with `cf_type` (`DIGITAL`,
  `ANALOG (RADIANS/SECOND)`, `ANALOG (HERTZ)`) as `pz_type` in
  `StagePoleZero`. `StagePolynomial` now represents a non-linear sensor
  (`x = sum(a_k y**k)`: the input as a function of the output, as in
  SEED blockette 62 and StationXML `Polynomial`) with `evaluate`
  applied to output values; `transfer_function` gives the gain
  `1 / a_1` of a linear polynomial. It was evaluated as a rational
  function of the frequency.
  A missing channel or epoch raises `KeyError` (it printed a message
  and returned None).
- **Channel metadata**: `signals.metadata` was rewritten (the previous
  module, based on nested dictionaries, could not be imported). Channel
  epochs (`ChannelEpoch`: coordinates, burial depth in km,
  `Orientation`, sampling rate, sensor and datalogger `Equipment`,
  instrument response, station) and station epochs (`StationEpoch`)
  are held by `MetadataCollection`, read from StationXML, RESP
  (response only) or JSON with `MetadataCollection(file)` or `read`;
  `get(sid, time)` returns the epoch valid at a time, `select(sid,
  time)` a sub-collection (shell wildcards), `stations()` the station
  epochs, `validate()` the inconsistencies, `write()` a JSON file.
  `MetadataCollection` replaces `signals.response.ResponseCollection`
  and `StreamResponse`, which were removed: the response model no
  longer holds identifiers and epochs, so `StageSet(sample_rate=None)`
  has no `starttime`, `endtime` and `match`, and gains
  `to_dict`/`from_dict`. `select_response` and `select_sensitivity`
  moved to `signals.metadata`; response corrections accept stages,
  stage sets, channel epochs and metadata collections. The JSON format
  changed accordingly (stations and channel epochs). Without a time,
  `get` requires a channel with a single epoch (the stage set valid
  "now" was used before). `StageSet.append` raises `TypeError` for
  objects that are not stages (it raised `ValueError`), and indexing
  a stage set with a non-integer raises `TypeError` (it raised
  `NotImplementedError`).
- **Metadata of the records**: the source identifier and the
  description of the channel are held by `Header.meta`, a
  `ChannelEpoch` always present (empty by default), shared by the
  records of the same epoch. `Record.location`, `orientation` and
  `response` read it; assigning them (or `sid`) replaces the epoch of
  that record with an updated copy (`ChannelEpoch.replace`), so copies
  are never affected. `set_metadata(source)` on `Record`, `Stream` and
  `StreamCollection` assigns the epoch valid at the start of each
  record from a `MetadataCollection` (or a given `ChannelEpoch`), one
  copy per epoch, with a `MetadataWarning` when different metadata are
  replaced, when the declared sampling rate differs, or when a record
  extends beyond its epoch; streams and collections leave channels
  missing from the collection unchanged, with a single warning listing
  them. The response
  corrections (`deconvolve_response`, `convolve_response`,
  `remove_sensitivity`) of `Record`, `Stream`, `StreamCollection` and
  `Spectrum` use the response of the metadata when called without a
  response, and raise `ValueError` when the declared units of the data
  differ from those expected by the response (e.g. data already
  corrected). Records with different channel metadata are not joined:
  `Record.append` raises `ValueError`, `Stream.append` keeps them as
  separate records; empty metadata are compatible with any. The source
  identifier must be an FDSN code `NET.STA.LOC.CHA` (or None).
  The free dictionary of a record is `Header.extra` (it was
  `Header.meta`); free information about the channel goes in
  `ChannelEpoch.extra`. `ChannelEpoch` accepts `sid=None` (empty epoch
  of a record without identifier) and provides `empty`.
- `signals.response.StageSet.transfer_function`: poles-and-zeros and
  coefficient stages are normalized to unit amplitude at the frequency
  of the gain of the same stage, so that the stage amplitude there is
  the declared gain (SEED blockette 58, StationXML `StageGain`), as in
  evalresp. Nothing changes when the gain and normalization frequencies
  coincide and the metadata are consistent; otherwise the response
  previously differed from the declared gain (e.g. by 1.5% for
  IU.ANMO.10.BHZ, normalized at 0.1 Hz with the gain at 0.02 Hz).
- `signals.stationxml.parse_sxml` renamed `read_stationxml`; it accepts
  paths, XML text with or without declaration, bytes and open files,
  and returns a `MetadataCollection` with stations, channel epochs
  (coordinates, depth, orientation, equipment) and responses; channels
  without response are kept. `parse_response(element, sample_rate)`
  no longer takes the epoch.
  `stationxml_to_dict` returns `{"tag", "attrib", "text", "children"}`
  and keeps values as strings (codes such as `"00"` became floats).
- `signals.respfile.parse_resp` renamed `read_resp`; it accepts paths,
  RESP text, bytes and open files, and returns a `MetadataCollection`
  with one channel epoch per RESP epoch. Lines are identified by their
  `BxxxFyy` code, so RESP files of rdseed, of the Nominal Response
  Library and of evalresp are read alike. The sampling rate of an
  epoch is the output rate of the last decimation stage, as in
  evalresp.
- RESP files are recognized by `MetadataCollection.read`
  (`format="resp"`, inferred for file names starting with `RESP.` or
  ending with `.resp`).
- `signals.Header` moved to the new module `signals.header` (it
  depends only on time primitives and on `signals.metadata`); it is
  still available from `signals.base`.
- `signals.base.Header.time` accepts every format accepted by `Date`
  (strings, seconds, sequences, dictionaries) and stores its own copy,
  so later changes to the assigned `Date` no longer move the record;
  `Record.location` also accepts NumPy arrays.
- `signals.base`: contiguous records are joined when the start time is
  within half a sample of the expected one (previously 1e-6 samples),
  absorbing the time resolution of data formats.
- `signals.base`: the `tolerance` parameter is replaced by
  `merge_tolerance` (joining records: `append`, `merge`) and
  `snap_tolerance` (matching times to samples: `cut`, `extract`);
  `Stream.extract` and `StreamCollection.extract` accept both.
- `signals.base.Stream`: slicing returns a `Stream` (same source
  identifier, the stored records) instead of a list; numerical times
  in `extract` are seconds from the start of the stream (previously
  from the start of each record).
- `signals.base.Stream`: `filter`, `resample`, `taper`, `remove_mean`,
  `shift`, `integrate` and `differentiate` apply the operation to
  every record; the same methods are available on `StreamCollection`.
- `signals.base.StreamCollection`: slicing returns a collection;
  `extract` without `sid` extracts the window from every stream; `*`
  and `/` accept every response container.
- `signals.base`: a stream response is applied only to records with
  its own source identifier (previously, e.g., `collection / rc[sid]`
  silently applied one channel's response to all channels).
- `signals.base.Record.cut`/`extract` accept windows not aligned with
  the sampling grid and keep the samples inside the window.
- `signals.base.Record` operators `*` and `/` accept every response
  container (stage, stage set, stream response, response collection).
- `signals.libio.mseed` (pure-Python MiniSEED 2 backend) rewritten:
  byte order detected from each record (the `byte_order` argument
  defaults to None), float64 data (encoding 5), little-endian STEIM
  frames, record lengths from 128 to 65536 bytes, blockette 100
  (actual sampling rate), and sources given as paths, bytes or binary
  file objects. STEIM decoding is vectorized and the records of each
  channel are sorted and joined into one `Record` per contiguous
  segment before building the waveforms: reading is about 5 times
  faster for STEIM and 20-30 times for uncompressed data, and no longer
  grows quadratically with the file length. Records without waveform
  (log, detection, timing) are skipped; records with unsupported
  encodings are skipped with one `MSeedWarning`; a mismatch of the
  last STEIM sample gives a warning instead of an exception; trailing
  bytes after the last record are ignored (with a warning unless they
  are zeros). Integer samples are returned in native byte order.
- MiniSEED writing (both backends): with `encoding=None` (new default)
  the encoding follows the data type: STEIM2 for integers (STEIM1, or
  int32, when the differences between samples exceed its words), 4 for
  float32, 5 for float64. Start times keep the microseconds in
  blockette 1001 when needed.
- `signals.libio.mseed.MSRecord`: built with `MSRecord.from_bytes` or
  `MSRecord.from_shakelab` and encoded with `to_bytes`; `code` renamed
  `sid`; new `rate`, `start_ns`, `encoding`, `is_timeseries` and
  `info()`, as in the other format classes; `delta` is None for records
  without sampling.
- `signals.libio.cymseed` no longer depends on `signals.fdsnws`.
- `signals.libio.sac` rewritten: the coordinates, burial depth and
  orientation of the header (`STLA`, `STLO`, `STEL`, `STDP`, `CMPAZ`,
  `CMPINC`) become the channel metadata of the record and are written
  from it; the other defined header fields (event, picks, user fields)
  are kept in `record.head.extra["sac"]` (time markers as dates) and
  written back; header version 7 (double-precision footer) is read;
  sources and targets may be paths, bytes or binary file objects; the
  byte order is detected from the header version. `Sac` holds undefined
  fields as None and provides `read`, `write`, `from_bytes`,
  `to_bytes`, `to_shakelab` and `from_shakelab`; files that are not evenly sampled
  time series are read by `Sac` and rejected by `sacread`.
- `signals.libio.dyna` rewritten: the station coordinates and sensor
  depth become the channel metadata of the record and are written from
  it, `EVENT_ID` the event identifier, the units are declared in the
  record header (`CM/S**2`, `CM/S`, `CM`, values not converted) and the
  other header fields are kept in `record.head.extra["dyna"]` and
  written back. `dynawrite(record, target, *, fmt="%.9g",
  owrite=False)` writes the 64 header lines in
  the ESM order, computes the number of samples, duration and peak
  from the data and converts records in SI units to centimetres.
  `Dyna` reads files, contents or file objects (`Dyna.read`,
  `from_text`, `to_text`, `write`, `to_shakelab`, `from_shakelab`,
  `info`), holds empty fields as None and samples as a NumPy array,
  and reads the response and Fourier spectra (`abscissa`: periods or
  frequencies), which `dynaread` rejects.
- `signals.io`: the extension `.asc` (ESM files) selects the DYNA
  reader; `.txt` no longer does.
- `signals.io`: `"itaca"` is no longer listed as an unsupported format
  (ITACA files are DYNA files: `format="dyna"`).
- `set_metadata` warns only when the existing and the new channel
  metadata disagree on an attribute defined in both (new
  `ChannelEpoch.conflicts`), so the partial metadata read from data
  files agree with complete StationXML epochs.
- `libutils.timezones.TIMEZONE`: outdated offsets updated (e.g.
  Caracas, Amman, Damascus, Casablanca, Samoa, Minsk, Novosibirsk,
  Astana, Greenland, Asuncion) and an IANA name added to each entry.

### Added

- `Stream` operators with numbers and responses (`+ - * /`, `* /`),
  as those of `Record` and `StreamCollection`, returning new streams.
- `zero_padding`, `convolve`, `deconvolve`, `overlaps`, `duration` and
  `peak` on `Stream` and `StreamCollection`, applied to every record
  (or over the records); `write` on `Record` and `Stream`;
  `StreamCollection.common_window`, the window covered by every
  stream.

- `StreamCollection.starttime` and `endtime`: earliest start and latest
  end of the streams, as those of `Stream`.
- `summary()`, returning the text that `info()` prints, on every object
  of `signals` that describes itself: `Record`, `Stream`,
  `StreamCollection`, `Header`, `Spectrum`, `Spectrogram`,
  `ChannelEpoch`, `MetadataCollection`, `StageSet` and the format
  classes `Sac`, `MSRecord`, `Dyna`, `SimpleAscii` and `TdmsFile`.

- `signals.base.StreamCollection.select(sid, starttime, endtime, *,
  eid, duration)` and `Stream.select` return a new collection or
  stream with copies of the channels and events that match a pattern
  or a list of patterns (event identifiers with `*` and `?`), cut to
  an optional time window: the selection of `io.reader`, which now
  shares its implementation.
- `signals.io.reader(..., duration=...)`: the length of the time
  window after `starttime`, instead of `endtime` (also with
  `layout="sds"`).
- `exploration.yarray`: `slab-yarray fdd`, the frequency domain
  decomposition from the command line: processing options with the
  names of the `FDDConfig` parameters, peaks (`--peak-range`,
  `--prominence`, `--peak-count`) or given frequencies (`--modes`),
  enhanced FDD (`--efdd`, `--mac`, `--cycles`, `--duration`,
  `--levels`), table of the modes (`--modes-csv`), figures
  (`--plot-singular-values`, `--plot-mode-shape`, `--plot-mac`,
  `--plot-efdd`, also from the section `graphics` of the configuration
  file); results written, appended and read as for the beamforming.
- `exploration.yarray`: `modes_to_csv(target, modes, owrite=False)`
  writes modes with the same channels to a CSV table (frequency,
  method, singular value, MAC, blocks, damping, shape of every channel
  and its standard deviation).

- `exploration.yarray.FDD.efdd(frequencies, mac=0.8, cycles=100,
  duration=None, levels=(0.1, 0.9), ...)`: enhanced FDD (Brincker,
  Ventura and Andersen, 2001). For each mode a local spectrum with
  fixed windows (cycles of the mode or a duration; Hann, 50% overlap)
  gives the bell of lines whose vector matches the shape at the peak
  (MAC at least `mac`); its inverse transform is the free-decay
  correlation, whose extrema (logarithmic decrement) and zero
  crossings (damped period) give damping ratio and natural frequency.
  Returns `Mode` objects with `method="efdd"`, `damping` and
  `Mode.efdd` (`EFDDDetails`: local spectrum, bell, correlation,
  extrema, crossings, regression). Validated on a simulated shear
  frame (2% damping: 2.0-2.2% on average, frequencies within 0.3%).
- `graphics.yarray`: `plot_singular_values` (singular values with
  their spread and the peaks), `plot_mode_shape` (along the main
  direction of the stations, a coordinate, the height of a building
  or the station index), `plot_mac` (MAC between modes), `plot_efdd`
  (bell and fitted decay). Examples `17_fdd.py` (figure) and new
  `19_efdd.py`; guide (Sections 9, 12, 17-19) and README.
- `exploration.yarray`: `BeamformingResult.to_csv` (table of the
  maxima) and `FDDResult.to_csv` (first singular value and vector of
  every block), optional exports for spreadsheets; `slab-yarray
  --csv` (also of a `--result`) and `--no-arrays`. Monitors: `arrays`
  (arrays of the results in `output`) and `log`, a JSON Lines file
  with one line per analysis, skipped window or error (wall time,
  event, window, duration and stations, or reason).
- `exploration.yarray.FDDMonitor(config, window, stations=None,
  gaps="raise", ...)`: periodic frequency domain decomposition of the
  data of a SeedLink client, with the options and queries of the
  beamforming monitor (`result()` joins `FDDResult`). Results join only
  with the same channels: the monitor processes the stations given in
  `stations` (in that order) or those of its first result, ignores the
  others and skips the windows in which one of them is missing or, with
  the default `gaps="raise"`, has gaps; `FDDMonitor.stations`.
- `exploration.yarray`: frequency domain decomposition (FDD), new
  module `fdd`. `FDDConfig` (same frequencies and windows as
  `BeamformingConfig`, plus `subfrequencies`, `bandwidth`,
  `normalization` "none" or "coherence", `components` "vertical",
  "north", "east", "radial", "transverse" with `azimuth`,
  "horizontal", "three_component", and `vectors`);
  `FDD(array, config).process(starttime, endtime, gaps)` decomposes
  the cross-spectral matrices of every block into singular values and
  vectors (phase and sign normalized) and returns an `FDDResult`:
  `singular_values()` (geometric mean and logarithmic standard
  deviation over the blocks), `peaks(fmin, fmax, index, prominence,
  count)` (prominent maxima of a singular value), `mode(frequency,
  index)` (a `Mode`: real shape with unit norm, spread among the
  blocks, singular value, mean MAC, channels and coordinates),
  `append`, `read`, `write(append)`, `copy`, `summary`, `info`;
  `mac(a, b)` (modal assurance criterion); `FDDWarning` for
  frequencies without complete blocks. Result files hold beamforming
  or FDD results: `BeamformingResult` refuses FDD results and
  `FDDResult` beamforming results. README, guide (new Section 9,
  usage in Section 12; later sections renumbered) and example
  `17_fdd.py`.
- `signals.crossspectral.CrossSpectra`: cross-spectral matrices of a
  set of channels by frequency and block, the common input of the
  frequency domain decomposition (FDD) and of future coherence-based
  methods. `CrossSpectra.from_data(data, delta, freq, *, duration= |
  cycles=, overlap, window, windows_per_block, block_overlap,
  subfrequencies, bandwidth, scaling, channels)` averages the products
  of the Fourier coefficients over blocks of consecutive windows (fixed
  windows or a fixed number of cycles of each frequency, so the blocks
  may change with the frequency) and optionally over sub-frequencies
  equally spaced in logarithm around each frequency; `matrices(k)`,
  `times(k)` (block centres: midpoint between the first and the last
  sample, as in the beamforming), `realizations(k)`, `mean()`,
  `coherence()` (Pearson coherence scaled to the mean power of the
  channels), `decompose(k)` (eigenvalues in decreasing order and
  eigenvectors of every block), `copy`, `summary`, `info`.
- `signals.windowing` (new): division of time series into windows,
  shared by spectral averaging, spectral ratios and array processing.
  `window_size(delta, duration=... | cycles=..., frequency=...)`,
  `window_starts(nsamp, size, overlap= | step=)` (first index of every
  complete window, or of every complete block of windows),
  `segments` (the windows of an array as a read-only view, along any
  axis), `taper` (windows of `scipy.signal.get_window`, normalized to
  unit mean square or unit sum), `effective_realizations` (number of
  independent windows equivalent to overlapping tapered windows,
  Percival and Walden, 1993); the windows of a record as new records
  are given by `Record.split`.
- `signals.fourier.dft`: scaled Fourier transform at arbitrary
  frequencies (same scaling and kernel as `fft`).
- `signals.crossspectral` (new): Fourier coefficients of the windows of
  a set of channels (`coefficients`, direct at any frequency or from
  one RFFT per window, nearest bins or cubic interpolation), scaled by
  default so that their squared modulus is the one-sided PSD, and
  cross-spectral matrices averaged over windows with the variance of
  each element (`cross_spectral_matrix`); shared by array processing
  and future FDD and SPAC.
- `exploration.yarray.config`, `estimators`, `beamforming`:
  frequency-wavenumber processing of arrays (Bartlett, Capon, MUSIC;
  vertical, radial, transverse, separate three-component and Rayleigh
  three-component RTBF with signed ellipticity; empirical power
  uncertainty and coordinate uncertainty). `BeamformingConfig` with
  every parameter also given singly, with the names of the
  command-line options (`fmin`, `grid_max`, `window_length`...), a
  JSON file in the constructor with parameters replacing its values,
  `update` (validated as a whole) or assignment, `read`, `write`,
  `copy`; `spectra=True` keeps the complete spectra besides the
  maxima (`output.mode` of the August files read as `spectra`);
  enumerations accepted as strings;
  `Beamformer(array, config, cache=False).process(starttime, endtime)`;
  `BeamformingResult` with `maxima_at`, `spectrum`, `append` (results
  of successive windows), `read`/`write` (also accumulating in one
  file), stations of each block (`stations_at`), `dispersion` (median
  velocity, 16-84 % interval, mean azimuth by frequency:
  `DispersionCurve`), `density`, `info`, block times and units. The beam
  power is a power spectral density (units of the data squared per
  Hz, also for uncorrected data). Ported from the YARRAY development
  code of August 2026: same maxima on the SESAME simulation; see
  `shakelab/exploration/yarray/README.md`.
- `exploration.yarray.io`: formats of the array files (JSON with
  local coordinates, a waveform file per component and reader options,
  as the YARRAY files of August 2026; read by `ArrayData`) and of the
  result files (pickle; `BeamformingResult.read`/`write`).
- `exploration.yarray.monitor.ArrayMonitor(config, window, ...)`:
  periodic array processing of the data of the SeedLink client
  (`client.every(interval, monitor)`), in a worker thread with a short
  queue (late windows dropped and reported), callbacks `on_result` and
  `on_skip`, and queries from any thread returning copies (`status`,
  `latest`, `results`, `result`, `array`, `config`).
- Command `slab-yarray` (`python -m shakelab.exploration.yarray`):
  processing of array files or of waveform files with metadata, JSON
  configuration with command-line options replacing its values,
  results appended to a file, figures from options or from the
  section `graphics` of the configuration, plots of saved results.
- `graphics.yarray`: `plot_dispersion`, `plot_ellipticity`,
  `plot_spectrum` (power, standard error or ellipticity; wavenumber
  plane or azimuth and grid coordinates); matplotlib imported on use.
- `exploration.yarray.statistics`: density of the spectral maxima
  versus frequency (`maximum_density`, in wavenumber, log-slowness or
  log-velocity; kernel width from the grid resolution, Silverman's
  rule or fixed; uniform or power weights), with mode, median and
  quantiles (`summary`) and peaks with their prominence (`peaks`,
  `scipy.signal.find_peaks`). `graphics.yarray.plot_density`;
  `slab-yarray --plot-density`.
- `exploration.yarray.response.ArrayResponse(array or coordinates,
  coordinate_covariances, grid_max, grid_size)`: geometric response of
  an array (also expected under Gaussian coordinate uncertainty) and
  entry point of survey planning: `analyze` (main lobe, ambiguities,
  resolution/aliasing limits: `ResponseAnalysis`, with
  `velocity_limits`), `search_domain` (circular search domains),
  `performance` and `performance_sweep` (Monte Carlo performance of
  Bartlett, Capon and MUSIC for a plane wave in white noise, given by
  `wavenumber` or by `velocity` and `frequency`; LOCAL, ALIAS, OTHER
  and BOUNDARY outcomes with Wilson intervals, local errors, exact
  velocity statistics), `assess` (frequency-velocity-azimuth envelope
  with explicit criteria `min_local`, `max_alias`, `max_other`,
  `max_boundary`, `max_velocity_rmse`, `max_grid_error`, limiting
  factors and recommendations). `PerformanceConfig` (in
  `exploration.yarray.config`): configuration of the experiments with
  the mechanics of `BeamformingConfig` (single parameters `snr_db`,
  `method`, `grid_min`, `grid_max`, `grid_size`, `trials`,
  `realizations`, `seed`, levels of the classification...; JSON file,
  `update`, `copy`, `read`, `write`); `copy(**changes)` of both
  configurations returns a modified copy. Same results as the YARRAY
  code of August 2026 with the same seeds. Figures
  `plot_array_geometry`, `plot_array_response`, `plot_resolution`,
  `plot_search_domain`, `plot_velocity_limits`, `plot_performance`,
  `plot_performance_sweep`, `plot_operational`; command
  `slab-yarray response` (array file, waveforms or a text file of
  coordinates; `--grid-max` and `--grid-size` also alone).
- `exploration.yarray.config.SearchGrid`: the scale defaults to linear
  for wavenumber grids (the only spacing allowed for them), log
  otherwise.
- Examples of `exploration.yarray`, one per topic
  (`examples/exploration/yarray_01_array.py` to `yarray_16_profiling.py`:
  array data, configuration, beamforming, estimators, components, RTBF,
  transforms, uncertainty, results, density, command line (shell
  script), real time with a SeedLink client, response, performance,
  operational assessment, processing times). Guide `docs/yarray.md`
  (theory, use, limits).
- The examples are no longer run by the test suite
  (`tests/test_examples.py` removed): they are references for the
  user, written with generic file names and servers (no paths to the
  test data), to be adapted to the user's data.
- Test data of `exploration.yarray`: nine three-component stations of
  the SESAME simulation (were three), with the maxima of the August
  2026 code for every component mode.
- `exploration.yarray.ArrayMonitor`: a buffer shorter than the window
  is skipped with its duration as reason, without building the array
  (no warnings about every station at the start of an acquisition).
- `exploration.yarray` (new subpackage, under development): seismic
  array processing. `exploration.yarray.data`: `StationData`
  (immutable: records, ENU coordinates, component orientations,
  geographic position) and `ArrayData`, filled in one go or
  progressively (`ArrayData("array.json")`, `ArrayData(collection,
  ...)`, `read`, `add`, `remove`) from array files, ShakeLab waveforms
  (StreamCollection, Stream or records of any source, also the buffer
  of the SeedLink client) or stations, grouping channels by station,
  taking positions and orientations from the channel metadata (or
  explicit local coordinates and orientations), with coordinate
  uncertainties and exclusion of stations with gaps
  (`ArrayDataWarning`, or an error with `gaps="raise"`). The stations
  keep their time axis; the common window is taken at processing
  (`window`); the origin of the ENU frame is the first station added
  with a geographic position, or is given (`reference`, also in the
  array file), and is changed with `set_reference`;
  projections on any direction (vertical, horizontal, radial,
  transverse).

- `signals.spectrogram.Spectrogram`: time-frequency representation of a
  Record (`Record.spectrogram(method, **options)` or
  `Spectrogram.from_record`), with methods `"wft"`, `"cwt"` and
  `"st"`, a copy of the record header (identifier, start time, units),
  frequency and time axes, options in physical units (window in
  seconds, overlap, `fmin`, `fmax`, `nfreq`, `spacing`), `amplitude`,
  `power`, `phase`, `db()`, `cut()` by time and frequency, and the
  edges affected by the transform (`coi`, `coi_mask`).
  `spectrogram.cwt_coi`: cone of influence of the Morlet transform.

- `signals.io.read_mseed_bytes`: MiniSEED records held in memory (web
  service replies, SeedLink packets) read with the backend chosen as
  in `reader` (`mseed_backend`, `USE_LIBMSEED`).
- `signals.stationtext`: the text format of the FDSN station service
  (`read_station_text`, `is_station_text`) as a metadata format,
  `format="fdsntext"` in `MetadataCollection.read` and
  `signals.io.metadata_reader`, recognized from its header line when
  the file name does not tell the format.
  `signals.metadata.METADATA_FORMATS` lists the metadata formats.
- `detrend(kind="linear")` of `Record`, `Stream` and
  `StreamCollection`: removes the least-squares straight line
  (`"linear"`) or the mean (`"constant"`, as `remove_mean`).
- `deconvolve_response` of `Record`, `Stream` and `StreamCollection`:
  `prefilter=(f1, f2, f3, f4)`, a band-pass window with cosine
  transitions applied with the inverse response (as SAC `transfer`
  with `freqlimits`), and `padding=False`, which corrects the record
  followed by zeros (to at least twice its length) and cuts it back,
  so that the correction does not wrap around from one end to the
  other; meant for detrended and tapered records.
  `Spectrum.deconvolve_response` also takes `prefilter`.
- `signals.fourier.fast_length` (efficient transform length) and
  `signals.fourier.cosine_taper` (the prefilter window).
- `signals.io.reader`: `select` (channel patterns of
  `signals.codes`), `starttime` and `endtime` (records cut to the
  window, as `Record.cut`; metadata assigned after the selection), and
  `layout="sds"` to read SeisComP Data Structure archives opening only
  the files of the requested channels and days (and the day before).
- `signals.io.formats()`: the supported waveform formats, with their
  extensions and whether they can be read, written and recognized
  from their content.
- `is_mseed`, `is_sac`, `is_dyna`, `is_simpleascii` and `is_tdms` in
  `signals.libio`: tell whether the first bytes of a file belong to the
  format.
- `records()` of `Record`, `Stream` and `StreamCollection`: the
  stored records of any waveform container, as a list.
- `libutils.utils.warn_external`: warnings attributed to the first
  caller outside ShakeLab.
- `signals.io`: `format="pickle"` (extensions `.pkl` and `.pickle`)
  in `reader` and `writer`, to save and reload a Record, Stream or
  StreamCollection with all its metadata (trusted files only; files
  may not be readable by other versions of ShakeLab).
- `libutils.ascii.read_columns`: numeric tables of any layout (files
  of simple user programs, spreadsheet exports) into NumPy columns
  (`TextColumns`): the delimiter (tabulation, semicolon, vertical bar,
  comma or blanks), the decimal comma, the line of column names (also
  commented) and `key: value` or `key = value` lines before the table
  are recognized; dates are kept as text; tables of numbers only are
  read in one pass. `write_columns` writes them back; `read_text` and
  `write_text` read text from a path, a content or a file object and
  write it to a path or a file object (shared by the text formats).
- `signals.libio.ascii.asciiread` and `asciiwrite`: waveforms from and
  to text tables. The parameters (`rate`, `delta`, `start`, `sid`,
  `network`, `station`, `location`, `units`) can be arguments or
  `key: value` lines of the file, with the same names and common
  synonyms; arguments take precedence over the file, and the file over
  what is derived from a column of times (seconds or dates). Only the
  samples and the sampling interval are required. Without a line of
  names the columns are named with `columns` (None skips a column);
  without a column of times the times follow from the start time and
  the sampling interval. Available in `io` as `format="ascii"` and for
  the extension `.csv`.
- `signals.libio.simpleascii`: reader and writer of the Simple ASCII
  time series format of EarthScope (`mseed2ascii`): sample lists
  (`SLIST`, one or more columns) and time-sample pairs (`TSPAIR`),
  several segments and channels per file, integer, floating-point and
  text segments (`SimpleAscii`, `simpleasciiread`, `simpleasciiwrite`,
  `simpleasciirawread`, `simpleasciirawwrite`).
  Files are written as by `mseed2ascii`, with the sampling rate written
  exactly. Available in `io.reader` and `io.writer` as
  `format="simpleascii"`.
- `signals.seedlink`: new SeedLink client (package replacing the
  former `signals.seedlink` module). `Client` speaks SeedLink 4 and
  3.1 (negotiated from `HELLO`, or chosen with `protocol=`), selects
  channels with `NET.STA.LOC.CHA` patterns (`*`, `?`, `[...]`; lists
  accepted), and delivers records to a buffer (`set_buffer`,
  unlimited or circular with `max_duration`) and to callbacks
  (`on_record`, `every` on wall-clock or data time, `on_event` for
  connections, gaps and overlaps). It runs blocking (`run`) or in a
  background thread (`start`, `stop`, `wait`, `get_data` for a
  thread-safe copy of the buffer), in real time or dial-up mode
  (`fetch=True`), with optional time windows (`start`, `end`); it
  reconnects after network failures and resumes every station from
  its next packet, discarding repeated packets; `metadata=` assigns
  channel metadata to the records as they arrive. `seedlink.read`
  collects a duration or a time window in one call. MiniSEED 3
  packets (SeedLink 4) are decoded with cymseed3.
  `Client.set_archive` appends the records, as received, to MiniSEED
  files named by a template (`{net}`, `{sta}`, `{loc}`, `{cha}`, and
  with `rotate` in seconds or `"10min"`, `"1h"`, `"1d"` the interval
  fields `{time}`, `{year}`, `{jday}`), or in the SeisComP Data
  Structure (`layout="sds"`); `state_file=` saves the last sequence
  number of each station so that a new client resumes where the
  previous one stopped. `seedlink.archive` archives continuously and
  `seedlink.records` iterates over the records as they arrive.
  `Client.select` also accepts `{A,B}` alternatives, a file of
  patterns (`file=`) and a `MetadataCollection` (its channels valid
  now); `Client.stations()` and `Client.streams()` list what the
  server offers (streams with the time span held); `Client.status()`
  and `Client.info()` report latency, packets, gaps and overlaps per
  channel. Command-line client `slab-seedlink` (also
  `python -m shakelab.signals.seedlink`) with the subcommands `info`,
  `monitor`, `get` and `archive`.
- `signals.codes`: source identifier patterns matched code by code
  (`*`, `?`, `[...]`, `{A,B}` alternatives, missing trailing codes
  match anything), shared by the channel selections of the library.
- `signals.io.metadata_reader(source, *, list_file, format)`: reads
  channel metadata (StationXML, RESP, JSON) from a file, a wildcard
  pattern, a directory, a sequence of them or a list file into one
  `MetadataCollection`.
  `io.reader(..., metadata=...)` and `StreamCollection.read(...,
  metadata=...)` assign the metadata (a collection, a channel epoch, or
  files read with `metadata_reader`) to the records read; records already
  in a given collection are not modified.
- `signals.base`: `MERGE_TOLERANCE` (0.5 samples, used when joining
  records) and `SNAP_TOLERANCE` (snapping times to samples);
  `Record(units=...)`;
  `Record.time_axis(reference=date)` for seconds relative to any date.
- `signals.fourier`: `fft`/`ifft` with the `delta * DFT` scaling,
  `smooth` (Gaussian in log-frequency and Konno-Ohmachi windows, at the
  input or at chosen frequencies), `smooth_amplitude` and
  `smooth_amplitude_phase`; `inverse_spectrum` moved here from
  `signals.response`. `Spectrum.logsmooth` gains `method`, `bandwidth`
  and `phase`.
- `signals.response.select_response` (response applicable to a channel
  and time), `StageSet.input_units`/`output_units`,
  `Spectrum.convolve_response`/`deconvolve_response`. Poles and zeros
  given in Hz (StationXML `LAPLACE (HERTZ)`) are supported.
- `signals.response`: `Sensitivity` (overall sensitivity, read from
  StationXML `InstrumentSensitivity`), `select_sensitivity` and
  `remove_sensitivity` on `Record`, `Stream`, `StreamCollection` and
  `Spectrum`; digital poles and zeros (`DIGITAL (Z-TRANSFORM)`) and
  analog coefficients;
  `StageResponseList` (amplitude and phase tables); `StageUnsupported`
  (elements of unknown type raise an error when used);
  `StageSet.validate()` (gains, sensitivity, normalization, units,
  decimation chain, FIR symmetry); `ResponseWarning`; `same_units`.
- `signals.respfile`: transfer function types (blockettes 53 and 54),
  denominators of blockette 54, response lists (55), decimation and
  time correction (57), overall sensitivity (58 of stage 0), FIR
  filters with symmetry (61), polynomials (62, stage 0 as
  `instrument_polynomial`), generic responses and response references
  (56, 60) as `StageUnsupported`; continued blockettes are merged;
  `parse_resp_time` for SEED times, also truncated.
- `signals.response.expand_fir_symmetry`, shared by the StationXML and
  RESP readers.
- `signals.stationxml`: reading of `Coefficients`, `ResponseList`,
  `InstrumentSensitivity`, `InstrumentPolynomial` and `Decimation`;
  `iter_channels`.
- `examples/`: runnable examples organized by subpackage, run by the
  test suite; first example: instrument response correction of the
  IV.MODE records compared with the ESM accelerations.
- `libutils.xml`: reading of XML documents from any source with
  namespaces removed (`read_xml`), conversion to dictionaries
  (`to_dict`), `find_text`, `find_float`.
- `signals.circular.CircularStream` (experimental): time-limited
  buffer of waveform blocks for real-time acquisition, used by
  `StreamCollection(max_duration=...)`. It copies appended records and
  refuses block-by-block processing.
- `docs/conventions.md` (library-wide conventions) and
  `docs/development.md` (development and architecture guidelines,
  version 2.1), replacing the former Word document; the normative
  conventions, previously an appendix of the guidelines, are now in
  `docs/conventions.md`.
- `libutils.timeN.Date`: Unix time conversions (`from_unix`,
  `to_unix` and nanosecond variants), `replace`, `nanosecond`,
  `is_set`.
- `libutils.timezones`: `utc_offset` and `offset_string` (daylight
  saving time through the standard-library `zoneinfo`),
  `format_offset`, `find_timezone`.
- `libutils.ascii.AsciiTable`: quoted fields, `add_row`, `to_array`,
  `unique`, `filter`, `select`, `sort`.
- `libutils.json`: `write_str`, `JsonParseError` with line and column,
  `NaN`/`Infinity` support, `allow_comments`, `float_format`,
  `sort_keys`, `inline_numbers`, `allow_nan`.
- `libutils.utils.pick`.
- Test suite for all `libutils` modules; continuous integration with
  GitHub Actions on Linux and macOS, Python 3.10 to 3.14.

### Fixed

- `signals.seedlink`: `{time}` without a format in the template of an
  archive wrote the `str` of a `datetime` in the file names
  (`MODE.2026-11-05 08:00:00+00:00.mseed`, with a blank and colons); it
  is now written as `{start}` (`MODE.20261105T080000.mseed`), as in
  `signals.io.writer`.
- `signals.io.reader` failed on text tables without a start time
  (`ValueError: all records must have a start time`, from sorting the
  records); streams with records without a time are now left in the
  order read.
- `signals.io.reader`: a `.asc` file that is not DYNA (nor any format
  recognized from its content) was read as DYNA, so that in a folder it
  stopped the whole reading with `not a DYNA file`; it is now of
  unknown format (skipped with an `IoWarning` in folders and patterns,
  `ValueError` asking for `format` when named). The errors of a file
  that cannot be read or whose records cannot join their channel
  (e.g. `records have incompatible sampling intervals`) start with its
  path.
- `Stream.psd` (and `StreamCollection.psd`) averaged the windows of
  records overlapping in time, e.g. the acceleration, velocity and
  displacement of a channel read together, with too many degrees of
  freedom; such streams, and streams of several records without a
  time, now raise `ValueError`.

- `ChannelEpoch.to_dict` (and the JSON files of metadata) dropped a
  response without stages, e.g. with a sensitivity only, since a
  `StageSet` became a sequence.
- `signals.response.StageSet`: iterating over a response
  (`for stage in response`, `list(response)`) gave nothing, silently.
- `epoch in metadata` with a `MetadataCollection` raised
  `TypeError: unhashable type`.

- Use the `RectangularRupture.vertices` property when recording source
  provenance; supply required GMPE width in the point-mode trace test.

- `Record.overlaps` with a window starting after the record (or ending
  before it) and the other bound open returns False; it raised
  "endtime precedes starttime".
- `signals.io.reader`: a valid file without waveforms (a DYNA response
  or Fourier spectrum, a SAC spectrum or x-y file) found in a folder or
  pattern stopped the whole reading with `ValueError`; such files are
  now skipped with one `IoWarning`, as files of unknown format. Named
  explicitly, they raise `NotWaveformError` (new in
  `signals.libio.common`, a subclass of `ValueError`, raised by
  `Sac.to_shakelab`, `Dyna.to_shakelab`, `sacread` and `dynaread`).
- `signals.base.StreamCollection`: the docstrings of `merge` (records
  are copied), `sort` (`reverse`) and `write` (fields of the file name
  templates) were wrong.
- `signals.codes.parse_sid_pattern` (and every selection: `io.reader`,
  `MetadataCollection.select`, `fdsnws`, `seedlink`): a set that is not
  closed (`"HN[Z"`), empty or nested was taken literally and selected
  nothing without error; it now raises a `ValueError`, as unbalanced
  braces do.
- `signals.fdsnws`: service addresses without a host (`"http://"`) or
  with an invalid port were accepted and failed only at the first
  request; they are rejected when the client is created.
- `signals.seedlink.Client`: the records of an unlimited buffer were
  the objects passed to the `on_record` callbacks, so that a callback
  changing a record changed the buffer; the buffer now keeps copies,
  as the circular buffer does.
- `signals.fdsnws.Client.get_waveforms` with `correct=True` or filters:
  the taper of the margins was applied to the ends of the received
  records, so that where the server had no data in a margin (a window
  at the start of the data, a gap) it fell inside the window and
  attenuated it (peak acceleration of IV.MODE..HNZ four times too
  small, without warning). The taper now covers only the part of the
  records outside the window, never less than 10 samples
  (`TAPER_MINIMUM`, needed to smooth the step that the correction
  would amplify), and records without the whole margin are reported in
  one `FdsnWarning`.
- `signals.libio.sac`: the sampling interval of version-6 files, a
  32-bit float, was read as such (0.01 s as 0.009999999776 s), so that
  a record read from SAC could not be joined with the same channel
  read from MiniSEED and its end time moved by a few microseconds. The
  record now gets the decimal value with the fewest significant
  digits, as interval or as rate, that has the same 32-bit
  representation (0.01 for 100 Hz, 1/3 for 3 Hz).
- `signals.response.StageResponse.from_json` could not read the
  complex poles and zeros written by `to_json` (`TypeError`).
- `exploration.yarray.ArrayMonitor` skipped every window of the
  circular buffer of the SeedLink client ("no station covers the time
  window"): the packets were never joined (see `Client.get_data` and
  `ArrayData` above).
- `signals.seedlink.Client.run` with a past `end` (dial-up) stopped as
  soon as the channels received so far had reached the end, losing the
  stations or channels that a server sends later; it now waits for the
  end of the transfer (or 10 s without packets).
- `signals.libio.mseed`: a sampling interval stored in single
  precision (e.g. the SAC `DELTA` 0.00875 of 800/7 Hz) could not be
  written; rates within a relative 1e-7 of a 16-bit fraction are
  written as that fraction.
- `graphics.yarray`: axis labels in metres (rad/m, m/s, East/North in
  m) instead of "rad per unit" and labels without units.
- Example `yarray_12_realtime.py`: reports the skipped windows
  (`on_skip`) and the connection events.

- `signals.libio.sac`: a file whose STLA/STLO are not geographic
  coordinates (e.g. local coordinates in metres) could not be read
  (the location raised a ValueError); the location is now ignored with
  a `SacWarning` and the values are kept in `head.extra["sac"]`.
- `signals.spectrogram.wft_transform` rejected the windows given as a
  tuple (e.g. `("tukey", 0.25)`), as documented.
- `signals.spectrogram.cwt_transform` used `numpy.core` (deprecated in
  NumPy 2) and shifted the coefficients by half a sample for series of
  even length.

- `seismicity.quakeml.parse_quakeml` treated QuakeML text without an
  XML declaration as a file name, and failed on `Path` objects.
- `signals.libio.mseed`: a negative sampling-rate multiplier gave a
  negative rate (it multiplied by 1/m instead of dividing by |m|); the
  time correction of the fixed header was ignored when not yet applied;
  the microseconds of blockette 1001 were read without sign and
  ignored; files written by libmseed in little-endian order, with
  float64 data, text or detection records could not be read; writing
  floating-point data failed with the default encoding.
- `signals.libio.sac`: the milliseconds of the reference time
  (`NZMSEC`) were read as tenths of milliseconds and the begin time `B`
  was ignored, so start times were wrong for most files written by
  other programs; undefined codes appeared as `-12345` in the source
  identifier and the location code (`KHOLE`) was ignored; writing
  failed for records without source identifier.
- `signals.libio.cymseed`: input files were not closed; codes padded
  with spaces by libmseed (e.g. channel `Z`) gave source identifiers
  with trailing spaces.
- `signals.base.Record.resample`: Fourier resampling produced a
  sampling interval different from the declared one; linear
  interpolation could assign the last value to a time beyond the end
  of the data.
- `signals.fourier.butterworth` failed with NumPy 2 (`np.complex_`)
  and returned |H|^2 instead of |H| (-6 dB at the corner); for odd
  orders it was infinite at the corner and negative above it. The
  minimum-phase option now gives the causal analog response.
- `signals.Spectrum`: the constructor with an array failed; `resample`
  used a missing attribute; `filter` ignored unknown types; the header
  copied from a record held a full copy of the record; `logsmooth`
  averaged the wrapped phase. `site.soil.Model1D.soil_response`, which
  failed through the constructor, works again.
- `signals.base.Record.shift` failed on complex data; `filter`
  rejected NumPy integer orders.
- `signals.response`: reading a response file failed with the default
  file type; reading JSON with a `coefficients` stage raised
  `NameError`, and several epochs of one channel were dropped; the
  poles-and-zeros response modified the stage when zeros were missing.
- `signals.libio.dyna`: the header was assumed to have 64 lines; ESM
  3.0 files write `DATABASE_VERSION` and `HEADER_FORMAT` on one line
  (63 lines), so the first sample was lost and the series was shifted
  by one sampling interval; the two fields are now separated.
- `signals.libio.tdms`: `io.reader` could not read TDMS files (it
  called a missing function); timestamps of big-endian files were
  read with seconds and fractions swapped; a text channel shifted the
  numeric channels written after it in the same segment; segments
  with less data than declared put values in the wrong channel or
  failed; interleaved channels of different widths could not be read;
  the sampling rate and start time of LabVIEW waveforms (channel
  properties) were ignored.
- `signals.libio.dyna`: the milliseconds of the start time were lost
  on writing, writing failed for NumPy data and for velocity and
  displacement, empty fields were filled with blank lines, and `None`
  values were read as text.
- `signals.respfile`: the zeros of poles-and-zeros stages were never
  read (e.g. the response of a velocity sensor lacked the factor
  `s**2`); all channels and epochs of a file were merged into one
  epoch; truncated SEED times (e.g. `1998,299,20`) and `No Ending Time`
  were replaced by the current time; the overall sensitivity was read
  as a stage; the frequency of the gains was set to 1 Hz; transfer
  function types and units were ignored.
- `signals.response.StagePoleZero`: a stage without poles raised
  `ValueError`; SEED and StationXML allow it (e.g. a pure gain).
- `signals.stationxml`: `Coefficients` stages were skipped, so the
  output units of the response were lost; `FIR` elements were read as
  a unit filter (`NumeratorCoefficient` ignored) and symmetric filters
  were not expanded; digital poles and zeros were evaluated as analog;
  `ResponseList` stages were dropped without notice; a channel without
  response raised `AttributeError`; joining lines could merge words of
  multi-line texts.
- `signals.base.Stream.append` stored the caller's record and extended
  it in place when later records were merged, so the caller's record
  silently changed; it also overwrote its source identifier. The
  stream now stores a copy.
- `signals.base.Stream`: NumPy integers are accepted as indices;
  `True`/`False` are no longer taken as positions 1 and 0.
- `signals.base.Header.location`: a `(longitude, latitude)` sequence
  was stored with longitude and latitude swapped.
- `seismicity.catalogue` hypocentre: longitude and latitude were
  swapped, and the depth in km was used as an elevation in metres; the
  elevation is now `-1000 * depth_km`.
- Run-time data files (GMPE coefficients, web interface assets) were
  missing from non-editable installations.
- `libutils.utils.cast_value` and `is_empty` failed on NumPy arrays;
  `serialize_ndarray` did not convert NumPy integer scalars.
- `libutils.ascii.AsciiTable.write`, `rename_key` and `concatenate`
  always failed; reading a file with unnamed columns misaligned the
  values.
- `libutils.json` could write invalid JSON (unescaped backslashes,
  newlines and control characters, `nan`, tuples) and did not decode
  all JSON escapes.
- `libutils.timeN`: ISO 8601 formatting with zero precision, rounding
  to 60 seconds, `now()` resolution and hashing of equal dates.

### Deprecated

- `libutils.utils.slice`: use `pick` (the old name shadows the
  built-in `slice`).

### Removed

- `exploration.ambientnoise.split_window` and `split_record`: replaced
  by `signals.windowing.window_starts` and `Record.split` (argument
  `overlap` instead of `overlapping`).
- `signals.fdsnws.FDSNClient`, `FDSNCode`, `get_mseed_module` and
  `get_fdsn_data_center_registry` (replaced by `Client`, the patterns
  of `signals.codes` and `datacenters(refresh=True)`, which verifies
  the certificate of the registry).
- The `shakelab.cli` package (the `fdsnws` subcommand always failed,
  and `convert` only wrote a placeholder file) and the `scripts`
  folder (`shakelab`, `fdsnclient.py` and a leftover
  `waveform.mseed`): replaced by `slab-fdsn`.
- `signals.libio.pickutils` (`write_to_pickle`, `read_from_pickle`),
  replaced by `format="pickle"` in `signals.io`; the module configured
  the logging of the whole application when imported.
- `signals.libio.ascii.read_ascii`, replaced by `asciiread` (the
  sampling interval given as `dt` was lost and tab-separated files
  could not be read).
- `libutils.time`, replaced by `libutils.timeN`.
- `libutils.geodetic`, replaced by `libutils.geodeticN` (note the
  `(longitude, latitude)` argument order of `WgsPoint`).
- `libutils.timeN` aliases `MSEC`, `HSEC`, `DSEC`, `YDAYS`.
- `signals.Header`: `location` (constructor argument and attribute)
  and `response`; they are part of the channel metadata
  (`Record.location`, `Record.response`, `Header.meta`).
- `signals.response`: `convolve_record`/`deconvolve_record` of stages
  and stage sets, `to_spectrum` and `response_function` of stages
  (use `transfer_function` and the `*_response` methods of the data
  classes), and `response.inverse_spectrum` (see
  `fourier.inverse_spectrum`).
- Unused dependency `shapely`.
- `signals.libio.mseed`: `MSRecord.append`, `MSRecord.read`/`write`
  on `ByteStream` objects (replaced by `from_bytes`/`to_bytes`) and
  the `ByteStream` arguments of the module functions; the module no
  longer uses `signals.binutils`.
- `signals.binutils` (`ByteStream`): no longer used; binary formats
  are read with `struct.unpack_from` on a `memoryview` and
  `numpy.frombuffer`, as in `signals.libio.mseed`.
- `signals.seedlink` module (`Client` prototype, `RingBuffer`): replaced
  by the `signals.seedlink` package.

### Security

- `signals.io.reader` opens a pickle file only when it is named or
  when `format="pickle"` is given; in folders and patterns pickle files
  are skipped with an `IoWarning`. They were read by their extension,
  so reading a folder of data could run the code of a pickle file
  found in it.
