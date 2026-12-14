# Signals development checkpoint

[ShakeLab documentation](../README.md) › [Status](../STATUS.md) › Signals

Updated: 2026-12-14.

## Scope and baseline

Consolidation of the public API of `shakelab.signals` (conventions in
[DEVELOPMENT.md, section 17](../DEVELOPMENT.md#17-public-api)), one
group of inconsistencies at a time, each decided by the maintainer
before the code changes.

| Item | Value |
| --- | --- |
| Branch | `feature/signals-review`, from develop; used by the maintainer with Claude only, integrated into develop and master after review |
| Last code revision | the commit that records this checkpoint (group 7c, optional dependency on seismicity and `Record.contiguous`) |
| Previous code revisions | [7d512aa](https://github.com/shakelab/shakelab/commit/7d512aa) (group 7b), [2a2258c](https://github.com/shakelab/shakelab/commit/2a2258c) (group 7a), [966b205](https://github.com/shakelab/shakelab/commit/966b205) (group 6c), [6dc5e54](https://github.com/shakelab/shakelab/commit/6dc5e54) (group 6b), [9e8c249](https://github.com/shakelab/shakelab/commit/9e8c249) (group 6a), [3e6f371](https://github.com/shakelab/shakelab/commit/3e6f371) (group 5), [f7bc6e4](https://github.com/shakelab/shakelab/commit/f7bc6e4) (group 4c), [d5f3d27](https://github.com/shakelab/shakelab/commit/d5f3d27) and [2208296](https://github.com/shakelab/shakelab/commit/2208296) (group 4b-ii), [9b32e77](https://github.com/shakelab/shakelab/commit/9b32e77) (group 4b-i), [e2ffca9](https://github.com/shakelab/shakelab/commit/e2ffca9) (group 4a), [4835b2db](https://github.com/shakelab/shakelab/commit/4835b2d) (group 3b), [94c151c3](https://github.com/shakelab/shakelab/commit/94c151c) (group 3a), [e7dc3963](https://github.com/shakelab/shakelab/commit/e7dc396) (block 3·0, defects), on top of [bde17b3b](https://github.com/shakelab/shakelab/commit/bde17b3beba9b6b5d19a8c9fe8fc70288ce29b69) (develop, 2026-12-10); [2d77cde2](https://github.com/shakelab/shakelab/commit/2d77cde2c1eedf2a7aec42dda36fd3fb89724fbc) (group 2, block 2d) |

## Implemented

- Group 0, defects: SAC sampling interval stored in float32, response
  stages read from JSON with complex values, tapering of FDSN
  requests, files without waveforms in folders and patterns, among
  others.
- Group 1, cross-cutting conventions: time windows, server addresses,
  return values of in-place methods, existing target files
  ([c6f5039](https://github.com/shakelab/shakelab/commit/c6f5039),
  [53391a4](https://github.com/shakelab/shakelab/commit/53391a4)).
- Group 2, containers (`base.py`): indexing and `select` in memory
  ([f7aa686](https://github.com/shakelab/shakelab/commit/f7aa686)),
  `cut`/`extract` and `duration`
  ([6a15042](https://github.com/shakelab/shakelab/commit/6a15042)),
  singular identifiers, `summary()`/`info()`, causal filters and
  correlation lags
  ([2f4d626](https://github.com/shakelab/shakelab/commit/2f4d626)),
  operators on signals, methods at every container level and appending
  collections ([2d77cde](https://github.com/shakelab/shakelab/commit/2d77cde)).
- Group 3, block 3·0, defects found by a review of the remaining work
  (2026-12-10): `io.reader` opens pickle files only when named or with
  `format="pickle"` (in folders and patterns they ran their code when
  read); `StageSet` is a sequence of its stages (iteration was
  silently empty, an integer gave only the first stage of a stage
  number) and `get_stage(n)` returns all the stages of a number;
  `in` of `MetadataCollection` takes an epoch (it raised `TypeError`)
  ([e7dc396](https://github.com/shakelab/shakelab/commit/e7dc396)).
- Group 3a, `MetadataCollection` as the other collections: `write`
  with `target` and `owrite`, `select` and `stations` with a time
  window and lists of patterns, slices as collections, `append` of
  collections (`extend` removed), `summary()` grouped by station
  ([94c151c](https://github.com/shakelab/shakelab/commit/94c151c)).
- Group 3b, responses and epochs: stages to and from JSON as the other
  objects (`to_dict` with the stage type, classmethods `from_dict` and
  `from_json`, `to_json` with `owrite`); one primitive per family of
  transfer functions (`paz_`, `analog_`, `digital_transfer_function`,
  the last used by `StageCoefficients`; `fir_transfer_function`
  removed); `overlaps` of epochs with a time window; a response
  without stages kept by `ChannelEpoch.to_dict` (lost since 3·0). Kept
  by decision: `ChannelEpoch.replace` shares the response and the
  station, `set_metadata` raises on a record and warns on streams and
  collections (both documented).
- Group 4a, filters and deconvolution: `Spectrum.filter` applies the
  digital filter of `Record.filter` (`|H|^2` with zero phase, `H`
  causal; it applied the analog `|H|`, -3 dB instead of -6 dB, and a
  different band-pass), designed once in
  `fourier.butterworth_sos`/`butterworth_response`, with the same
  validation of the corners; `method="sharp"` refuses `causal=True`;
  the options of `filter` are passed by name at every level;
  `deconvolve` is a regularized spectral deconvolution
  (`inverse_spectrum`, `waterlevel` and `method` by name) returning
  None, and `/` with a record or a sequence deconvolves (the exact
  polynomial division diverged with noise).
- Group 4b-i, the `Spectrum` object: operators as on records (`+ -`
  with numbers and spectra on the same axis, `* /` with responses;
  NumPy numbers keep the spectrum, NumPy functions raise);
  `Record.from_spectrum` a classmethod that builds a record (it
  replaced an existing one, from any object with `to_record`);
  `logsmooth` renamed `smooth`, options by name and an option of the
  other kernel an error (it was ignored), also in `fourier.smooth`;
  integer indices only (slices returned arrays); `summary()` in the
  form of the record line. Tests added for the container methods
  `convolve_response`, `remove_sensitivity`, reflected operators and
  `StreamCollection.write`.
- Group 4b-ii, windows: `split(duration, *, overlap)` on records,
  streams and collections returns the windows as a stream (a
  collection of streams), replacing `windowing.split_record`, which
  returned a list; `windowing` keeps the array primitives used by
  YARRAY and no longer imports `base`.
- Group 4b-ii, collection of spectra: `SpectrumCollection`, a sequence
  of spectra (channels, windows) with indexing, `select`, the
  processing methods and operators of `Spectrum`, and statistics
  across the spectra of one channel (`mean` of amplitude, power or
  complex values, arithmetic or geometric; `std`, `median`,
  `percentile`); `to_spectrum` on streams and collections;
  `Spectrum.power`.
- Group 4c, time-frequency and cross-spectra: `Spectrogram.cut` in
  place and `extract` returning a copy, with the time rules of records
  (`inplace` removed, `duration`, bounds of one kind, `fmin`/`fmax` by
  name); `cwt_transform` and `st_transform` return `(freq, time,
  coeff)` as `wft_transform`; `st_transform` warns when requested
  frequencies merge on the DFT grid (silent before); `summary()` of
  spectrograms in the form of the record line;
  `CrossSpectra.from_collection` for synchronized stream collections.
  Spectrograms stay record by record (no collection, by design).
- Group 5, power spectral density: new module `signals.psd`.
  `Record.psd(duration, *, overlap=0.5, window="hann",
  detrend="constant")` and `Stream.psd` return a `PSD` (Welch's method
  on the windows of `split` and the mean power of their spectra,
  normalized for the taper and the one-sided density; the windows of
  all the records of a stream averaged together), with the effective
  number of windows, degrees of freedom and chi-square confidence
  intervals; `StreamCollection.psd` returns a `PSDCollection`, one PSD
  per channel (channels without a complete window left out with a
  warning). The `"psd"` scalings of `wft_transform` and `CrossSpectra`
  are unchanged and give the same values (documented and tested).
- Group 6a, input and output, defects and reading: `io.reader` reads
  text tables without a start time (sorting the records failed);
  a `.asc` file that is not recognized is of unknown format (it was
  read as DYNA and stopped the reading of a folder), and the errors of
  a file start with its path; `io.reader` warns, once per call, when
  records of a channel from different files overlap with different
  samples (the quantities of an ESM event folder); `Stream.psd`
  refuses records overlapping in time (it averaged them, with too many
  degrees of freedom). MiniSEED byte order detected record by record
  by both backends (`byte_order` removed from `msread` and
  `read_mseed_bytes`, kept by the raw functions); empty codes of
  `tdmsread` default to None; in file name templates `{time}` without
  a format is written as `{start}`, and the error for records starting
  in the same second suggests fractions of a second
  ([9e8c249](https://github.com/shakelab/shakelab/commit/9e8c249)).
- Group 6b, format classes and functions of `libio`: the data before
  the file and every other argument by name in all the readers and
  writers (the rule of `io.writer`, written in DEVELOPMENT.md section
  17, which only `msrawwrite` followed), `reclen` everywhere; format
  classes with the dictionary `header` (`Sac.head` renamed) and built
  from the header and the data; `read` and `write` only on the
  classes of a whole file, the parts of a file (Simple ASCII segments,
  MiniSEED records) read and written by the raw functions
  (`simpleasciirawread`, `simpleasciirawwrite` added);
  `MSRecord.to_bytes` returns bytes
  ([6dc5e54](https://github.com/shakelab/shakelab/commit/6dc5e54)).
- Group 6c, recognition and table of formats: text tables that
  describe themselves (a column of times, or the sampling rate or
  interval in the file) are recognized from their content with any
  extension (`libio.ascii.is_ascii`, tried last); `io` imports the
  format modules statically and keeps them in its table (the two
  dynamic imports of the architecture audit), with only the libmseed
  backend imported when first used and a clear error without
  `cymseed3`; a test checks the table. Group 6 is closed
  ([966b205](https://github.com/shakelab/shakelab/commit/966b205)).
- Group 7a, SeedLink: `{time}` without a format in the templates of
  the archives is written as `{start}` (the file names had the `str`
  of a `datetime`, with a blank and colons); the templates have the
  fields of `io.writer` with the same values (`{sid}` and `{start}`
  added, the time fields giving the start of the data of the file: the
  rotation interval there, the record in `io.writer`), computed by the
  same function; the client methods take their options by name only
  (`set_buffer`, `set_archive`, `on_record`, `every`, and `Archive`),
  and the destination of an archive is `target`; `read`, `records` and
  `archive` accept the connection options `keepalive` and `reconnect`;
  the guide describes `client.buffer` as the buffer as stored (one
  record per packet when circular) and `get_data` as the joined copy
  ([2a2258c](https://github.com/shakelab/shakelab/commit/2a2258c)).
- Group 7b, FDSN and SeedLink results: `seedlink.read`,
  `get_waveforms` and `get_metadata` return their results sorted as
  `io.reader` does (with the same function for the streams), whatever
  the order of the server or of arrival: `seedlink.read` kept the
  order of arrival, and `get_metadata` the order of the reply, so that
  StationXML and text gave different orders; `seedlink.read` accepts
  `stream_collection` as the other readers of waveforms; `slab-fdsn`
  has the options of the library that it lacked (geography for
  `metadata`, `--minradius`, `--minimumlength`, `--longestonly`,
  `--retries`). Written in DEVELOPMENT.md section 17: the order of the
  results, `stream_collection` for the readers of waveforms, and
  `target` only where the reply of a service is a file format (none
  for the availability spans, by decision)
  ([7d512aa](https://github.com/shakelab/shakelab/commit/7d512aa)).
- Group 7c, dependencies: `shakelab.seismicity` is a declared optional
  dependency of `shakelab.signals`, imported only by
  `fdsnws.Client.get_events`, before the request, with an
  `ImportError` that suggests `target` where it is missing; a test
  checks that no other module of `signals` imports it and that
  importing every module leaves it unloaded (an adapter in
  `seismicity` may follow its review). `Record.contiguous` is the
  public contract that replaces the private helper `_compatible_meta`
  in the SeedLink client and in the array data of YARRAY (each had its
  own copy of the rule of contiguity). Group 7 is closed.

User-visible changes and migration guidance are in the
[changelog](../../CHANGELOG.md) (Unreleased). The guides of
[`docs/signals/`](signals.md) describe the current behavior.

Known limitations carried to later groups: the PSD has Welch's method
only, without response methods, smoothing or statistics of the window
periodograms; `circular` is experimental.

## Verification

- Group 7c, before the commit: full `tests/` in the Linux container
  (with cymseed3 0.2.1), 3283 passed, 5 subtests passed (3271 on
  7d512aa); `tests/signals` with `python -X dev -W
  error::ResourceWarning` shows only the five known failures; the 11
  new regression tests fail on 7d512aa (the test of the imports of
  `seismicity` passes there too: it guards a rule that the code
  already followed). Guide examples (`waveforms.md`, `fdsnws.md`,
  `seedlink.md`) run by the checking scripts. Maintainer local suite
  (macOS, Python 3.14, with cymseed3): 3283 passed, 5 subtests passed.
- 2a2258c (group 7a): GitHub Actions run
  [49398078156](https://github.com/shakelab/shakelab/actions/runs/49398078156),
  7/11 jobs passed (Linux with Python 3.10 to 3.14, macOS with Python
  3.11, `shakescenario`); macOS with Python 3.10 and 3.12 to 3.14
  cancelled because no runner was acquired. 7d512aa (group 7b) is
  pushed with this commit.
- Group 7b, before the commit: full `tests/` in the Linux container
  (with cymseed3 0.2.1), 3271 passed, 5 subtests passed (3267 on
  2a2258c); `tests/signals` with `python -X dev -W
  error::ResourceWarning` shows only the five known failures; the 4
  new tests fail on 2a2258c. Guide examples (`fdsnws.md`,
  `seedlink.md`) run by the checking scripts; the outputs of the
  sorted results mutated back to the old order make them fail.
  Maintainer local suite (macOS, Python 3.14, with cymseed3): 3271
  passed, 5 subtests passed.
- Group 7a, before the commit: full `tests/` in the Linux container
  (with cymseed3 0.2.1), 3267 passed, 5 subtests passed (3256 on
  966b205); `tests/signals` with `python -X dev -W
  error::ResourceWarning` shows only the five known failures; the 10
  new tests fail on 966b205. Guide examples (`seedlink.md`, `io.md`)
  run by the checking scripts; a mutated example (a template with
  `{start}` without `rotate`) makes the script fail. Maintainer local
  suite (macOS, Python 3.14, with cymseed3): 3267 passed, 5 subtests
  passed.
- 966b205 (group 6c, with 6dc5e54 of group 6b): GitHub Actions run
  [49386724900](https://github.com/shakelab/shakelab/actions/runs/49386724900),
  9/11 jobs passed (Linux with Python 3.10 to 3.14, macOS with Python
  3.12 to 3.14, `shakescenario`); macOS with Python 3.10 and 3.11
  cancelled because no runner was acquired.
- Group 6c, before the commit: full `tests/` in the Linux container
  (with cymseed3), 3256 passed; `tests/signals` with `python -X dev -W
  error::ResourceWarning` shows only the five known failures; the 2
  new tests and the adapted test of the signatures fail on 6dc5e54
  (the test module cannot even be imported without `is_ascii`; with
  the new `ascii.py` and the previous `io.py`, the three fail); the
  recognition of tables tried on every file of `tests/`: only the two
  Simple ASCII files with time-sample pairs match, and they are
  recognized as Simple ASCII first. Guide examples (`io.md`,
  `waveforms.md`, `spectral.md`) run by the checking scripts.
  Maintainer local suite (macOS, Python 3.14, with cymseed3): 3256
  passed, 5 subtests passed.
- Group 6b, before the commit: full `tests/` in the Linux container,
  now with cymseed3 0.2.1 (installed from PyPI, so that the libmseed
  backend and its tests run: 3247 passed on 9e8c249, as the
  maintainer suite), 3254 passed; the same with the Python backend
  only (`nolibmseed`); `tests/signals` with `python -X dev -W
  error::ResourceWarning` shows only the five known failures; the 7 new
  tests fail on 9e8c249 (the existing tests changed only the order of
  the arguments and the new names). Guide examples (`io.md`,
  `waveforms.md`, `spectral.md`, `response.md`, `fdsnws.md`,
  `seedlink.md`) run by the checking scripts. Also fixed: a race in
  the YARRAY test `test_within_the_seedlink_client` (the test called
  the monitor again before its worker thread had taken the first
  window, which was then dropped from the main thread); reproduced by
  delaying the worker, as in the failure of CI run 49321015121 below.
  Maintainer local suite (macOS, Python 3.14, with cymseed3):
  3254 passed, 5 subtests passed.
- 9e8c249 (group 6a): GitHub Actions run
  [49321015121](https://github.com/shakelab/shakelab/actions/runs/49321015121),
  9/11 jobs passed; macOS with Python 3.11 failed in the YARRAY test
  above (timing of the test), macOS with Python 3.14 cancelled because
  no runner was acquired.
- Group 6a, before the commit: full `tests/` in the Linux container
  (as below), 3144 passed and 35 skipped; `tests/signals` with
  `python -X dev -W error::ResourceWarning` shows only the five known
  failures; the 11 new or changed tests that check the changes fail on
  3e6f371. The SDS archive of the tests no longer has overlapping
  records with different samples (the day records start at 00:01:00,
  after the minute stored in the file of the previous day), which the
  new warning reported. Guide examples (`io.md`, `spectral.md`,
  `waveforms.md`) run by the checking scripts. Maintainer local suite
  (macOS, Python 3.14, with cymseed3): 3247 passed, 5 subtests passed.
- 3e6f371 (group 5): GitHub Actions run
  [49307763234](https://github.com/shakelab/shakelab/actions/runs/49307763234),
  7/11 jobs passed (Linux with Python 3.10 to 3.14, macOS with Python
  3.10, `shakescenario`); macOS with Python 3.11 to 3.14 cancelled
  because no runner was acquired.
- Group 5, before the commit: full `tests/` in the Linux container
  (as below), 3137 passed and 35 skipped; `tests/signals` with
  `python -X dev -W error::ResourceWarning` shows only the five known
  failures (sockets of the SeedLink protocol tests); the 22 new tests
  fail on f7bc6e4 (no `psd` module). Scientific checks: `psd` against
  `scipy.signal.welch` with four tapers, overlaps and trends
  (densities within 1e-10), white noise (`2 sigma^2 delta` within 1%),
  Parseval's relation, coverage of the 95% intervals on 150 white-noise
  series (0.95 within 0.01), equality with the diagonal of
  `CrossSpectra` and the averaged `wft_transform`. The Welch figure of
  `spectral.md` is regenerated with the new interface and the 95%
  interval. Maintainer local suite (macOS, Python 3.14, with
  cymseed3): 3240 passed.
- f7bc6e4 (group 4c): GitHub Actions run
  [48889757883](https://github.com/shakelab/shakelab/actions/runs/48889757883),
  11/11 jobs passed.
- Group 4c, before the commit: full `tests/` in the Linux container
  (as below), 3114 passed and 35 skipped; the 23 new or changed tests
  that check the changes fail on d5f3d27; the figures of `spectral.md`
  with spectrograms and cross-spectra regenerate identical.
  Maintainer local suite (macOS, Python 3.14, with cymseed3): 3217
  passed.
- Group 4b-ii, collection of spectra, before the commit: full `tests/`
  in the Linux container (as below), 3110 passed and 35 skipped; the
  10 new tests fail on the previous commit (windows). Maintainer local
  suite (macOS, Python 3.14, with cymseed3): 3213 passed. GitHub
  Actions run
  [48883945442](https://github.com/shakelab/shakelab/actions/runs/48883945442)
  on d5f3d27 (with 2208296): 11/11 jobs passed.
- Group 4b-ii, windows (previous commit): full `tests/` in the Linux
  container, 3100 passed and 35 skipped; the 3 new tests fail on
  9b32e77. Maintainer local suite: run on the following commit, which
  contains this one.
- 9b32e77 (group 4b-i, with e2ffca9): GitHub Actions run
  [48877921516](https://github.com/shakelab/shakelab/actions/runs/48877921516),
  11/11 jobs passed.
- Group 4b-i, before the commit: full `tests/` in the Linux container
  (as below), 3099 passed and 35 skipped; the 15 new or changed tests
  that check the changes fail on e2ffca9 (the tests of the container
  methods passed already); the smoothing figure of `spectral.md`
  regenerates identical. Maintainer local suite (macOS, Python 3.14,
  with cymseed3): 3202 passed.
- e2ffca9 (group 4a): maintainer local suite 3191 passed (with
  cymseed3); pushed with 9b32e77 (CI above).
- Group 4a, before the commit: full `tests/` in a Linux container
  (Python 3.13, NumPy 2.5, SciPy 1.18; pure-Python MiniSEED backend,
  without cymseed3), 3088 passed and 35 skipped; the 17 new or changed
  tests that check the changes fail on 4835b2db. Scientific checks:
  `Spectrum.filter` against `Record.filter` on white noise (equal
  within 1e-13 away from the edges); deconvolution of noisy full
  convolutions against the known input (rms error of the order of the
  noise, where the exact division reached 1e72).
- 4835b2db (group 3b): GitHub Actions run
  [48664168932](https://github.com/shakelab/shakelab/actions/runs/48664168932),
  11/11 jobs passed.
- Group 3b, before the commit: full `tests/` in a Linux container
  (Python 3.13, NumPy 2.5, SciPy 1.18; pure-Python MiniSEED backend,
  without cymseed3), 3073 passed and 35 skipped; the 13 new or changed
  tests fail on 94c151c3. Maintainer local suite (macOS, Python 3.14):
  3176 passed (with cymseed3), 5 subtests passed.
- 94c151c3 (group 3a): container 3067 passed and 35 skipped, the 8 new
  or changed tests fail on e7dc3963; maintainer local suite 3170
  passed (with cymseed3).
- e7dc3963 (block 3·0): container 3062 passed and 35 skipped, the 6
  new regression tests fail on bde17b3b; maintainer local suite 3165
  passed (with cymseed3); GitHub Actions run
  [48653485312](https://github.com/shakelab/shakelab/actions/runs/48653485312),
  9/11 jobs passed, macOS with Python 3.11 and 3.14 cancelled because
  no runner was acquired.
- bde17b3b: GitHub Actions run
  [48612226749](https://github.com/shakelab/shakelab/actions/runs/48612226749)
  on this branch, 10/11 jobs passed; macOS with Python 3.14 was
  cancelled because no runner was acquired.
- 2d77cde2: GitHub Actions run
  [46732986769](https://github.com/shakelab/shakelab/actions/runs/46732986769),
  10/10 jobs passed (Linux and macOS, Python 3.10 to 3.14), inspected
  on 2026-12-01. The runs of the same commit on master, develop and
  this branch passed 9/10 jobs; macOS with Python 3.11 was cancelled
  because no runner was acquired.
- Maintainer local reports (macOS): full suite 2658 passed with
  Python 3.14 on the same changes before they were rebased
  (2026-11-18);
  `tests/signals` passed after the rebase (2026-12-01, count not
  recorded); full suite 2936 passed on the documentation integration
  f09a1bfb (see [STATUS.md](../STATUS.md)).
- Guide examples were run with checking scripts kept outside the
  repository.
- The blocks up to 3b change interfaces, not scientific algorithms;
  the scientific tests keep their cited references. Block 4a changes
  the filter of spectra and the deconvolution between signals,
  checked as above against the record filter and synthetic data;
  blocks 4b-i, 4b-ii and 4c change interfaces only (4c adds a
  warning to the Stockwell transform, with unchanged results). Group 5
  adds an estimate, checked against an independent implementation
  (`scipy.signal.welch`) and against exact results on synthetic noise.

## Pending and next action

1. **Next bounded action**: closing of the review of `signals`:
   `wavenumber.py` (no `__all__`, no tests), the two `Added` headings
   of the changelog, examples of `examples/signals/`, a final check of
   the guides and of their test counts; then integration into develop
   and master. The pickle format stays until a native format with
   metadata exists.
