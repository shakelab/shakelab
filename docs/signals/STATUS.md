# Signals development checkpoint

[ShakeLab documentation](../README.md) › [Status](../STATUS.md) › Signals

Updated: 2026-12-01.

## Scope and baseline

Consolidation of the public API of `shakelab.signals` (conventions in
[DEVELOPMENT.md, section 17](../DEVELOPMENT.md#17-public-api)), one
group of inconsistencies at a time, each decided by the maintainer
before the code changes.

| Item | Value |
| --- | --- |
| Branch | `feature/signals-review`, from develop; used by the maintainer with Claude only, integrated into develop and master after review |
| Last code revision | [2d77cde2](https://github.com/shakelab/shakelab/commit/2d77cde2c1eedf2a7aec42dda36fd3fb89724fbc) (group 2, block 2d) |
| Branch head at this checkpoint | [55028000](https://github.com/shakelab/shakelab/commit/55028000a8b548f21b414a05d6000f6eec17d293), documentation only after 2d77cde2 |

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

User-visible changes and migration guidance are in the
[changelog](../../CHANGELOG.md) (Unreleased). The guides of
[`docs/signals/`](signals.md) describe the current behavior.

Known limitations carried to later groups: the zero-phase
`Record.filter` has amplitude |H|² while `Spectrum.filter` with the
same arguments has |H|; `Record.deconvolve` is the exact polynomial
division (unstable), so `/` with a signal is refused; `to_spectrum`
and `spectrogram` exist only on records; `circular` is experimental.

## Verification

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
- These blocks change interfaces, not scientific algorithms; the
  scientific tests keep their cited references. CI of 55028000 was
  queued at inspection.

## Pending and next action

1. Group 3, metadata and response: `MetadataCollection.write`
   (`target`, `owrite`), indexing of `MetadataCollection`,
   `select(sid, time)` as an instant, `StageSet` indexing,
   `from_dict`/`from_json` and the JSON format of response stages,
   copies of `ChannelEpoch`, errors of `set_metadata`, content of the
   metadata summaries. **Next bounded action**: present the current
   behavior and the alternatives to the maintainer.
2. Group 4, spectra and time-frequency (filters, spectral
   deconvolution between signals, collections of spectra).
3. Group 5, power spectral density with an object interface.
4. Group 6, input and output (`libio`, `io`), including the findings
   of the [architecture audit](../ARCHITECTURE_AUDIT.md): the pickle
   format (trusted files only) in `io`, the two dynamic imports of
   format modules, `wavenumber.py` without `__all__`.
5. Group 7, FDSN and SeedLink, including the event methods of
   `fdsnws` that import `seismicity`.
6. Cross-domain: YARRAY uses the private helper `_compatible_meta`;
   define a public contract if needed.
7. Changelog: the Unreleased section has two `Added` headings, to be
   merged.
