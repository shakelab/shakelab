# ShakeLab development checkpoint

[ShakeLab documentation](README.md) › Status

Updated: 2026-11-30. This is the initial documentation checkpoint.
It records the inspected remote baseline, not a new scientific validation.

## Inspected baseline

| Item | Value |
| --- | --- |
| Repository | shakelab/shakelab |
| Code baseline | [991e7c51](https://github.com/shakelab/shakelab/commit/991e7c51372f8e978de0e4259e9ad1a9f6348c0a) |
| Remote develop and master | Both at the code baseline when inspected |
| Package version at baseline | 0.0.2 (alpha) |
| Documentation work | docs/development-infrastructure |
| Tests in this increment | Not run; documentation-only changes |

Remote branch comparison against the baseline (2026-11-30):

| Branch | Head | Ahead | Behind | Notes |
| --- | --- | ---: | ---: | --- |
| c-develop | 2f4d626f | 0 | 50 | Already incorporated |
| a-develop | f5e6e037 | 1 | 75 | Location development not incorporated |
| fas_modelling | c227e479 | 1 | 275 | Historical spectral inversion work |

Do not delete or merge these branches based on this summary.
The developer confirmed one local clone was clean and synchronized;
other clones and unpushed modifications were not inspected.

## Active work

- [ShakeScenario](engineering/shakescenario/STATUS.md): transfer support
  present in baseline; resume verification and WebUI work separately.
- [Location](location/STATUS.md): recover and review the separate
  branch against current scientific and API contracts.
- Documentation infrastructure: review this reorganization, check
  references and agree on integration; then audit actual dependencies.

## Evidence and checkpoint policy

A checkpoint identifies a code commit, branch, implemented scope,
verification actually performed, pending checks, limitations and the
next bounded step. Distinguish implemented, locally tested, CI-tested
and independently scientifically validated. Link to logs, references,
issues and commits when available. Archive or remove superseded detail
rather than accumulating an indefinite chronological transcript.
Never treat a conversational report as independent verification.

The new packaging layout, maturity labels and AI adapters are planned
or proposed, not implemented. See [ROADMAP.md](ROADMAP.md).
