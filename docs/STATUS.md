# ShakeLab development checkpoint

[ShakeLab documentation](README.md) › Status

Updated: 2026-11-30. This records the inspected remote baseline and
documentation review, not a new scientific validation.

## Inspected baseline

| Item | Value |
| --- | --- |
| Repository | shakelab/shakelab |
| Code baseline | [991e7c51](https://github.com/shakelab/shakelab/commit/991e7c51372f8e978de0e4259e9ad1a9f6348c0a) |
| Remote develop and master | Both at the code baseline when inspected |
| Package version at baseline | 0.0.2 (alpha) |
| Documentation work | docs/development-infrastructure |
| Previous reviewed documentation commit | [cc9e63bd](https://github.com/shakelab/shakelab/commit/cc9e63bd0c10f7905e4060ae41bb0cecfc667398) |
| CI on that commit | [10/10 jobs passed](https://github.com/shakelab/shakelab/actions/runs/46386880245), Linux/macOS, Python 3.10–3.14 |
| Documentation baseline | [57763f2b](https://github.com/shakelab/shakelab/commit/57763f2b28e9e992ade99c250d4b7cd6627c065c) |
| CI on documentation baseline | [Passed](https://github.com/shakelab/shakelab/actions/runs/46392977562) |
| Local regression (developer report) | 2924 passed, 5 subtests passed, 63.30 s; clean git diff --check |
| Architecture audit | Full static scan at 192eae36, zero parse errors; review at d8ab9a9a |
| Target design | [Proposal](ARCHITECTURE_TARGET.md) drafted; decisions and runtime checks pending |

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

- [ShakeScenario](engineering/shakescenario/STATUS.md): immediate next
  development priority, on a separate feature branch. Complete WebUI,
  operational verification and deployment tooling without requiring
  architectural migration.
- [Location](location/STATUS.md): recover and review the separate
  branch against current scientific and API contracts.
- Documentation infrastructure: local regression and CI confirmed;
  integration into develop remains pending explicit approval.
- [Architecture audit](ARCHITECTURE_AUDIT.md): static scan and targeted
  source review complete for the inspected baseline. Remaining runtime,
  API, resource and packaging checks are open.
- [Target architecture](ARCHITECTURE_TARGET.md): proposed ownership and
  dependency policy, shared medium/event/unit contracts and migration
  sequence. Pause this work for the ShakeScenario milestone. Review
  open decisions before updating normative documents or restructuring.
  No scientific code or packaging changes in the target-design increment.

## Evidence and checkpoint policy

A checkpoint identifies a code commit, branch, implemented scope,
verification actually performed, pending checks, limitations and the
next bounded step. Distinguish implemented, locally tested, CI-tested
and independently scientifically validated. Link to logs, references,
issues and commits when available. Archive or remove superseded detail
rather than accumulating an indefinite chronological transcript.
Never treat a conversational report as independent verification.

Use a compact structure for active domain checkpoints:

- scope, branch and exact code revision (or explicitly unknown);
- implemented behavior and known limitations;
- verification evidence: command, platform, result, log or CI link,
  and whether reported or independently inspected;
- pending checks, blockers and next bounded action.

A checkpoint is a dated observation. Refresh it after a meaningful
increment; do not copy all commit history, complete test logs or open
issue details. The top-level status links domain records rather than
repeating them. In parallel work, keep changes scoped to the affected
checkpoint and reconcile conflicting baselines before integration.
When no active handover is needed, archive durable decisions in ADRs
and use Git history for superseded checkpoints.

The new packaging layout, maturity labels and AI adapters are planned
or proposed, not implemented. See [ROADMAP.md](ROADMAP.md).
