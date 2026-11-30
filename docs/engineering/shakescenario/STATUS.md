# ShakeScenario development checkpoint

[ShakeLab documentation](../../README.md) ›
[Status](../../STATUS.md) › ShakeScenario

Updated: 2026-11-30.

## Remote baseline

Code commit [991e7c51](https://github.com/shakelab/shakelab/commit/991e7c51372f8e978de0e4259e9ad1a9f6348c0a)
was present in both develop and master at inspection. Recent commits
add optional
ShakeMap/IMT attachment uploads, binary submit framing, client and
CLI interfaces, documentation and tests; the final commit allows
bounded server processing time after transfer.

See the [application README](../../../shakelab/engineering/shakescenario/README.md)
and [WebUI blueprint](../../../shakelab/engineering/shakescenario/webui/docs/ui_blueprint.md).
The application delegates scientific computation to the engineering
library.

## Verification and next action

Earlier local reports indicated successful upload and end-to-end
testing. Exact logs, tested revision and environments were not
independently checked for this checkpoint. No tests were rerun here.

Inspect any other local work and reconcile it with the remote
baseline before resuming. Verify an end-to-end scenario, including
uploaded products, with the intended model and configuration.
Review WebUI behavior and interfaces next, then deployment scripts.
Use a dedicated feature branch; do not mix these changes with the
documentation-only increment. Record actual test commands and results.

## Next application milestone (handover)

The maintainer chose to pause the broad architecture work after
[the target design proposal](../../ARCHITECTURE_TARGET.md) and complete
ShakeScenario independently. The code baseline remains 991e7c51;
verify remote HEAD and any local WebUI/deployment work at resumption.
The documentation/audit branches are not yet integrated into develop.
Read the checkpoint and proposal from the audit branch if needed;
do not assume they are already present on a feature branch.

Suggested scope, in order:

1. Verify the actual end-to-end server/client workflow, including
   optional ShakeMap/IMT uploads, with the intended scenario model;
   check scientific results against agreed references if discrepancies
   remain. Inspect existing logs before repeating completed work.
2. Review and complete the WebUI against its existing blueprint and
   implemented API/REST endpoints. Confirm run listing/selection,
   event metadata, damage layers, asset details, run status, outputs,
   errors and submission behavior where implemented or in scope.
3. Harmonize CLI/configuration and prepare reproducible server/WebUI
   installation, service and upgrade instructions/scripts. Check
   local and intended deployment environments, not only unit tests.
4. Execute regression and integration checks; record versions,
   commands, actual results and remaining operational limitations.

This is a proposed completion checklist, not evidence that these
features are missing or complete. Confirm the scope against current
code and the maintainer's priorities. Retain the current scientific
interfaces and application layout; no PEP 420 migration, shared model
redesign or repository extraction is required for this milestone.

## Completion increment 1a: server job lifecycle

Branch: `feature/shakescenario-completion`; base: `4858e9af`.
The maintainer confirmed the local baseline checks before implementation;
the exact local test count/output was not supplied.

This increment serializes worker claiming, cancellation and deletion;
rejects deletion of nonterminal jobs and reset during active work;
prevents canceled workers from claiming reused IDs after reset; and
publishes terminal status after database metadata. Tests cover active
jobs, cancellation, stale worker generations and purge errors.

Verification: source diff reviewed; regression execution pending on the
maintainer's checkout. No new test pass is claimed. Recovery of stale
active jobs after a server crash and filesystem/SQLite crash atomicity
remain open; reset without purge retains its existing directory collision
limitation. Next: verify this increment, then delegate WebUI deletion to
the server and use authoritative job status in the archive.
