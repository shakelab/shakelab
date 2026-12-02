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

Verification: source diff reviewed; the maintainer reported all tests
passed after the published lifecycle commit `30214f8b`. Exact commands,
counts and logs were not supplied. Recovery of stale active jobs after
a server crash and filesystem/SQLite crash atomicity remain open; reset
without purge retains its existing directory collision limitation.

## Completion increment 1b: canonical WebUI deletion

Base: `30214f8b`. The REST DELETE route validates canonical run IDs
and delegates to the TCP client with purge enabled. The filesystem
repository no longer has a deletion method. Structured TCP error codes
distinguish active and unknown jobs without parsing error strings;
the existing response envelope and RuntimeError compatibility are
preserved. The WebUI returns HTTP 409, 404, 400, 503 or 502 as appropriate.
Historical filesystem-only runs cannot be deleted through this route.
An unconfirmed deletion must not be retried automatically.

Verification: the maintainer reported all checks passed on
`aed01f9b`, including an empty git diff --check result. Exact test
counts and logs were not supplied.

## Completion increment 1c: authoritative job status

Base: `aed01f9b`. Archive and detail use TCP registry state for
registered jobs and retain historical filesystem-only inspection.
Registry lookup failure is explicit; missing manifest no longer
implies completed. The archive includes registered jobs without run
directories. Status provenance, registry membership and directory
availability are exposed; deletion controls require a verified
terminal job. GET of an unknown TCP job now returns JOB_NOT_FOUND.

Verification: the maintainer reported all Python tests passed on
`749f503a`; JavaScript syntax verification was not performed because
Node.js was not installed. Exact counts and logs were not supplied.
Registry listing uses offset pagination and is not an atomic snapshot.
Server and WebUI must share a run root.

## Completion increment 1d: service availability

Base: `749f503a`. Distinct WebUI, calculation server and archive
indicators use the existing REST endpoints. The server endpoint
validates the TCP ping identity, API version and protocol. A failed
WebUI request does not establish calculation service status. The
archive can remain readable without the calculation service; new
scenario controls require verified availability. Service checks occur
at startup and manual refresh; no periodic polling is introduced.

Verification: static review; Python and optional Node.js regression
tests await local execution. Node.js is a development-only tool, not
an application dependency. Browser/operational verification is still
required. Next: REST run and artifact path validation (increment 1e).
Automatic recovery of interrupted jobs remains open.

## Completion increment 1e: REST artifact robustness

Base: `d91e37c4`. The maintainer reported six Node.js service tests
passed (78.7 ms); no Python result for 1d was explicitly supplied.
Run ID validation applies to all REST run routes. Artifact paths,
metadata, model geometry and logs are confined to trusted roots;
symlink descendants are rejected. Required missing results return
404, invalid or unsafe artifacts 422. Optional absent logs and empty
layer inventories remain valid. Historical asset lists are supported.
Tests and browser verification remain pending. Path validation is not
race-proof against hostile local filesystem writers. Scientific schema
validation, HTML escaping, crash recovery and refresh remain separate
work. Next: verify this checkpoint and proceed to submission.

Verification update: the maintainer confirmed all checks passed on
`a83649a6` (including the application regression and Node tests as
requested; exact Python counts and logs not supplied). Increment 1
is locally regression-verified. Browser and deployment checks remain.

## Completion increment 2a: canonical scenario submission

Base: `a83649a6`. The WebUI adapter delegates to the existing
ShakeScenarioClient.submit_scenario() method, removing duplicated
TCP payload assembly and depth conversion. The REST field depth
remains in kilometres, positive down, and maps to depth_km.
The current form, required fields and HTTP response are unchanged.
Tests exercise the adapter directly and compare persisted requests
from the REST route and the canonical Python client through the real
TCP handler with worker execution suppressed.

Verification: static review; new tests await local execution.
Next: increment 2b, input validation and event metadata. No changes
to the scientific core, server protocol or deployment configuration.

Verification update: the maintainer confirmed the 2a tests passed on
`fc097095` (exact counts and logs not supplied).

## Completion increments 2b–2d: event and source configuration

Combined with maintainer approval. Form and REST validation distinguish
missing values from zero, normalize timezone-aware origin time to UTC,
allow optional label/event ID/time and expose focal angles, geometry
selection and expandable rupture controls. Model selection remains
explicit; signed depth is retained for compatibility with the canonical
client. Source validation reuses the canonical validators; model-dependent
geometry completeness and scaling remain resolved by the server. Detail
shows submitted source overrides and event ID, not resolved geometry.
Basic HTML escaping was added for shared display values and model options.

Verification: static review; new Python and Node tests and manual browser
inspection pending. No scientific core or TCP protocol changes. Next:
2e–2f, product upload and submission feedback (including duplicate-submit
protection). Full frontend escaping and real-model checks remain open.

Verification update: the maintainer confirmed tests passed on
`17fa0983` and approved the initial visual form layout.

## Completion increment 2d bis: automatic finite source workflow

Model-level finite geometry with configured scaling is the preferred
operational setup; no global scientific defaults were introduced.
The opt-in models.list capability metadata describes each provider
without loading exposure, and the WebUI distinguishes automatic from
explicit geometry. The model selector precedes source settings.
Explicit expert length and width derive area and ratio when omitted;
other inherited constraints remain active. Completed-run detail groups
resolved source snapshots from the existing trace. Configuration
recipe documented; actual NEI configuration is external and unchanged.
Static review only; Python/Node/browser tests pending. Next: 2e–2f.

## Shared documentation integration (2026-12-01)

The shared baseline includes the reconciled development documentation
and the signals v2.13 API update (2d77cde2). The maintainer reported
2936 passing tests and five subtests in 62.75 s on integration commit
f09a1bfb; this is not a regression result for the ShakeScenario merge.
The shared validation evidence is recorded in [STATUS.md](../../STATUS.md).
The application-specific history and implementation from 3fff20e8
are preserved. Run the application and full Python regressions and
Node.js WebUI tests before resuming increment 2e–2f.

Verification update: the maintainer reported the complete local
regression on 0ab1b992: python -m pytest -q returned 3085 passed and
5 subtests passed in 63.91 s; node --test
tests/engineering/shakescenario/webui/*.cjs returned 15/15 passed
in 95.776125 ms. Working tree clean and git diff --check develop...HEAD
empty. This validates the shared documentation merge and the prior
application changes, not the subsequent upload increment. CI queued
at inspection (run 46737993570).

## Completion increments 2e–2f: product upload and submission feedback

Base: 0ab1b992. The WebUI supports one optional IMT JSON or ShakeMap ZIP
in multipart/form-data using the existing canonical TCP client.
Model capabilities constrain the available upload choices; the server
validates actual model/provider compatibility and scientific inputs.
Flask enforces a bounded HTTP body and temporary-file size, rejects
malformed multipart requests and cleans staging on failure or success.
The previous JSON contract is retained. The browser guards duplicate
in-flight submissions, displays acceptance separately from completion,
closes the modal on confirmed acceptance and requests the new run.
Ambiguous failures require archive inspection; no automatic retry.

Verification: static source review; new HTTP, real TCP integration and
Node tests await maintainer execution. No scientific core or protocol
changes. Real-model uploads, browser verification and deployment
timeout/body-limit settings remain pending. Next: verify this
increment, then increment 3 (job refresh and operational WebUI).


## Completion increments 3a–3b: model-dependent source inputs

Base: 5b1f17d8. The maintainer confirmed the full local Python and
Node regressions at this checkpoint (exact counts not supplied).
Provider capabilities now expose the GMPE's native requirement
declarations and candidate source inputs for each geometry mode.
The form selects the scenario model first and aggregates relevant
event inputs across potentially used GMPE providers. Model defaults
are displayed, never silently copied into the event. Inactive and
import-only providers do not add source inputs. Unknown numerical
source parameters can be displayed dynamically. Geometry overrides
remain advanced; hidden values are omitted from submission and
model changes clear source/product overrides. Older capability
responses retain the previous generic form.

Input guidance is advisory: conditional scaling and per-asset runtime
overrides remain the responsibility of the scientific resolver.
No claim of full preflight validation is made. Next: server-side
preflight with real provider/asset resolution and real-model checks.
Model inspection and immutable model identity/provenance precede any
administrative ZIP import/archive functionality; no model mutation
endpoint is introduced in this increment.

Verification: source review and new regression tests, local execution
and browser verification pending. No changes to scientific algorithms,
model format or submission protocol.


## Completion increment 3c: source preflight and confirmed rejection

Base: 0f5bf035. The maintainer confirmed the full local Python and Node
regressions (counts not supplied). Submission now loads the selected
model and validates the event and the source context for each distinct
GMPE provider/assignment override combination in the actual exposure.
The canonical provider resolves the rupture and checks required rupture
parameters and distance availability at a representative site. No IMT
or impact calculation is performed. Product uploads reuse the loaded
model and are staged/validated before job publication. The job lifecycle
lock protects publication, not model loading or source resolution.

Confirmed invalid events, model loading failures and source-context
rejections use structured TCP codes and HTTP 422 in the WebUI. No job
is registered for these failures; the form remains open. Connection
failures retain the unconfirmed-submission guidance. Existing successful
submission payloads and transport framing are unchanged.

Limitations: this is not full site, IMT, fragility or product coverage
validation. Models are reloaded at execution, so external model edits
can invalidate a previously accepted request; immutable model identity
remains planned. Ordinary submissions now load the model before
acceptance, which may increase latency on large models. Real-model
performance and browser behavior remain to be measured.

Verification: static review, new Python/Node tests pending maintainer
execution. Next: operational browser/real-model checks, job refresh
and archive/results completion. Model administration remains deferred.


## Completion increments 4a–4b: refresh and result selection

Base: 4aca9c28. The maintainer confirmed the full local Python and Node
regressions for 3c (exact counts not supplied). Automatic refresh uses
a 30 s idle / 5 s active cadence with visible-tab and submission guards.
The archive retains its last successful snapshot on refresh failure;
selection and map viewport are not reset by unchanged polling. Explicit
selection and layer request generations discard obsolete responses.
Only completed runs request result artifacts; failures remain visible
without disabling unrelated panels. Result download controls reflect
successful reads, Report stays disabled, and top-ten asset rows focus
matching mapped features. Missing numeric values are distinguished
from zero; asset labels use canonical names when available.

Verification: source review and new frontend regression tests, local
suite execution and browser verification pending. Polling still reads
the full archive; pagination, additional filters, aggregate impact
summary and CSV remain follow-up work. Scientific algorithms and
server protocol unchanged. Next: finish archive/results presentation
and model provenance before administrative model import.


## Completion increments 4c–4d: archive navigation and impact exports

Base: 0a2a6158. The maintainer confirmed the full Python and Node
regressions for 4a–4b (counts not supplied). Archive pagination
(10/20/50 rows, default 20), exact model and inclusive UTC origin-date
filters operate locally on the full sorted archive. Filter/refresh
preserve the selected detail; page bounds are clamped after deletion.
The aggregate impact panel loads the canonical summary independently
of map and asset requests, preserving model-specific damage states.
New REST routes expose impact-summary and all-asset CSV. CSV includes
available state counts, probabilities, IMTs and provider metadata;
missing numeric values remain empty, and formula-like text is escaped.
Canonical JSON remains unchanged. Historical runs without summary
files retain access to other artifacts. The top-ten/map D4+D5 metric
remains unchanged; generic damage-layer selection is future work.

Verification: targeted JavaScript checks and new API/Node regressions;
full local execution and browser review pending. Pagination is
client-side and does not reduce registry or filesystem query costs.
Next: model inspection, stable model identity and run geometry
provenance (5–6), then safe administrative model import/archive.


## Completion increments 5–6: read-only models and run provenance

Base: 780f63b0. The maintainer confirmed the full Python and Node
regressions for 4c–4d (counts not supplied). The model inspector is
available through TCP models.inspect, shakeclient models inspect,
REST and the WebUI. SHA-256 local-bundle fingerprints include relative
file names and content digests; symbolic links/special files are
rejected. New submissions record server-owned revision metadata in
the resolved request and final manifest. Persistent bundle changes
between preflight and calculation are rejected or fail the job.
Geometry alone is snapshotted per run and verified on read; new runs
without geometry use asset points. Legacy geometry fallback remains
explicitly unverified. No model import, replacement or deletion is
introduced.

Limitations: hashing scans all bundle files twice at submission and
twice at calculation (and twice on explicit inspection); performance
on large real models is not yet measured. External files, installed
code and environment are not fingerprinted. Concurrent local writers
are unsupported; this is change detection, not a filesystem
transaction or a guarantee of replay. Geometry adds per-run storage.
Full local tests and browser checks pending; new tests cover identity,
mutation detection, geometry snapshot/fallback and read-only inspection.
Next: decide deployment/admin trust boundary and enforce immutable
installed revisions before ZIP import/archive (7), then deployment (8).


## Completion increment 7: opt-in model administration

Base: efa8bb5a. The initial confirmation of 5–6 was subsequently
corrected by the maintainer's full test logs: 3110 passed, 8 failed,
5 subtests passed; Node 34/34. Browser and real-model performance
verification will be performed directly by the maintainer.
Added bounded model ZIP import and reversible archive/restore through
TCP, CLI and WebUI. Mutations are disabled by default, require an
explicit random shared token and local TCP; HTTP requires HTTPS or
localhost. No credential persistence in jobs. Bundles are validated in
same-filesystem staging and installed under new IDs without overwriting.
Archive markers are outside the hashed bundle; archive removes models
from new scenario selection, preserves already accepted jobs and
historical geometry, and protects the configured default model.

Scope: trusted administrator-authored GMPE-only bundles; file-backed
and mixed providers require manual installation until their portable
path policy is defined. No physical deletion or export. No general
user authentication/roles; the existing trusted network boundary is
still required. The model revision contract disallows concurrent
external filesystem changes, but is not a filesystem permission
sandbox. Deployment must configure HTTPS/proxy trust and secret
handling before enabling administration. Full local test execution
and browser checks pending; new tests cover safe extraction, actual
scientific model serialization/load, REST/TCP import, archive/restore,
authorization, immutable IDs and cleanup. Next: automated deployment,
operational end-to-end validation and final branch review (8).


## Regression correction for increments 5–7

Base: 9eb2e4d1. Maintainer log: 3129 Python passed, 10 failed,
5 subtests passed; Node 36/36. Eight failures inherited from 5–6
were outdated exact-equality assertions between archive summaries
and enriched run details. Assert all shared fields and the exact
legacy provenance object, rather than adding detail-only metadata
to every polled archive entry. The file-backed import rejection test
wrote ground_motion.json instead of the manifest-declared
groundmotion.json; correct the fixture, preserving the rejection.

Duplicate model imports revealed a transport race: the server could
reject and close while the client was sending ZIP bytes. Model imports
now negotiate readiness after header/authorization checks, before
binary transfer. Duplicate IDs and invalid credentials receive a
confirmed error without sending the ZIP. Final publication still
checks for concurrent ID conflicts. Scenario product uploads keep
their existing framing; update model-import client and server
together. Stage bundle paths separately from the received ZIP.
Added an explicit header-only duplicate regression and direct wrong
credential check. Full local regression rerun pending; deployment
remains blocked until confirmed.


## Completion increment 8: Linux deployment recipe

Base: ed27545a. Maintainer confirmed all Python and Node tests passed
after regression correction (counts not supplied). Use fail-fast
command chains (git checks && pytest && Node) so later success cannot
mask a failure. Added a fresh-install Linux/systemd recipe under
deploy/shakescenario: a root-owned venv from a clean Git revision,
matching absolute-path JSON configs, separate calculation and
read-only WebUI service accounts, loopback Gunicorn and TCP, opt-in
admin secret file, authenticated TLS Apache virtual host helper and
read-only deployment smoke check. Default model is copied and loaded
as the calculation account before units are installed. No existing
installation is overwritten. Record source commit and pip freeze.

Limitations: fresh installation only, no migration/upgrade rollback,
certificate provisioning or firewall changes. Services must be
drained before restart; stale active jobs after interruption remain
a known operational limitation. External provider resources must be
made accessible separately. Full Linux installation, authenticated
HTTPS and real-model end-to-end testing are pending. Next: verify
deployment tooling and scientific/browser workflows; review remaining
operational blockers before integration.

Added non-invasive deployment regression tests for canonical config
parsing, input validation, refusal to overwrite, Bash syntax/help
and agreement of service/proxy boundaries. Full test suite and live
systemd/Apache tests still pending; no installation performed here.


## Completion increment 9a: conservative uninstall and offline recovery

Base: ee82f9e2. Maintainer confirmed ALL CHECKS PASSED for increment 8
(counts not supplied). Retain the fail-fast validation chain ending
in ALL CHECKS PASSED. Add installer-managed identification and a
separate uninstall.sh with dry-run and explicit confirmation. Remove
only application/runtime and matching service units plus a marked
Apache site; preserve persistent data, configuration, service
accounts, certificates and shared packages. Reject active jobs,
unrecognized installations, modified units/overrides and nested
application mounts. Older unmarked installations require manual review.
Fresh installer cannot reuse retained state yet.

Offline maintenance lists interrupted queued/running jobs and can
explicitly transition them to failed atomically in SQLite after both
systemd services stop. No automatic replay, artifact modification
or terminal-job changes. Exclusive maintenance (no manual server or
concurrent start) remains required; offline manifest fallback can
differ from recovered registry status. New non-invasive regression
tests added. Full local regression, live Linux install/uninstall and
real-model/browser checks pending. No integration into develop yet.
