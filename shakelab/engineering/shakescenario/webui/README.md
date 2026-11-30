Purpose

Structure

How to run

How to configure SHAKESCENARIO_HOME

Development notes

## Scenario deletion

The WebUI submits deletion requests to the ShakeScenario TCP service
through its Python client. It never removes run directories directly.
Only registered, terminal jobs are eligible for deletion. The request
includes purge of the run directory; a missing directory does not
prevent deletion of a terminal database record. Historical runs without
a database record remain available for inspection but cannot be deleted
through the WebUI. If the server cannot confirm deletion, refresh the
archive before retrying.

## Job status and archive

The job registry accessed via TCP is authoritative for registered jobs.
The archive is the union of registered jobs and canonical local run
directories, including historical filesystem-only runs and jobs with
missing directories. If TCP lookup fails, only the filesystem archive
is available; an absent manifest is not evidence of completion.

Run summaries expose `status_source` (server, manifest, error_log,
unknown), `registered` (true, false, null if not verified) and
`has_run_directory`. The archive response also exposes
`registry_available`. Archived status is not a live job status.
Only verified registered terminal jobs have enabled delete controls.
The server must use the same run root as the WebUI. Registry listing
uses the existing paginated TCP operation, not a transactional snapshot;
concurrent registry changes can affect a listing until the next refresh.


## Service status

The footer reports three independent checks: Flask WebUI availability
(`GET /api/v1/status`), a verified TCP ping
(`GET /api/v1/server`) and archive registry availability
(`GET /api/v1/runs`). A failed WebUI status request leaves calculation
status unknown; an explicit offline response from the WebUI is not
inferred from a browser/network error. If the calculation service is
offline, filesystem results remain available. New scenario controls
require verified calculation availability; the server remains the
authority for accepting operations. Checks run on initialization and
manual Refresh, not continuously.

Optional frontend regression tests (Node.js 22 or compatible, no npm
dependencies), from the repository root:

```sh
node --test tests/engineering/shakescenario/webui/test_service_status.cjs
```

## Artifact access

Run IDs are validated for every REST run endpoint. Manifest paths and
model geometry references must stay below their configured roots;
absolute paths, traversal and descendant symbolic links are rejected.
Missing required artifacts return HTTP 404; malformed or unsafe ones
return 422. Empty layer lists and absent optional error logs remain
valid for existing runs. An empty assets list is valid only when
explicitly present in a result. Historical JSON asset lists remain
supported. The path checks assume trusted local filesystem writers;
they do not prevent races with hostile local filesystem modification.

## Scenario submission

The existing JSON POST /api/v1/scenarios accepts the flat form fields
`tag`, `model_id`, `origin_time`, `magnitude`, `longitude`,
`latitude` and `depth` (kilometres, positive down). The WebUI adapter
maps `depth` to `depth_km` and delegates request construction and unit
conversion to `ShakeScenarioClient.submit_scenario()`. The existing
HTTP request and response contracts remain unchanged. Advanced source
parameters and product uploads are separate completion increments.

### Event and source overrides (2b–2d)

Required JSON fields are model_id, magnitude, longitude, latitude and
depth (signed km, positive down). Tag, event_id and origin_time are
optional. A supplied ISO-8601 time must include a timezone and is
normalized to UTC. The form starts with the current UTC time, but it
can be cleared. Numeric zero is distinct from an absent field. Unknown
request fields and invalid values return HTTP 400 with a fields object.

Optional source_geometry is native, point or finite; omission preserves
provider geometry. Source parameters are a numeric mapping using the
canonical validator. The form exposes focal angles and common rupture
parameters; omitted parameters inherit provider configuration. Scaling
is configured in the model, not in the WebUI. Final geometry consistency
and provider-specific required inputs remain server responsibilities.
The archive detail exposes submitted overrides, not resolved rupture
parameters. HTTP 503 on a lost submission connection means acceptance
is not confirmed; inspect the archive before retrying.
