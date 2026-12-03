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
authority for accepting operations. Checks run on initialization,
manual Refresh and automatic polling. Visible tabs poll every 30 s
when idle and every 5 s while queued/running jobs are known. Polling
does not overlap its own refresh and pauses while the tab is hidden
or a submission is in progress. The last successful archive remains
visible after a failed refresh, explicitly marked as last known;
delete controls require a verified registry. The selected run is
preserved and updated on status changes, without refetching unchanged
completed results on each poll. Manual Refresh retries results.
Filters affect the archive, not the current detail selection.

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
JSON request and response contracts remain unchanged. Advanced source
parameters and optional product uploads are described below.

### Event and source overrides (2b–2d)

Required JSON fields are model_id, magnitude, longitude, latitude and
depth (signed km, positive down). Tag, event_id and origin_time are
optional. A supplied ISO-8601 time must include a timezone and is
normalized to UTC. The form starts with the current UTC time, but it
can be cleared. Numeric zero is distinct from an absent field. Unknown
request fields and invalid values return HTTP 400 with a fields object.

Optional source_geometry is native, point or finite; omission preserves
provider geometry. Source parameters are a numeric mapping using the
canonical validator. The model-dependent form exposes relevant event
inputs across the configured GMPE providers and keeps geometry overrides
in the advanced section. Provider defaults are displayed rather than
copied into the event; omitted parameters inherit provider settings.
Scaling is configured in the model, not in the WebUI. Required-input
guidance is advisory: conditional geometry constraints and per-asset
assignments are resolved by the server. An imported-product-only model
does not expose GMPE source inputs. Older servers without the new
capability fields use the generic source form. The archive detail
exposes submitted overrides and available resolved-source traces. HTTP 503 on a lost submission connection means acceptance
is not confirmed; inspect the archive before retrying.

### Automatic finite sources (2d bis)

Configure each regional GMPE provider with source_geometry finite and
source_scaling, plus an appropriate shape constraint, e.g. aspect_ratio.
The following is an illustrative provider config fragment, not a
calibrated NEI configuration:

```json
{
  "source_geometry": "finite",
  "source_scaling": {
    "model": "WellsCoppersmith1994", "style": "auto",
    "strict": false, "epsilon": 0.0
  },
  "source_parameters": {
    "aspect_ratio": 2.0,
    "upper_seismogenic_depth": 0.0,
    "lower_seismogenic_depth": 15.0
  }
}
```

Strike and dip must be supplied by the model or event; some scaling
styles also require rake. Remove legacy point_source_distances and any
fixed dimensions if the desired default is magnitude-based size.
Model default inherits the configured geometry. Selecting finite on an
unscaled provider still requests explicit geometry; no implicit law is
introduced. The form shows provider-specific settings from the server.
For both explicit length and width, the form sends their product and
ratio as explicit overrides unless entered separately. Other inherited
constraints are not removed. Completed-run details summarize distinct
resolved sources from source_trace.json, including the relation actually
used. Configuration metadata is not a guarantee of runtime validity.

### Optional product upload and submission feedback (2e–2f)

Select a model first. The form offers IMT JSON or ShakeMap ZIP only
when the model capability metadata describes exactly one matching
provider. The default does not upload a file and inherits the model
configuration. Mixed-provider models may still use GMPE source overrides.
The server remains authoritative for provider selection, product
metadata, schema validation and scientific coverage; capability
metadata is not a coverage guarantee.

The same POST /api/v1/scenarios endpoint accepts multipart/form-data
with one text field named scenario (the flat JSON object above) and
exactly one file field named imt_file or shakemap. Filenames are
sanitized for local staging. The file is staged in a temporary directory
and passed to the canonical Python client's existing binary submit;
temporary files are removed even on failure. No second upload protocol
or result storage format is introduced. The file limit is 128 MiB,
the multipart request limit is 129 MiB and the metadata limit is 64 KiB.
Malformed fields or attachments are rejected with HTTP 400; oversized
HTTP bodies return 413. Scientific product validation is performed
by the calculation service, not by the WebUI.

The form guards concurrent submissions, disables submission and close
controls while awaiting a response, and closes after receiving a valid
job ID. The archive displays acceptance feedback and requests the new
job detail. Acceptance is not completion. An uncertain connection
failure is never retried automatically: inspect the archive first.
The guard is browser-local, not a distributed idempotency guarantee.

Production HTTP proxy and WSGI timeouts/body limits must permit the
upload and existing bounded TCP transfer/response time. Deployment
configuration remains a subsequent increment. Automatic job polling,
real-model coverage and browser verification remain separate work.


### Confirmed source-context rejection

The calculation server validates source contexts before accepting a
job. A confirmed INVALID_SCENARIO, MODEL_INVALID or
SOURCE_VALIDATION_FAILED response is mapped to HTTP 422. The form
retains its values for correction; no new run is created. Connection
failures or other unconfirmed outcomes still require checking the
archive before retrying. Preflight does not guarantee complete site,
product, IMT or fragility coverage.


## Result selection and display

Queued, running, failed and canceled jobs do not request completed
result artifacts. Completed runs load layer inventory and asset summary
independently; request generations prevent stale responses from replacing
a newer run or layer. JSON and damage GeoJSON downloads are enabled
only after successful corresponding result reads; Report remains
disabled. The damage map uses selectable state or exceedance metrics
and a distinct unavailable color; other layers are neutral, not styled
as damage.
Clicking a top-ten asset highlights its matching feature when present.
Numeric missing values are displayed as unavailable rather than zero.


## Archive navigation, aggregate impact and CSV

Archive sorting and filtering are applied before client-side pagination
(20 rows by default, selectable 10/20/50). Filters include the model
identifier and inclusive UTC origin-date bounds; undated events are
excluded only when a date filter is active. Legacy timezone-free ISO
timestamps are interpreted as UTC. Refresh keeps the current page
unless it no longer exists; an explicitly accepted scenario is revealed
if it matches the filters.

GET /api/v1/runs/<job_id>/impact-summary reads the canonical
impact_summary.json artifact. The result overview shows group-specific
asset counts, evaluated and total exposure units, coverage and damage
metrics in the declared scale order. Map and rankings share the selected
asset scope, convention and level. Missing or
invalid summaries do not prevent access to other completed artifacts.

GET /api/v1/runs/<job_id>/download/csv exports one row per asset, including
coordinates, exposure units, expected damage-state counts, probabilities,
and each IMT's median, sigma_ln and provider ID. IMT values retain their
native units. Missing values are empty, not zero; text formula prefixes
are neutralized for spreadsheet safety. The complete JSON remains
authoritative, including typology breakdowns. No calculation is repeated.
Rankings and map share the selected damage convention, level and metric.


## Model inspection and run provenance

Models in the navigation bar opens a read-only inspector. The REST
endpoint GET /api/v1/models/<model_id> delegates to models.inspect on
the calculation server; it shows provider requirements and the SHA-256
bundle identity, file count, byte size and optional geometry presence.
It does not load exposure or validate all scientific components.
Inspection hashes the bundle on demand, not during polling.

New run details expose model_provenance with the recorded revision
and geometry source. A new run uses its verified geometry snapshot,
or its result asset coordinates if no geometry existed at submission.
A missing or altered snapshot is an artifact error, not a reason to
substitute a newer model's geometry. Legacy runs are explicitly
identified as having an unverified revision. This is local-bundle
provenance, not complete replay of external resources or software.


## Model administration (opt-in)

The Models dialog includes an Administration section only when the
server and WebUI have SHAKESCENARIO_MODEL_ADMIN_TOKEN configured and
the browser/HTTP transport is secure (HTTPS or localhost development).
Both processes must receive the same random secret. The operator
enters it for each mutation; it is sent in X-ShakeScenario-Admin, never
stored in a run or persisted by the frontend. The server independently
checks the token and local TCP peer. Deploy the WebUI behind an
authenticated HTTPS reverse proxy with a correctly trusted WSGI
scheme; do not enable Flask debug or log the credential header.
There is no general role/account system yet.

GET /api/v1/model-catalog returns active and archived IDs.
POST /api/v1/models/import accepts multipart model_id and model_zip.
POST /api/v1/models/<model_id>/archive and /restore change availability
without deleting files. Import is GMPE-only in this increment and
requires a new ID. Archive and restore are reversible. The default
model cannot be archived. A connection error is an unconfirmed
operation; refresh the catalog before retrying. No automatic retry.


## Operational workspace (increment 1)

The selected-run toolbar exposes JSON, CSV and GeoJSON independently of
the active information tab. GeoJSON readiness is checked against the
damage layer even when another map layer is selected. Report remains
disabled. The header distinguishes verified TCP reachability from
offline and unknown states; the footer retains separate diagnostics.

Impact, Source, Model and Asset tabs keep detailed source overrides
and resolved rupture information out of the default view. The Asset
tab currently displays only the existing ranked asset summary. The
scientific damage metrics and result schemas are unchanged.

Desktop layouts use a viewport workspace with a collapsible and
adjustable archive, sticky table headings and independent scroll
areas. Narrow or short windows retain document scrolling. All existing
archive filters, pagination and sorting are retained. The next
scientific/visualization increments are specified in
[ROADMAP.md](../../../../docs/engineering/shakescenario/ROADMAP.md).
Browser verification at normal zoom is still required.


## Generalized damage presentation (increment 3)

Regenerate experimental runs with the current impact artifact schema (3.0.0). The
Impact controls select asset scope, state/exceedance, ordered damage
level and expected counts (aggregated scope only) or evaluated-unit
fractions / individual probabilities. The default threshold is the
highest level of the declared scale, not a hard-coded severity label.
Mixed inventories are shown together on a common fractional map but
ranked and summarized separately; overlap is not assessed. Zero is
distinct from unavailable. A missing geometry falls back to the
reference point per asset; malformed geometry is rejected. JSON and
GeoJSON retain complete nested scientific fields; CSV exports both
probability views and expected-count/fraction views for every asset.
No scientific probability conversion occurs in JavaScript.


## Multilayer map and reference-site ground motion (increments 4–5)

The Layers disclosure controls source, aggregated and individual impact,
exposure and ground motion independently. The Impact tab scope controls
rankings and summaries; map visibility is independent. Count-mode
aggregate damage and individual probability use distinct palettes and
legends when both are visible. Supplementary archived overlays do not
replace canonical damage. The model-geometry snapshot is not a result
layer. Impact and ground-motion opacity are adjustable; layer changes do
not refit the current map.

The source uses archived ordered WGS84 rupture corners, not a rupture
reconstructed by JavaScript. Identical projected geometries share provider
labels; different geometries remain separate. Vertical rupture is shown
as a projected upper line. The upper edge reaching the local reference
surface is not a computed intersection with real topography. Missing
resolved geometry is explicitly indicated; a valid epicenter remains.

Ground motion is displayed only at asset reference locations, including
values assigned from precomputed products; it does not imply a continuous
field or that a measurement was recorded there. IMT and native unit are
selected together. Known identical units share a display scale; unknown
units are separated by provider. Median and archived natural-log sigma
are selectable, with unavailable values distinct from zero. The legend
uses a relative linear scale for the selected run and quantity; it is
not an intensity or hazard classification. The Asset tab exposes all
available IMTs with native units, sigma and provider provenance.


## Live monitoring (increment 6)

The header exposes a session-local list of unread registered-job updates.
The first verified registry snapshot establishes the baseline without
notifying historical jobs. New job identities and status changes are
reported once per observed transition; multiple jobs for the same event
remain distinct. An unverified registry never advances the monitor.
Reconnection compares against the last verified snapshot. No claim is
made that an observed job is an automatic submission or a new earthquake.

Manual selection is the default. Follow new jobs is explicitly opt-in
and follows future registered arrivals in creation-time order (job ID
fallback), not earthquake origin time. It is deferred while editing,
submitting, or using the model manager. Manual selection and accepted
local submission disable follow mode. Open and Dismiss all act on the
session-local notification list independently of archive filters.
A failed detail or completed-product refresh retains the last available
views and reports the failure. No sound, OS alerts, or persistent notification
storage is introduced. Existing adaptive 5/30 s polling remains.

The CI whitespace gate checks changed lines before the Python/Node jobs.
Pushes to the ShakeScenario completion branch also check the cumulative
diff against develop.

### Spatial ground-motion products API

See the [ShakeScenario README](../README.md) for the 8B catalog,
metadata, data and download contract. Browser controls and overlays
are introduced separately in 8C. Existing asset ground-motion and
impact endpoints remain unchanged.

### Spatial product controls (8C)

The New Scenario dialog includes a collapsed optional spatial product
section. Add independent products with a configured provider, IMT keys,
and, for GMPE only, model extent or explicit bounds, spacing, and an
optional constant Vs30. Imported products always use native coordinates.
The map Layers panel selects one archived spatial product at a time,
independently of reference-site motion and impact layers. Canvas draws
projected node cells or point symbols without scientific interpolation;
station triangles are not a field. Linear/log scale, manual or automatic
range, opacity, extent fitting, selected field rupture and NPZ download
are provided. Missing values and nonpositive log values are transparent.
The default is disabled; enable explicitly. Browser visual checks and
large-grid performance measurements remain part of 8D.
Field-only GMPEs also contribute source requirements to the event form;
asset-specific rupture assignments are not assumed for a field. Cells
are display footprints bounded by adjacent node midpoints, not additional
scientific samples. Only one spatial product is displayed at a time.
