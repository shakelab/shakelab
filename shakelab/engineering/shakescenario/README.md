# ShakeScenario

ShakeScenario is a client-server application for running rapid seismic
damage and impact scenarios using the ShakeLab engineering modules.

It provides:

-   a background TCP server that manages persistent calculation jobs;
-   a Python/command-line client for submitting and managing scenarios;
-   support for multiple self-contained scenario models;
-   configurable ground-motion providers and asset-to-provider
    assignments;
-   persistent, reproducible job inputs and outputs;
-   integration with the ShakeScenario WebUI.

The scientific calculation is implemented by the underlying ShakeLab
engineering modules. ShakeScenario provides the service,
model-management, job-management, and persistence layers around those
modules.

## 1. Architecture

ShakeScenario is organized in three levels.

1.  **Engineering library**

    The scientific calculation is provided by modules under
    `shakelab.engineering`, in particular exposure, taxonomy, fragility,
    ground motion, and impact. These modules can also be used directly
    from Python without running ShakeScenario.

2.  **ShakeScenario service**

    `shakeserver.py` exposes scenario calculations as persistent jobs
    through a TCP service. `shakeclient.py` provides the corresponding
    Python client and command-line interface.

3.  **WebUI**

    The WebUI uses the ShakeScenario service rather than reimplementing
    the scientific calculation.

A scenario model is a self-contained bundle containing the exposure,
taxonomy tree, fragility models, ground-motion configuration, and
optional geometry used by the WebUI.

## 2. Requirements

ShakeScenario is part of ShakeLab.

Requirements:

-   Python 3.10 or newer;
-   ShakeLab installed and importable;
-   the scientific dependencies required by the selected ShakeLab
    engineering modules;
-   at least one valid ShakeScenario model.

The server and client communicate using a length-prefixed JSON TCP
protocol.

## 3. Server configuration

The server is started with a JSON configuration file.

Example:

``` json
{
  "schema_version": "1.0.0",
  "server": {
    "host": "127.0.0.1",
    "port": 6000,
    "workers": 4
  },
  "paths": {
    "db": "./db/shakescenario.db",
    "workdir": "./runs",
    "model_root": "./models"
  },
  "defaults": {
    "model_id": "fvg_20260630",
    "impact_config": {
      "uncertainty_mode": "lognormal",
      "output": "state",
      "typology_weighting": "count",
      "normalize_asset_probabilities": true,
      "missing_taxonomy": "raise",
      "no_damage_key": "D0",
      "include_typology_breakdown": true
    }
  }
}
```

### 3.1 Paths

`db`
:   SQLite database used to store persistent job information.

`workdir`
:   Root directory where job directories and calculation products are
    written.

`model_root`
:   Root directory containing the available scenario models.

### 3.2 Server settings

`host`
:   TCP interface on which the server listens.

`port`
:   TCP port.

`workers`
:   Number of background worker threads available for calculations.

Command-line values for `--host`, `--port`, and `--workers` override the
corresponding values in the configuration file.

### 3.3 Defaults

`model_id`
:   Scenario model used when the client does not explicitly select one.

`impact_config`
:   Default configuration passed to the engineering impact calculation.

Ground-motion configuration is **not** a server default. It belongs to
the selected scenario model. This keeps the service independent of the
specific ground-motion methodology used by a model.

## 4. Scenario models

Each model is stored in:

``` text
model_root/<model_id>/
```

For example:

``` text
models/
└── fvg_20260630/
    ├── manifest.json
    ├── exposure.json
    ├── taxonomy_tree.json
    ├── geometry.geojson
    ├── groundmotion.json
    └── fragility/
        ├── fragility_faravelli.json
        └── fragility_rosti.json
```

The directory name is the `model_id`.

### 4.1 Model manifest

Each model must contain `manifest.json`.

Example:

``` json
{
  "schema_version": "1.0.0",
  "files": {
    "exposure": "exposure.json",
    "taxonomy_tree": "taxonomy_tree.json",
    "fragility": [
      "fragility/fragility_faravelli.json",
      "fragility/fragility_rosti.json"
    ],
    "ground_motion": "groundmotion.json",
    "geometry": "geometry.geojson"
  }
}
```

The scientific files declared by the manifest are resolved relative to
the model directory.

The current service requires:

-   `exposure`;
-   `taxonomy_tree`;
-   one or more `fragility` files;
-   `ground_motion`.

`geometry` is used by higher-level applications such as the WebUI and is
not part of the core impact calculation.

## 5. Ground-motion configuration

Ground motion is configured at model level in `groundmotion.json`.

A GMPE provider can define supplementary source and site parameters in
its `config` object, for example:

```json
{
  "gmpe_name": "ChiouYoungs2014",
  "source_parameters": {"rake": 90, "dip": 35, "ztor": 2},
  "site_parameters": {"vs30": 760, "is_measured": false, "z1pt0": 300}
}
```

Source precedence, from lowest to highest, is provider configuration,
scenario event, and explicit `rupture_parameters` runtime overrides.
Magnitude and hypocentral depth always come from the event.
Site precedence is model `reference_site`/`reference_vs30`, provider
configuration, asset assignment, runtime values, and asset
`reference_geology`. Each property is resolved independently. Null site
values are treated as unspecified. `is_measured` is an alias for
`vs30measured`. Missing required GMPE parameters still raise errors.
The example values are illustrative, not recommended scientific defaults.

This layer is separate from the general-purpose ground-motion modelling
code under `shakelab.gmmodel`. The engineering ground-motion layer
configures providers and determines which configured provider is used
for each exposure asset.

A model may define several configured providers. Provider instances and
their contexts are shared by all assets assigned to them.

### 5.1 Single provider for all assets

The simplest configuration uses one default provider:

``` json
{
  "type": "ShakeLabGroundMotion",
  "schema_version": "1.0.0",
  "providers": [
    {
      "id": "regional_gmpe",
      "provider": "gmpe",
      "default": true,
      "config": {
        "gmpe_name": "BragatoSlejko2005",
        "distance_approx": "ellipsoid"
      }
    }
  ]
}
```

All assets without an explicit assignment use the provider marked as
`default`.

### 5.2 Multiple providers

Providers may contain explicit asset assignments. The same configured
provider can therefore be reused by many assets without duplicating its
configuration.

Assignments may also carry provider-specific asset parameters, such as a
station code for an observed-motion provider.

Select `"source_geometry": "point"` in the provider's `config` to
use `rrup ≈ rhypo` and `rjb ≈ repi` for each
event and site. With an event strike (clockwise from north, with dip to
its right), `rx` is approximated by the signed cross-strike epicentral
offset and `ry0` by the absolute along-strike offset. Both use a
local projection centred at the epicentre. An explicit distance takes
precedence. The default `native` mode only derives Repi and Rhypo;
other required distances must be supplied explicitly. The event-level
`source_geometry` overrides all GMPE providers for that request. Use
`--source-geometry point` in the CLI, `source_geometry="point"` in
`submit_scenario`, or `scenario.event.source_geometry` in JSON.
With `finite`, the provider computes Rrup, Rjb, Rx and Ry0 from the
rectangular rupture in `shakelab.groundmotion.rupture`. Supply `strike`,
`dip`, `length`, `width`, `ztor` and `along_fraction` in the merged source
parameters. Length, width and ztor are in kilometres; along_fraction is
in [0, 1]. The down-dip fraction follows from hypocentral depth and ztor;
for a horizontal rupture also supply `down_fraction`. Invalid geometry
raises an error, even if distances are supplied explicitly. No magnitude
scaling is applied. Finite distances use local WGS84 ENU geometry;
`distance_approx` retains its existing meaning for hypocentral distance.

For example, for a hypocentre at 7 km depth:

```bash
shakeclient submit --mag 6.2 --lon 13.25 --lat 46.25 --depth 7 \
    --strike 120 --dip 35 --rake 90 --source-geometry finite \
    --source length=20 width=12 ztor=2 along_fraction=0.5
```

The legacy `point_source_distances` boolean is still accepted in provider
configuration (true = point, false = native), but must not be combined
with `source_geometry`.

The intensity measure type (IMT) is not assigned in the ground-motion
file. It is determined by the fragility model used for the asset
taxonomy.

The current assignment model resolves one provider for each asset.
Combining multiple simultaneous providers for the same asset is
intentionally outside the current v1 semantics.

## 6. Damage probabilities

Fragility curves are interpreted as damage-state exceedance
probabilities:

``` text
P(DS >= D1)
P(DS >= D2)
...
P(DS >= Dn)
```

ShakeLab can convert these cumulative probabilities into mutually
exclusive damage-state probabilities:

``` text
P(D0) = 1 - P(DS >= D1)

P(Dk) = P(DS >= Dk) - P(DS >= D(k+1))
        for k = 1, ..., n-1

P(Dn) = P(DS >= Dn)
```

`D0` represents no damage.

The impact configuration supports:

`output = "exceed"`
:   Damage probabilities are reported as exceedance probabilities
    `D1..Dn`.

`output = "state"`
:   Damage probabilities are reported as mutually exclusive states
    `D0..Dn`.

Expected counts are always calculated using the mutually exclusive state
representation `D0..Dn`.

There is no additional `GT_LAST` damage state in the current convention.
The last configured damage state `Dn` is the most severe state
represented by the damage scale.

## 7. Starting the server

From a working directory containing the server configuration:

``` bash
python3 /path/to/shakelab/engineering/shakescenario/shakeserver.py \
    --config config.json
```

Optional command-line overrides include:

``` text
--host
--port
--workers
```

At startup the server validates its configuration and the default model,
initializes the database, and reports the listening address and
available models.

A typical interactive startup looks like:

``` text
ShakeScenario server
  host:       127.0.0.1
  port:       6000
  workers:    4
  model root: /path/to/models
  default:    fvg_20260630
  models:     fvg_20260630

Server ready. Press Ctrl+C to stop.
```

Press `Ctrl+C` to stop an interactively running server.

## 8. Using the client

The command-line client is:

``` bash
python3 shakeclient.py
```

The default connection is `127.0.0.1:6000`. Use `--host` and `--port` to
connect elsewhere.

### 8.1 Check server connectivity

``` bash
python3 shakeclient.py ping
```

### 8.2 Submit a scenario

``` bash
python3 shakeclient.py submit \
    --mag 5.2 \
    --lon 13.25 \
    --lat 46.25 \
    --depth 10
```

Optional event metadata include:

``` text
--origin-time
--tag
```

For example:

``` bash
python3 shakeclient.py submit \
    --tag test_fvg_m52 \
    --origin-time "2026-07-08T12:32:15Z" \
    --mag 5.2 \
    --lon 13.25 \
    --lat 46.25 \
    --depth 10
```

The selected model determines the exposure, taxonomy, fragility, and
ground-motion configuration. The client therefore does not select a GMPE
or other ground-motion provider directly.

### 8.3 Submit with a specific model

``` bash
python3 shakeclient.py submit \
    --model-id fvg_20260630 \
    --mag 5.2 \
    --lon 13.25 \
    --lat 46.25 \
    --depth 10
```

### 8.4 Submit a JSON request

A request can also be supplied using:

``` bash
python3 shakeclient.py submit --request-json request.json
```

A standard request has the form:

``` json
{
  "models": {
    "model_id": "fvg_20260630"
  },
  "scenario": {
    "event": {
      "magnitude": 5.2,
      "hypocentre": {
        "longitude": 13.25,
        "latitude": 46.25,
        "elevation": -10000.0
      }
    }
  }
}
```

`scenario.ground_motion` is not part of the current standard request.
Ground motion is defined by the selected model.

Use `--rake`, `--dip`, and `--strike` for focal angles in degrees.
Supply additional source parameters as named values in one
`--source` group. The selected GMPE defines their units.

```bash
shakeclient submit --mag 6.2 --lon 13.25 --lat 46.25 --depth 10 \
    --rake 90 --dip 35 --source ztor=2 width=12
```

Use either `--depth` in kilometres (positive down) or `--elevation`
in metres (positive up). CLI values also override fields loaded from
`--request-json`, including individual entries in
`scenario.event.source_parameters`. Each source parameter can appear once on
the command line.

From Python, use the same field mapping through a connected
`ShakeScenarioClient`:

```python
client.submit_scenario(
    magnitude=6.2,
    longitude=13.25,
    latitude=46.25,
    depth_km=10,
    source_parameters={"rake": 90.0, "dip": 35.0, "ztor": 2.0, "width": 12.0},
)
```

Omit `model_id` to use the server's default model. Use
`client.submit(payload)` to submit a complete request dictionary.

### Upload ground-motion products with submit

The client can optionally attach one ground-motion product directly to the
same `submit` request. The selected model must configure exactly one
provider matching the attachment type (`shakemap` or `imt`). Multiple
providers in the model remain supported, but ambiguous matching providers
are rejected for this upload operation.

For a ShakeMap ZIP archive:

```bash
shakeclient submit --model-id nei --mag 6.2 --lon 13.25 \
    --lat 46.25 --depth 8 --shakemap ./shakemap.zip
```

A local ShakeMap directory is also accepted:

```bash
shakeclient submit --model-id nei --mag 6.2 --lon 13.25 \
    --lat 46.25 --depth 8 --shakemap ./shakemap/
```

The client packages the directory into a temporary ZIP automatically. For
an existing ZIP it sends the file as supplied. The archive can contain
`grid.xml`, optional `uncertainty.xml` and `info.json` at the archive
root or under a single enclosing directory. Required fields and uncertainty
availability follow the configured ShakeMap provider policy.

For precomputed station IMT data:

```bash
shakeclient submit --model-id nei --mag 6.2 --lon 13.25 \
    --lat 46.25 --depth 8 --imt-file ./groundmotion.json
```

The JSON must follow `ShakeScenarioIMT` schema `1.0.0`. The flags
`--shakemap` and `--imt-file` are mutually exclusive. The event
identifier is optional for uploaded products; it is not inferred from the
filename. When supplied, it must agree with identifiable product metadata.

The equivalent Python API is:

```python
client.submit_scenario(
    model_id="nei",
    magnitude=6.2,
    longitude=13.25,
    latitude=46.25,
    depth_km=8,
    shakemap="./shakemap.zip",
)

client.submit(payload, imt_file="./groundmotion.json")
```

The client computes SHA-256 and streams the binary file separately from
the framed JSON request. The server verifies its integrity, validates the
product and commits it to the job before queuing execution. Each upload is
limited to 128 MiB compressed/transmitted and ShakeMap ZIP contents to
512 MiB uncompressed. The current server supports one attachment per submit.

Uploaded products are retained beneath `runs/job_xxxxxx/inputs/` and are
never copied to the global `shakemaps` or `imts` directories. The job
request stores the product kind, relative path, original filename, size,
SHA-256, and matching provider ID. Failed uploads are not queued.

**Compatibility:** omitting both upload flags preserves the original
JSON-only submit protocol and the provider lookup by `root_path` and
`event_id`. GMPE calculations do not require attachments.

### 8.5 List available models

``` bash
python3 shakeclient.py models list
```

### 8.6 List jobs

``` bash
python3 shakeclient.py list
```

### 8.7 Get job details

``` bash
python3 shakeclient.py get 1
```

### 8.8 Wait for completion

``` bash
python3 shakeclient.py wait 1 --timeout 120 --interval 2
```

### 8.9 Delete a job

``` bash
python3 shakeclient.py delete 1
```

To remove associated job files as well:

``` bash
python3 shakeclient.py delete 1 --purge
```

### 8.10 Reset the database

Development/administrative operation:

``` bash
python3 shakeclient.py reset --yes-i-know
```

To remove job directories as well:

``` bash
python3 shakeclient.py reset --yes-i-know --purge
```

## 9. Job lifecycle

A job can have one of the following states:

``` text
queued
running
completed
failed
canceled
```

Jobs are persisted in the SQLite database. Calculations are executed by
the server worker pool.

Only queued jobs can be canceled; running jobs are not force-killed.
Deletion is restricted to terminal jobs (completed, failed, canceled),
with or without `--purge`. Reset is rejected while any job is queued or
running or an upload is in progress. A terminal database status is
published after the corresponding result metadata or error is stored.
A failed filesystem purge may leave partially removed artifacts; the
database record is retained if directory removal raises an error.
Recovery of jobs left active by an unexpected server shutdown is not
automated.

## 10. Job directories and artifacts

Each submitted job is assigned a directory such as:

``` text
runs/job_000001/
```

The current job layout is:

``` text
job_000001/
├── manifest.json
├── request.json
├── results/
│   ├── impact_assets.json
│   └── impact_summary.json
└── logs/
    ├── job.log
    ├── warnings.json
    └── error.log
```

`manifest.json`
:   Job metadata, status, model identifier, ground-motion provider
    provenance, and relative artifact paths.

`request.json`
:   Resolved request used by the calculation.

`results/impact_assets.json`
:   Per-asset impact results, including ground motion used by the
    calculation and damage results.

`results/impact_summary.json`
:   Lightweight aggregate statistics.

`logs/job.log`
:   Job execution log.

`logs/warnings.json`
:   Structured warnings.

`logs/error.log`
:   Error information for failed jobs.

Artifact paths stored in the manifest are relative to the job directory.

## 11. Ground-motion provenance

The impact result records the configured `provider_id` associated with
each ground-motion value. This makes it possible to identify which
configured provider produced the intensity measure used for a given
asset.

The job manifest also records lightweight model-level ground-motion
provenance, including the configured provider identifiers and the
default provider identifier.

The complete ground-motion configuration remains part of the selected
model rather than being duplicated into every job request.

## 12. Parameter precedence

For request parameters that support defaults, precedence is:

``` text
client payload
    overrides
server defaults
```

The server default `model_id` is used if no model is selected by the
client.

Ground-motion provider selection is different: it is resolved by the
ground-motion configuration of the selected model and its asset
assignments, not by client/server parameter precedence.

## 13. Typical workflow

1.  Prepare a scenario model under `model_root`.
2.  Add its `manifest.json` and `groundmotion.json`.
3.  Configure the ShakeScenario server.
4.  Start the server.
5.  Check connectivity with `ping`.
6.  Submit an earthquake scenario.
7.  Monitor the job with `list`, `get`, or `wait`.
8.  Inspect or retrieve the generated artifacts.
9.  Use the same service through the WebUI when required.

## 14. Design principles

ShakeScenario follows a few deliberate architectural rules:

-   scientific functionality remains in reusable `shakelab.engineering`
    modules;
-   the TCP service builds on those library functions rather than
    duplicating them;
-   the WebUI builds on the service layer;
-   scenario models are self-contained and portable;
-   exposure data are not modified merely to encode ground-motion
    routing;
-   configured ground-motion providers are shared across assigned
    assets;
-   provider-specific asset parameters belong to ground-motion
    assignments;
-   the IMT is determined by fragility, not duplicated in ground-motion
    configuration;
-   job outputs use relative artifact paths and preserve calculation
    provenance;
-   model and request formats are versioned explicitly.

This separation allows the same engineering functionality to be used
directly as a Python library, through the ShakeScenario service, or
through the WebUI.


### Model capability discovery and operational finite sources

The existing models.list TCP operation accepts the optional boolean
include_capabilities. The canonical Python method
`models_list(include_capabilities=True)` returns the unchanged model_ids
list plus a capabilities mapping keyed by model ID. Entries describe
configured provider backends and GMPE geometry, scaling and defaults.
GMPE entries include native context requirements (rupture, site and
distance, required and optional) and candidate source inputs by
geometry mode. The latter distinguish configured or derived values,
missing provider-level inputs and assignment-dependent overrides.
Individual unreadable provider configurations are marked unavailable.
The ordinary CLI listing remains unchanged. This metadata does not
validate exposure coverage or guarantee a particular event can resolve.

For rapid impact scenarios using finite sources, configure the regional
GMPE provider with source_geometry finite, a suitable source_scaling
relation and shape/seismogenic constraints. The model default then
constructs finite ruptures automatically when required inputs are
available. Do not retain incompatible fixed dimensions or the legacy
point_source_distances flag. The core retains opt-in scaling for other
applications. The actual scaling used and resolved geometry are recorded
in source_trace.json and summarized by the WebUI in completed-run details.

### WebUI product submission

The WebUI accepts the same event/source inputs and optional single
IMT JSON or ShakeMap ZIP as the canonical Python client. It delegates
the upload to the existing TCP submission protocol and retains server
validation and job provenance. See the [WebUI README](webui/README.md)
for multipart fields, limits and submission feedback.


### Source-context preflight

Before publishing a job, the server resolves the submitted event and
the GMPE source contexts implied by the actual model assignments.
Repeated provider/rupture/distance override combinations are checked
once, at a representative site. This checks source construction and
required rupture and distance inputs, not site-property or IMT/product
coverage, nor the impact calculation. Invalid model, event and source
contexts are rejected with structured error codes before a job exists.
Model files remain externally managed and must not be changed between
submission and execution.


### Installed model identity and inspection

```sh
shakeclient models inspect nei
```

The read-only models.inspect operation describes configured providers
and the current bundle identity. The SHA-256 fingerprint hashes a
canonical sorted list of relative file names and SHA-256 file digests
(algorithm sha256-bundle-v1). All local regular files in the bundle,
including ancillary data and optional geometry.geojson, are covered;
symbolic links and special files are rejected. Absolute installation
paths, permissions and timestamps are not part of the identity.

New submissions record server-generated _model_revision metadata in
the resolved request. The model is checked before and after submission
preflight, and before and after scientific computation. A persistent
change causes rejection or job failure rather than publication of
completed results for another revision. Model bundles must not be
modified concurrently by external writers. The checks are not a
transactional filesystem snapshot and cannot detect transient changes
restored between checks.

The optional root geometry.geojson is copied into each new run as
model_geometry.geojson and verified against its recorded digest.
A new run without geometry uses the archived asset coordinates.
Historical runs without revision metadata retain legacy geometry
lookup and cannot be assigned a verified historical revision.

The fingerprint is limited to local bundle files: external provider
resources, installed ShakeLab code, environment and external product
data are not included. Complete replay requires these dependencies
and the exact model bundle to remain available. No administrative
model mutations are exposed yet.


### Administrative model import and archive

Administration is disabled unless SHAKESCENARIO_MODEL_ADMIN_TOKEN is
set in the calculation server environment (32–1024 characters; generate
a random secret, do not use a memorable password). TCP administrative
mutations require a loopback peer and the token. The client refuses
remote TCP targets for these operations; use a local shell or SSH to
the calculation host. Existing unauthenticated operations remain
unchanged and still require a trusted network/deployment boundary.

```sh
shakeclient models catalog
shakeclient models import nei_20261202 nei_model.zip
shakeclient models archive nei_20261202
shakeclient models restore nei_20261202
```

The CLI prompts for the token if it is absent from its environment.
Import requires a new model ID, a flat or single-rooted ZIP containing
manifest.json and the complete local model bundle. Limits: 128 MiB
compressed, 512 MiB expanded, 4096 entries; unsafe paths, special
files, conflicting names and excessive compression are rejected.
Import stages on the model filesystem, validates scientific components
using the existing loader and inspects GMPE configuration, then
publishes atomically. Failed validation removes staging. Model authors
must be trusted; this is not a sandbox for arbitrary third-party
scientific configurations.

This first version accepts GMPE-only bundles. IMT/ShakeMap or mixed
file-backed models remain manually installable: portable, confined
provider path resolution has not yet been defined. No existing model
ID can be replaced via import, including archived IDs. Archive uses
an independent .archived/<model_id> marker and does not move or delete
the bundle. Already accepted jobs can continue and legacy geometry
lookup is preserved. The configured default model cannot be archived.
Restore re-enables selection. Physical deletion and export are not
implemented. Local filesystem writers must obey the immutable-ID
contract; the service cannot enforce it against external writers.


The models.import TCP operation uses a two-phase transfer: the framed
request header is validated for authorization, descriptor and model ID
before the server sends a readiness frame (ok=true, ready=true).
Only then does the client transmit raw ZIP bytes and wait for the final
result. A rejected header produces a structured error without uploading
the ZIP. The existing scenario-product submit framing is unchanged.
Update the server and client together for model imports.


## Linux service deployment

See [deployment guide](../../../deploy/shakescenario/README.md)
for the fresh-install helper, isolated service accounts, matched
configuration, systemd units, Gunicorn, optional authenticated HTTPS
Apache proxy and read-only smoke check. Installation of an existing
production instance, migration and restart recovery are not automated.


### Impact result semantics

Impact calculations store normalized mutually exclusive state
probabilities internally; `ImpactConfig.output` selects the library
probability view (state or exceedance). The canonical artifact archives
both views. Base expected counts use exclusive states. The library exposes both views without repeating the
ground-motion or fragility evaluation. `normalize_asset_probabilities`
must be true; `typology_weighting` can be count or uniform. Only the
count-weighted normalized mixture equals the expected fraction among
evaluated units. `evaluated_units` and `coverage_fraction` distinguish
partial taxonomy coverage from zero damage. An entirely unevaluated
asset has empty damage distributions; a scenario with no evaluated
typologies fails. Single buildings require exactly one exposure unit.

The new artifact records `aggregated` and `critical` explicitly. The
summary includes individual and aggregated inventory groups and marks
the overall sum as an inventory-record sum with overlap not assessed.
Different declared damage-scale IDs or level orders are rejected rather
than implicitly combined. Historical experimental runs must be
regenerated when their artifact schema is no longer supported.


### Impact artifact schema 3.0.0

New runs serialize explicit `state_probabilities` and
`exceedance_probabilities`, together with `expected_counts`,
`expected_exceedance_counts`, `expected_fractions` and
`expected_exceedance_fractions`. All derived views are produced by
ShakeLab, with fractions relative to evaluated inventory units.
The configuration output still selects the library's probability
view; both views are always archived. The summary records the same
expected-count/fraction metrics by inventory group. Unavailable
distributions are empty, not zero. Older experimental artifacts
must be regenerated; no automatic deletion is performed.


### Ground-motion provenance in impact artifacts (schema 3.0.0)

Each archived ground-motion value includes its provider-declared native
median unit (or null if unknown), alongside the median, sigma_ln and
provider ID. GMPE conventions are g for acceleration and m/s for PGV;
ShakeMap and IMT product providers report their configured output unit.
Summary ground-motion statistics are lists per IMT, separated by
provider and unit, so incompatible values are not pooled. CSV includes
the native unit for each IMT. The point map represents values used at
exposure reference locations, not a reconstructed continuous field.

## Optional spatial ground-motion products (TCP submit)

Request products through the existing raw JSON submit payload, for example:

```json
{"output": {"ground_motion": [{
  "id": "regional", "provider_id": "bssa", "imts": ["PGA", "PGV"],
  "mesh": {"type": "regular", "bounds": [12, 45.5, 14, 47],
           "spacing_deg": 0.01},
  "site": {"type": "constant", "parameters": {"vs30": 760}}
}]}}
```

Merge this section into an ordinary scenario request; use an actual
configured provider ID. Omit the list or use an empty list to disable.
Bounds are west, south, east, north in degrees; regional grids only,
without antimeridian crossing. Alternatively use domain=model_extent
and optional margin_deg instead of bounds (extent of asset reference
locations, not polygon boundaries). Site values default to configured
model/provider properties; explicit constant parameters override them.
No automatic asset interpolation. Grid elevation defaults to 0 m (a
reference plane, not terrain elevation). ShakeMap and IMT providers
accept id, provider_id and imts only, using their native coordinates.
Unsupported IMTs or missing scientific inputs fail the requested job.

Products are independent NPZ archives under results/ground_motion;
manifest.artifacts.ground_motion_catalog points to catalog.json. No
field feeds impact, and source traces are impact-only. Server config
server.ground_motion_limits may override positive integer defaults:
max_products=8, max_imts=16 per product, max_nodes=250000 per product,
max_node_imts=1000000 per request. GMPE grids are conservatively
bounded before allocation; native product sizes are checked after
reading, not a limit on XML/JSON parser allocation. No implicit
resampling. Requested product failure fails the job. REST and WebUI
support follow in later increments; GeoTIFF site sampling is deferred.

### Client and REST access (8B)

Python submit_scenario accepts ground_motion as a list of product
requests. CLI --ground-motion-json accepts a JSON file containing the
same list, replacing only output.ground_motion in --request-json.
HTTP scenario submission accepts ground_motion at the top level and
forwards it to the TCP submit contract. Model capabilities expose
spatial_product and GMPE field_imts (native model keys; imported product
IMTs remain event-dependent). No provider configuration is changed.

Under /api/v1/runs/<job_id>/ground_motion, GET returns the completed
run catalog (empty for runs without published products). Append
/<product_id> for metadata, /data?imt=PGA&quantity=median for one
quantity, /download for the original NPZ, or /geojson with the same
query parameters for station or scattered field points. Station values
use quantity=values. JSON uses C-order flattened values, null for
missing values, separate axis arrays for ascending rectilinear grids
(type=regular_grid), otherwise per-node coordinates. A station product
has type=station_points and station_codes; a scattered field has
type=field_points. Log uncertainty uses unit ln(IM). No resampling or
unit conversion takes place. GMPE data include resolved source geometry
and rupture vertices when available (longitude, latitude, elevation m).
Files are confined and checksum verified;
NPZ decoding currently loads the archive in full server-side, although
only the selected quantity is sent to the browser. No tile server or
raster export is introduced.

### CY14 reference basin and NEI configuration (8C.1)

For CY14, omit z1pt0 from provider site_parameters to use the original
regional reference relation independently at each Vs30. Legacy CY14
provider configurations with z1pt0=-999 remain readable. Other site
validators continue to require physical nonnegative depths. Set a model
reference_vs30 for constant fields; asset-specific Vs30 still takes
precedence for impact. Rejected model submissions report the validation
stage, with the original traceback in the calculation service log.
