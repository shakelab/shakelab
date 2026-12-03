# ShakeScenario development checkpoint

[ShakeLab documentation](../../README.md) ›
[Status](../../STATUS.md) › ShakeScenario

Updated: 2026-12-03.

## Current checkpoint — increment 8C.1 implementation pending validation

- Maintainer confirms regression tests passed for 8C at 8b3b5113.
- NEI smoke test exposed CY14 legacy Z1.0 sentinel rejected by provider
  validation. CY14 now treats omitted Z1.0 as its own regional reference
  relation, with backwards compatibility limited to CY14 provider config.
- Add asset/field and regional CY14 equivalence tests; log original model
  loading errors server-side and report safe validation stages.
- Maintainer validation and NEI browser smoke test remain pending.

## Previous checkpoint — increment 8C

- Maintainer confirms regression tests passed for 8B at 0ff46f8e.
- 8C adds optional multi-product scenario form and independent archived
  spatial overlay with projected Canvas cells or point symbols, IMT and
  quantity selection, scales, range, opacity and NPZ download.
- Local regression, browser inspection and performance measurements
  remain pending. No new scientific computations or raster sampling.

## Previous checkpoint — increment 8B

- Maintainer confirms ALL CHECKS PASSED for 8A at 5615c038.
- 8B exposes archive-only catalog, metadata, one IMT/quantity as JSON,
  native NPZ downloads and point GeoJSON. Checks confined paths and
  archive SHA-256. Adds Python/CLI and HTTP submission options and
  configured GMPE IMT discovery. WebUI controls remain for 8C.
- Maintainer confirms regression tests passed at 0ff46f8e. CI was
  still queued at the 8C inspection.

## Previous checkpoint — increment 8A

- Optional TCP output.ground_motion product requests: GMPE regular
  grids with constant site properties, native ShakeMap and IMT imports.
- Per-run scientific NPZ products and versioned lightweight catalog.
  Impact remains direct at asset sites; source traces remain separate.
- Deferred: GeoTIFF site characterization, REST/client conveniences,
  WebUI and end-to-end operational validation. See ROADMAP.md.
- Maintainer confirms ALL CHECKS PASSED at 5615c038. CI for that
  revision was still queued at the 8B inspection. The previous
  implementation 841ff9f6 passed CI; the document checkpoint 542a415b
  had one canceled macOS 3.10 job, all others successful.

## Previous checkpoint — increment 7 locally validated

- Branch: `feature/shakescenario-completion`.
- Validated implementation: [d662041e](https://github.com/shakelab/shakelab/commit/d662041eebe4cd4cdefeda1f6d78f473063e9a36).
- Develop baseline: `7a89d0c5`; separate signals branch: `f36f9f7b`;
  master: `2d77cde2`. No further branch integration authorized.
- Increments 1–6 implemented; maintainer reports ALL CHECKS PASSED
  for the agreed fail-fast local regression after each increment.
  Exact final test counts were not supplied.
- [CI for increment 6](https://github.com/shakelab/shakelab/actions/runs/47078546674):
  whitespace gate and dedicated ShakeScenario job passed; nine of ten
  general Python matrix jobs passed at inspection, macOS 3.12 pending.
- Current impact artifact schema: 3.0.0. Regenerate obsolete experimental
  runs explicitly; no legacy adapters or automatic deletion.
- Browser checks for increments 3–6, external-client live monitoring,
  mixed/real model checks and Linux operational validation remain open.
  Revisit compact archive navigation and cartographic palettes/scales.
- Next: increment 7, standalone ShakeLab ground-motion field API.
  Scientific review and design approved. See the 7A–7D sequence in
  ROADMAP.md. Increment 7A consolidates WgsMesh with array-backed
  coordinates, preserved logical shape and flat point access. Maintainer
  confirms ALL CHECKS PASSED at bbab303a. Increment 7B introduces
  SiteCollection and shared GMPE evaluation via compute_field; see
  ../../../shakelab/groundmotion/FIELD.md. Maintainer confirms
  ALL CHECKS PASSED at 9c31f81c. Increment 7C adds native ShakeMap
  import, explicit rectilinear resampling and distinct station IMT
  observations. Maintainer confirms ALL CHECKS PASSED at c370f43b.
  Increment 7D adds versioned NPZ field/observation archives, spectral
  aliases, source checksums, standalone example and benchmark, and
  numerical reference tests. Maintainer confirms ALL CHECKS PASSED
  at 841ff9f6; standalone example and both benchmarks completed with
  NUMERICAL EQUIVALENCE PASSED. See measured results below. Independent
  scientific and real-product validation remain open. Review before
  increment 8.
  Increment 8 integrates optional field products into ShakeScenario;
  increment 9 covers operational validation and consolidation.

### Increment 7D local evidence (maintainer report, 2026-12-03)

Code revision: 841ff9f635aba55496c1be41dc46ff0279c4995d.
Environment: macOS 27.2.1 ARM64, Python 3.14.7, NumPy 2.5.3.
All regression tests passed (counts not supplied). The standalone
synthetic finite-fault BSSA14 example produced a (76, 101) mesh,
scenario_field.npz and scenario_field.png; the supplied six-panel
figure was reviewed qualitatively. Sigma is consistent with the
reference BSSA14 PGA dispersion and distance correction in this case.
This is not independent validation against recorded ground motions.

Four IMTs, median of three warm-cache repetitions:

| Spacing (deg) | Nodes | Direct (s) | Batch (s) | Field (s) | Direct / field |
| --- | ---: | ---: | ---: | ---: | ---: |
| 0.02 | 7676 | 0.0495 | 0.0126 | 0.0127 | 3.91x |
| 0.01 | 30351 | 0.2022 | 0.0498 | 0.0496 | 4.08x |

At 30351 nodes, traced peak allocations were 16.91, 11.32 and
11.55 MiB for direct, batch and field respectively. These are
tracemalloc peaks, not process RSS; timing excludes disk I/O, plot
rendering and transfer. No chunking is justified by these cases alone.
Full CI result for 841ff9f6 is not yet confirmed.

Future export: retain NPZ as the scientific archive; consider JSON
for lightweight structured interchange and GeoJSON point features
for GIS interoperability, with explicit units and null missing data.
Raster GIS export is a separate possible extension for regular fields.
No export implementation or application integration in this checkpoint.

Scientific follow-up: static inspection of BSSA14 intra-event phi
suggests overlapping Vs30 conditions at exactly 225 m/s (both <= V1
and >= V1). Verify against the reference and add a boundary test in
a separate GMPE audit. The synthetic example uses Vs30 >= 300 m/s.

The preceding implementation cycle is closed at this checkpoint.
The following sections retain historical evidence and limitations;
current status above takes precedence over earlier pending checks.

## Historical integration candidate — 2026-12-02

- Development branch: `feature/shakescenario-completion`.
- Locally validated code:
  [9e22a75e](https://github.com/shakelab/shakelab/commit/9e22a75e20510a028bd7fca0c85d1bd1d1510f2c).
- Base: [f36f9f7b](https://github.com/shakelab/shakelab/commit/f36f9f7bd006dc9aa061865329ef98250ead2cfd),
  shared with develop and feature/signals-review at review.
- Review decision: integrate into develop by fast-forward after the
  documentation and CI checkpoint. Do not promote master or merge
  application work into the separate signals branch automatically.
- The complete increment history and earlier validation evidence
  remain in the [previous checkpoint](https://github.com/shakelab/shakelab/blob/9e22a75e20510a028bd7fca0c85d1bd1d1510f2c/docs/engineering/shakescenario/STATUS.md).

## Implemented scope

| Area | Behavior |
| --- | --- |
| Server lifecycle | Serialized job claim/cancel/delete/reset; authoritative TCP registry; structured operation errors |
| Submission | Canonical CLI/TCP/REST flow; optional IMT JSON or ShakeMap ZIP; guarded model-dependent form |
| Scientific inputs | GMPE context introspection; automatic finite-source scaling by model default; explicit expert overrides; source preflight using assigned providers |
| WebUI | Service status, active/idle polling, stable selection, result request ordering, archive filters and client-side pagination |
| Results | Canonical aggregate damage-state summary, damage map, top-ten asset interaction, JSON/GeoJSON/CSV exports |
| Model provenance | On-demand model inspection; local-bundle SHA-256 identity; verified per-run geometry snapshot |
| Administration | Opt-in authenticated local model import; new immutable IDs; reversible archive/restore; default-model protection |
| Deployment | Fresh Linux installation, systemd, Gunicorn, optional authenticated HTTPS Apache proxy, smoke checks, conservative uninstall and offline interrupted-job recovery |

The application delegates the scientific computation to ShakeLab.
The shared ground-motion provider changes add context introspection and
source validation without changing prediction equations. No signals,
location, hazard or site API restructuring is included.

## Verification

The maintainer reported ALL CHECKS PASSED for the validated code
revision, following the agreed fail-fast command chain. Exact counts
and logs were not supplied for this final run; this is a maintainer
report, not an independently repeated suite.

```sh
python -m pytest -q &&
node --test tests/engineering/shakescenario/webui/*.cjs &&
echo "ALL CHECKS PASSED"
```

At the final remote review, the feature branch was 20 commits ahead
and zero behind develop; its diff covered 57 files before this
checkpoint. Static review found no cross-domain scientific
restructuring or new mandatory dependencies. The deployment extra
remains optional.

[CI for the validated code](https://github.com/shakelab/shakelab/actions/runs/46909448728):
7 of 10 Python matrix jobs succeeded at inspection, including all
five Linux configurations. Three macOS jobs were queued; no failed
job was observed. The existing matrix installs only the dev extra,
so Flask tests may be skipped. This checkpoint adds a dedicated
Linux job installing dev and webui extras and running the Python
ShakeScenario and Node regression suites in a fail-fast chain.
Results of the new CI job are pending.

Earlier model-provenance assertion failures, a misnamed test fixture
and model upload rejection race were corrected in
[ed27545a](https://github.com/shakelab/shakelab/commit/ed27545ab40592f80818d6c76ce2355543bc87f1).
Subsequent full local runs were reported passing. Model import now
negotiates readiness before ZIP transfer; server and client must be
updated together. Scenario product upload framing is unchanged.

## Remaining operational checks

Integration into develop is not a production release or independent
scientific validation. The maintainer plans direct browser testing
on 2026-12-03, with a follow-up list of findings. Prioritize:

- Real NEI/FVG and other configured models: point-source and automatic
  finite-source GMPE, expert rupture, IMT/ShakeMap uploads where
  configured; confirm requirements and diagnostics against the model.
- Result display, polling, selection, filtering, CSV/JSON/GeoJSON,
  model inspector, aggregate summary and source provenance.
- Trusted disposable GMPE ZIP import, duplicate rejection,
  archive/restore and authorization.
- Fresh Linux VM installation and uninstall; service accounts,
  actual permissions, systemd/Gunicorn, HTTPS/proxy and smoke check.
- Measure full-bundle hashing costs and submission latency for real
  models, and polling behavior with a large archive.

## Known limitations and deferred decisions

- Source preflight checks representative distinct source contexts,
  not every site property, IMT or fragility/product coverage.
- Local-bundle fingerprints do not cover external provider files,
  runtime environment or code; concurrent external file changes are
  unsupported. Legacy runs lack verified revision metadata.
- ZIP import currently accepts trusted GMPE-only models. Portable
  file-backed/mixed provider path handling and physical model deletion
  are deferred. Administration is disabled by default; deployment
  requires a trusted local network and authenticated HTTPS boundary.
- Archive pagination is client-side. Map ranking and damage coloring
  remain D4+D5-specific; summary and CSV preserve model damage scales.
  Report generation and interactive fault geometry are deferred.
- Interrupted jobs can be marked failed offline, not resumed
  automatically. SQLite/filesystem crash atomicity and reconciliation
  of historical manifests remain open. Drain jobs before planned stops.
- Fresh install only; retained-data reinstallation, migration, upgrade
  and rollback are not automated. Uninstall preserves scientific data,
  configuration and service accounts. Actual Linux service lifecycle
  and permissions require operational tests.
- Further frontend escaping/path hardening, external resource
  resolution and scientific reference comparisons remain review items,
  not claims of complete security or scientific certification.

## Maintained documentation

- [Application README](../../../shakelab/engineering/shakescenario/README.md)
- [WebUI README](../../../shakelab/engineering/shakescenario/webui/README.md)
- [WebUI blueprint](../../../shakelab/engineering/shakescenario/webui/docs/ui_blueprint.md)
- [Deployment guide](../../../deploy/shakescenario/README.md)

Next: review the maintainer's browser/real-model findings, fix confirmed
regressions in a focused follow-up, and verify deployment before a
production promotion. Avoid speculative new features during validation.


## Workspace refinement — 2026-12-03

The [operational UI roadmap](ROADMAP.md) defines the next nine increments.
Increment 1 introduces the persistent run toolbar and service indicator,
information tabs, advanced source disclosure, adjustable/collapsible
archive, sticky headings and independent export readiness. Existing
scientific result semantics remain unchanged; generalized impact and
cartographic metrics follow in increments 2–5.

Added targeted Node regression cases for workspace and download state.
Local full regression, CI results and visual browser acceptance are
pending for this increment. No release or integration into master.


## Impact API consolidation — 2026-12-03

Increment 1 local fail-fast suite reported ALL CHECKS PASSED by the
maintainer; screenshot confirms the desktop workspace and persistent
exports. Compact archive navigation remains a usability follow-up for
the later layout refinement.

Increment 2 canonicalizes the in-memory state distribution, exposes
exceedance as a derived view, preserves explicit aggregated/critical
metadata, and records evaluated counts and coverage. Count-weighted
fractions differ from uniform typology mixtures. Unnormalized probability
mixtures are rejected. A scenario requires a single compatible declared
ordered damage scale; no implicit remapping. Mixed inventory totals are
record sums, not verified counts of distinct physical buildings. Group
summaries preserve that distinction. Artifact schema is 1.1.0; the
selected probability view and existing main result keys are retained
for the current frontend, not as historical-run compatibility adapters.
Step 3 must consume the new metadata and remove hard-coded D4+D5.
New regression evidence and real-model checks remain pending.


## Generalized impact visualization — 2026-12-03

Increment 2 local full regression reported ALL CHECKS PASSED; remote
CI completed successfully. Increment 3 introduces schema 2.0.0 with
explicit scientific state and exceedance views, generalized damage
controls, grouped rankings and summaries, mixed-asset mapping and
per-asset reference geometry fallback. Removed fixed D4+D5 metrics
from active UI and result transformations; exports include both
conventions. No historical run adapters or automatic data deletion.
New regression evidence and normal-zoom browser checks are pending.
Multilayer/source geometry and site-IMT visualization remain steps 4–5.


## Multilayer cartography and site IMTs — 2026-12-03

Increment 3 local fail-fast regression reported ALL CHECKS PASSED.
Its browser acceptance remains pending until the experimental runs
are regenerated. Increments 4–5 combine independent map overlays,
archived finite-rupture projection, source/reference geometry,
native-unit-aware median and sigma display at asset reference sites,
and corresponding Asset detail/CSV metadata. Unit declarations are
supplied by the scientific provider; unknown is not assumed to be g.
Ground-motion summary statistics are grouped by IMT, provider and unit.
The changed artifact contract is identified as schema 3.0.0; obsolete
experimental results require regeneration.
Canonical damage coexists with supplementary archived layers.
No continuous ground-motion grid, interpolation or terrain intersection
is introduced. Regression evidence and browser acceptance remain
pending. Next bounded increment: live monitoring and notifications.


## Live monitoring — 2026-12-03

Increments 4–5 local fail-fast checks reported ALL CHECKS PASSED after
a README whitespace-only correction (2d9ad338). Visual acceptance
remains pending. Increment 6 adds registered-job notifications with
verified snapshot baseline, reconnect deduplication, opt-in follow of
new jobs, editing guards and explicit navigation, and a CI whitespace
gate. Browser and actual external-client submission acceptance remain
open. No scientific calculation or result schema changes in this step.
The maintainer subsequently confirmed ALL CHECKS PASSED at d662041e.
Next: standalone ground-motion field API (increment 7).
