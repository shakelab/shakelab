# ShakeLab roadmap

[ShakeLab documentation](README.md) › Roadmap

Updated: 2026-12-01. This orders work; architectural contracts belong
in [ARCHITECTURE.md](ARCHITECTURE.md), evidence in [STATUS.md](STATUS.md).
Priorities are not release promises. Scientific work may proceed
alongside infrastructure work on separately scoped branches.

## 1. Development infrastructure (local integration validation passed)

- Separate durable design, normative conventions, engineering workflow,
  priorities and validation checkpoints.
- Establish a concise agent entry point, decision records and per-domain
  checkpoints for active work.
- Preserve existing guidelines and links, including the v2.13 signal
  API additions. The reconciled integration passed local regression;
  synchronize active feature branches with the reviewed develop baseline
  and track outstanding CI evidence in STATUS.md.

Exit: maintainer-reviewed documentation, no unresolved internal link
errors in changed documents, clean documentation-only diff and passing
required regression checks.

## 2. Architecture and dependency audit

- Inventory imports, public interfaces, dependencies, resource files
  and application boundaries; identify cycles and duplicated algorithms.
- Define permitted dependencies based on evidence; prioritize shared
  time, geometry, units and domain abstractions without speculative moves.
- Review historical branches individually; integrate location work
  against current APIs with tests. Do not merge old branches blindly.
- Static audit recorded; [target architecture](ARCHITECTURE_TARGET.md)
  drafted for review. Resolve open scientific ownership decisions and
  verify runtime/packaging closure before broad refactoring.
- Pause the broad architecture work at this checkpoint while the
  separate ShakeScenario application completion milestone proceeds.

Exit: a reproducible dependency inventory, a reviewed target graph,
identified compatibility risks and a prioritized remediation plan.

## 3. Scientific API consolidation (continuing)

- Identify API maturity, stabilize mature contracts, document shapes,
  physical units, errors, references and mutation behavior.
- Extend independent scientific benchmarks, regression tests and
  cross-platform CI; measure large-data and DAS performance.
- Keep user guides, API reference and examples comprehensive; derive
  the public Sphinx documentation from maintained sources where practical.
- Continue ShakeScenario end-to-end verification, WebUI and deployment
  work; keep reusable impact computations independent of the service.
- Develop optional spatial site characterization from GeoTIFF (regional
  Mori or European Vs30, DEM and other site parameters): sample WgsMesh
  into SiteCollection, validate CRS, units, coverage and NoData, record
  input hashes and sampling method; then integrate in ShakeScenario.
  Deferred beyond the current constant-reference-site integration.
- Evaluate agent usability with representative tasks using only a pinned
  release or commit and repository documentation. Measure correct API
  reuse, scientific results, invented interfaces, redundant code and
  reproducibility; do not infer success from generated code alone.

Exit per domain: documented supported APIs and limitations, justified
scientific references and passing regression/integration checks.
Consolidation is ongoing; packaging pilots need not wait for every
domain, but their own dependency closure must be reviewed.

## 4. Modular packaging (after audit)

Investigate independent Python distributions in a monorepo, retaining
the shared namespace and an optional aggregate installation. See
[ADR 0002](decisions/0002-modular-packaging.md). Prototype and test
installation, upgrade, uninstall, imports, resource loading, dependency
isolation and compatibility before migration. Extract applications
only where justified by their own lifecycle and boundaries.

Exit per distribution: independent clean installation and resource
access, compatible shared namespace, tested upgrade/uninstall behavior
and full relevant integration tests. No release without a migration
plan for existing users.

## 5. Optional agent integration (later)

Evaluate validated declarative workflow configurations, machine-readable
API discovery derived from authoritative sources, and optional tool
adapters such as MCP only where use cases justify them. Keep the
scientific core free of model/provider dependencies. Do not build
a parallel AI-only API or prematurely standardize an entire workflow
language.

Exit per adapter: a demonstrated use case, schema validation, unchanged
scientific results relative to the Python API, reproducible execution
and explicit permissions for external effects.
