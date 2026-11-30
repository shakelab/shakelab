# ShakeLab roadmap

[ShakeLab documentation](README.md) › Roadmap

Updated: 2026-11-30. This orders work; architectural contracts belong
in [ARCHITECTURE.md](ARCHITECTURE.md), evidence in [STATUS.md](STATUS.md).
Priorities are not release promises. Scientific work may proceed
alongside infrastructure work on separately scoped branches.

## 1. Development infrastructure (current)

- Separate durable design, normative conventions, engineering workflow,
  priorities and validation checkpoints.
- Establish a concise agent entry point, decision records and per-domain
  checkpoints for active work.
- Preserve existing guidelines and links; review before integration.

## 2. Architecture and dependency audit

- Inventory imports, public interfaces, dependencies, resource files
  and application boundaries; identify cycles and duplicated algorithms.
- Define permitted dependencies based on evidence; prioritize shared
  time, geometry, units and domain abstractions without speculative moves.
- Review historical branches individually; integrate location work
  against current APIs with tests. Do not merge old branches blindly.

## 3. Scientific API consolidation (continuing)

- Identify API maturity, stabilize mature contracts, document shapes,
  physical units, errors, references and mutation behavior.
- Extend independent scientific benchmarks, regression tests and
  cross-platform CI; measure large-data and DAS performance.
- Keep user guides, API reference and examples comprehensive; derive
  the public Sphinx documentation from maintained sources where practical.
- Continue ShakeScenario end-to-end verification, WebUI and deployment
  work; keep reusable impact computations independent of the service.
- Evaluate agent usability with representative tasks using only a pinned
  release or commit and repository documentation. Measure correct API
  reuse, scientific results, invented interfaces, redundant code and
  reproducibility; do not infer success from generated code alone.

## 4. Modular packaging (after audit)

Investigate independent Python distributions in a monorepo, retaining
the shared namespace and an optional aggregate installation. See
[ADR 0002](decisions/0002-modular-packaging.md). Prototype and test
installation, upgrade, uninstall, imports, resource loading, dependency
isolation and compatibility before migration. Extract applications
only where justified by their own lifecycle and boundaries.

## 5. Optional agent integration (later)

Evaluate validated declarative workflow configurations, machine-readable
API discovery derived from authoritative sources, and optional tool
adapters such as MCP only where use cases justify them. Keep the
scientific core free of model/provider dependencies. Do not build
a parallel AI-only API or prematurely standardize an entire workflow
language.
