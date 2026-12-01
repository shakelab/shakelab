# ADR 0002: Modular packaging direction

Status: accepted strategic direction, implementation pending
(2026-11-30). Individual package boundaries are not yet approved.

## Context

ShakeLab contains diverse scientific domains. Users and agents should
be able to install only relevant components while retaining familiar
imports. Separate repositories introduce coordinated releases and
cross-repository testing overhead.

## Decision and rationale

Investigate multiple independently installable Python distributions in
the existing monorepo, using native namespace packages (PEP 420) for
the common `shakelab` import namespace. Retain an aggregate
installation if practical. Prefer this incremental direction over
immediate repository fragmentation or permanently requiring all
dependencies for every domain.

## Consequences and prerequisites

Audit actual dependencies and public APIs first. Prototype the handling
of the current root initializer, version metadata, resource files,
entry points, namespace ownership and cross-distribution compatibility.
Verify install, upgrade, uninstall and import behavior in isolated
environments. Do not move modules or create distributions based solely
on this ADR. Application extraction is a separate decision.
See [roadmap](../ROADMAP.md#4-modular-packaging-after-audit) and
[PEP 420](https://peps.python.org/pep-0420/).
