# ADR 0001: Canonical scientific implementations

Status: accepted existing principle (recorded 2026-11-30).
Source: development guidelines v2.12, section 4.

## Context

Multiple access paths (Python objects, workflows, CLI, services and
applications) must not diverge in scientific meaning or numerical
results.

## Decision and rationale

Use one authoritative implementation per scientific operation at the
lowest layer with complete scientific meaning. Higher layers delegate
and compose. Avoid independent implementations in applications or AI
adapters. This is preferable to duplicated application-local algorithms
because it centralizes verification, correction and scientific semantics.

## Consequences

Public convenience APIs remain useful, but they must delegate. Existing
duplication is technical debt to review incrementally. This decision
does not establish that the current code fully complies.
See [architecture, section 4](../ARCHITECTURE.md#4-one-canonical-implementation).
