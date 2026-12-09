# ADR 0003: Modular ecosystem strategy

Status: accepted strategic direction, implementation pending
(2026-12-09, maintainer design discussion). Supersedes
[ADR 0002](0002-modular-packaging.md). No individual distribution or
repository boundary is approved.

## Context and rationale

ShakeLab serves diverse scientific workflows. Selective installation
can reduce unnecessary dependencies, but excessive fragmentation
increases maintenance, version coordination and user friction.
A navigable organization of autonomous projects, inspired by Grafite,
is desirable in the long term. The existing monorepo enables atomic
changes while scientific contracts are being consolidated.

## Decision

Retain the monorepo during scientific and API consolidation. Design
coherent modules with explicit, acyclic dependencies and canonical
shared representations. Pilot independent Python distributions inside
the monorepo, then progressively extract mature components into
autonomous repositories where the benefits justify the costs.

Preserve familiar public imports under the common shakelab namespace.
Investigate PEP 420 namespace portions and an aggregate shakelab
installation alongside selective installations. Users should not need
to understand the repository topology or manually resolve dependencies.
Optional codecs, network clients, plotting and external integrations
should not become mandatory for unrelated scientific calculations.

Separate scientific domains, import namespaces, distributions and
repositories as distinct design decisions. A logical domain need not
have its own distribution or repository. Keep application orchestration
outside reusable scientific algorithms.

## Candidate boundaries and open questions

The [target architecture](../ARCHITECTURE_TARGET.md) contains the
working domain inventory and proposed dependency graph. Foundation
and Groundmotion are plausible first packaging pilots based on the
existing static audit, not verified independent installations.

Review shared event, source, rupture, site, intensity-measure and
layered-medium representations before freezing ownership. Evaluate
whether EarthModel belongs in the foundation or a separate package;
whether array and exploration should remain grouped; and whether
propagation, source physics, engineering/risk and I/O warrant separate
distributions. Avoid duplicating scientific models or making the
foundation a collection of unrelated domain algorithms.

ShakeScenario is a candidate autonomous application, but extraction
must not disrupt its operational completion or scientific validation.
Documentation, demonstrations, GUI and data repositories are possible
ecosystem complements, not required deliverables of this decision.

## Transition and acceptance

1. Refresh the dependency audit, including runtime and optional imports,
   resources, entry points and external dependencies.
2. Consolidate scientific ownership and public contracts in place.
3. Prototype independent wheels in the monorepo, starting with a
   reviewed foundation/Groundmotion candidate.
4. Test clean installations outside the source checkout, namespace
   coexistence, resource loading, upgrades, uninstalls, dependency
   isolation and numerical regressions. Include representative
   Signals, Array/Exploration and aggregate installation profiles
   when their boundaries are ready.
5. Approve each extraction separately, with compatibility constraints,
   release ownership, integration CI and migration guidance.

The eventual organization landing page should provide a concise
repository directory with responsibilities and links. The main
shakelab repository may coordinate aggregate packaging and ecosystem
integration; its precise role remains open.

## Consequences

The strategy does not authorize code moves, package publication,
repository creation or API changes. The static audit is evidence for
candidate selection, not proof of runtime independence. Independent
installation experiments remain pending. See the
[roadmap](../ROADMAP.md#4-modular-packaging-after-audit) for sequencing.
