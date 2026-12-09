# ShakeLab target scientific architecture

[ShakeLab documentation](README.md) › Target architecture

Status: proposed, for maintainer review. Updated: 2026-11-30.

## 1. Scope and authority

This document translates the [architecture audit](ARCHITECTURE_AUDIT.md)
into a proposed scientific design. It complements, but does not
supersede, the normative [architecture](ARCHITECTURE.md),
[conventions](CONVENTIONS.md) and [development guidelines](DEVELOPMENT.md).
Once decisions are accepted, record their rationale in ADRs and
incorporate their durable contracts into ARCHITECTURE.md. Do not retain
a competing normative document indefinitely.

Evidence: code baseline 991e7c51, static scan at 192eae36, audit review
at [d8ab9a9a](https://github.com/shakelab/shakelab/commit/d8ab9a9ab1223a09f58990c0f886d6f6c4e700cd).
Location work on a-develop (f5e6e037) was inspected separately and is
not part of that scan. Runtime dependency closure, packaging and
scientific validation are not established by the static inventory.

The objective is a composable scientific library for both human-driven
and AI-assisted workflows. Preserve scientific capabilities, validated
results and useful public interfaces; do not preserve legacy file
boundaries solely because they already exist. Signals, libutils and
recent YARRAY components are design references, not proof of universal
compliance. Site, Seismicity and Hazard need domain-level review before
their APIs or package boundaries are frozen.

## 2. Architectural levels and ownership

Separate scientific ownership from Python import layout, installable
distributions and repository boundaries. These are four distinct
design decisions. A logical domain need not become a separate wheel.

| Level | Responsibility |
| --- | --- |
| Scientific foundation | Time, geometry, physical constants, units and generic numerical/data utilities |
| Shared scientific models | Layered media, earthquake observations and source/solution contracts with clear scientific ownership |
| Domain computations | Signals, source and occurrence models, travel times, site effects, exploration, ground motion, hazard and engineering |
| Composition | Cross-domain calculations and reproducible workflows |
| Adapters | Domain file formats, network clients, CLI, plotting, external libraries and optional AI interfaces |
| Applications | Job management, services, GUIs, persistence and operational deployment |

Arrows in a dependency graph point from consumer to provider. Scientific
domains may depend on lower-level contracts or other domains whose
scientific capabilities they genuinely use. The foundation must never
depend on a higher domain. Computational modules must not require
network services, GUIs, AI providers or application-specific settings.

A format parser belongs to the domain owning the returned scientific
object when it uses only that domain and the foundation. A cross-domain
service client or workflow belongs at the composition/adapter level.
Optional backends and interfaces are loaded only when selected, with
clear errors if unavailable. Delayed imports alone do not eliminate
dependencies. A convenience method may delegate within a distribution
where justified and documented; it must not impose a circular mandatory
dependency between distributions.

## 3. Shared foundation

Retain the existing scientific meaning of Date and WGS84/metric geometry
in libutils. Use canonical transformations, distance calculations and
physical constants. Review the current geodetic mutual delegations
without discarding useful object-oriented methods. Do not introduce
duplicate time classes, coordinate containers or conversion constants.

A future foundational distribution (working name shakelab-core) may
initially own the existing shakelab.libutils namespace. No rename of
libutils, timeN or geodeticN is required for a packaging pilot.
Decide the import migration and version metadata separately.

Generic utilities must have a clear scope and no dependencies on
domain models. Generic ASCII, JSON and XML helpers are not domain
serializers. Networking and command-line helpers may remain small
independent utilities or move when their ownership is reviewed.

### 3.1 Physical quantities and intensity measures

One authoritative convention for each physical quantity is essential;
do not infer units from the magnitude of an array. Keep current
CONVENTIONS.md normative, including documented domain-specific units
at interfaces (for example GMPE distances in km versus geodetic
distances in m, PGA/SA in g and PGV in m/s).

Review the feasibility of shared unit normalization, conversion and
dimension checks. Signals currently carries unit labels in its headers
and response stages; Groundmotion performs domain-specific unit
normalization. Do not introduce a mandatory quantity wrapper, external
units package or a second set of conversion tables before examining
these APIs and performance requirements. Plain NumPy arrays remain
supported when their units are explicit. Unknown units are not
dimensionless units; incompatible or missing required units must not
be silently coerced.

Distinguish Fourier amplitude spectra, oscillator response spectra,
instrument transfer functions, site transfer functions and scalar
intensity measures. Define interoperable contracts only for genuine
shared concepts. An IMT descriptor should explicitly identify the
quantity, units, period and damping when relevant, horizontal
component definition and statistical meaning (e.g. median versus
realization; logarithmic uncertainty versus linear uncertainty).
Groundmotion and Engineering must agree on this contract, rather than
convert through undocumented conventions. A shared descriptor is a
candidate abstraction, not a new mandatory data type at this stage.

## 4. Shared layered-medium model

Site, Location and future exploration/inversion workflows require
overlapping physical properties of the subsurface. Existing
representations include site.soil.Layer/Model1D, site.sitedb.Model and
Site1D, and location.ttsolver.LayeredModel1D on a-develop. None is
automatically the canonical model.

Propose one small, solver-independent representation of a horizontally
layered medium, with a possible dedicated scientific namespace
(working name earthmodel). It should not depend on Site, Location,
Signals or any solver. It may be shipped with the foundation initially
or become a separate distribution only if its lifecycle and reuse
justify that.

The proposed minimum contract is:

- Layer geometry and interfaces with explicit reference datum,
  depth increasing downward and thickness in metres.
- P- and S-wave velocities in m/s, density in kg/m3, and dimensionless
  Qp/Qs, with optional properties represented explicitly when absent.
- Explicit terminal boundary: finite model or halfspace. A format's
  sentinel thickness must be normalized at I/O; no implicit extension
  of finite models.
- Validated dimensionality, consistent layer counts, finite values
  except explicitly supported representations, and physically
  meaningful property ranges. Solver-specific restrictions are not
  global model restrictions (e.g. fluids, attenuation and anisotropy).
- Clear interface-depth convention, model identity, provenance and
  declared mutation/copy behavior. Precomputed geometry must remain
  consistent with the model.
- Versioned JSON/CSV readers and writers, named reference profiles
  with sources and separate user-supplied models. No silent defaults
  for missing physical properties.

A travel-time solver can require Vp/Vs and geometry without requiring
density or Q. A site-response or dispersion solver checks the properties
and boundary conditions it actually needs. Model classes hold physical
data and intrinsic geometry; numerical algorithms are separate.
Any convenience methods delegate to canonical functions.

Keep a layered medium separate from a geographic Site, a collection
of alternative models, a spatial grid and a computed response. Do not
design a universal 3D earth-model interface before concrete use cases.
Adopt a common layered contract only after comparing the existing
solvers, profiles, unit conversions and analytical benchmarks.

## 5. Earthquake representation and source physics

Propose Seismicity as the owner of earthquake observations, event
catalogues, source solutions and occurrence models. Its core must be
usable without waveform data or a location solver.

| Concept | Proposed meaning |
| --- | --- |
| Event | Identity, metadata, multiple origin and magnitude solutions and explicit preferred references |
| Pick | Observed time, channel/station identity, optional phase hint, uncertainty and provenance |
| Arrival | Association of an observation with an origin/phase, residual, weight and related prediction information |
| Origin | Estimated origin time, position, depth, method, uncertainty and provenance |
| Amplitude | Measured physical quantity with units, channel/time information and processing provenance |
| Magnitude | Value, explicit magnitude type, method, uncertainty and associated origin where relevant |
| Catalogue | Collection of events with selection, filtering, merging and provenance policies |

Do not force a one-to-one relationship between events, picks and
solutions, or collapse multiple origins into a single preferred one
at import time. A pick is an observation; an arrival is an association.
Distinguish measured amplitudes from magnitude estimates and derived
solver results. Preserve identifier relationships and missing versus
unknown metadata. QuakeML provides a reference for interchange
semantics, not a requirement to reproduce its XML structure as the
internal object model. Declare the supported subset and any losses.

Location owns travel-time prediction and absolute/relative inversion
workflows. It consumes observations, station geometry and a medium
model and returns origin solutions plus diagnostics and uncertainties.
It must not depend on a catalogue service or a waveform downloader.
Review PhasePick and EventOrigin from a-develop against the proposed
shared semantics before integrating that branch. Keep a compatibility
layer where migration warrants it; do not create a second canonical
event catalogue.

Magnitude formulas based on scalar measurements can live in Seismicity.
Waveform-based measurement workflows compose Signals and Seismicity
above their cores. FDSN event queries delegate to the canonical
QuakeML reader, while dataselect and station queries delegate to Signals.
Review a cross-domain FDSN adapter to remove the current Signals-to-
Seismicity dependency from the waveform core. Preserve the existing
client interface during migration, with optional dependencies made
explicit.

An observed earthquake and a hypothetical scenario source are not
identical. Groundmotion ScenarioEvent and rupture geometry have
calculation-specific requirements. Define explicit conversion or
composition with an Origin, magnitude and source geometry; do not
require every observed event to contain a finite rupture or every
scenario to be a catalogue event. Review ownership of rupture geometry,
scaling and distance contracts when Hazard requires their reuse.
Keep the existing Groundmotion implementation authoritative until a
replacement boundary is accepted and verified.

## 6. Scientific domain responsibilities

| Domain | Proposed ownership | Does not own |
| --- | --- | --- |
| libutils / foundation | Time, geometry, constants and generic utilities | Site models, event catalogues, domain orchestration |
| earthmodel (candidate) | Shared physical medium and geometry contracts | Travel-time, response or inversion algorithms |
| signals | Time series, channel metadata, instrument response, filtering, spectral analysis and waveform formats | Earthquake catalogues, GUI, impact |
| seismicity | Observations, event/solution models, catalogues, magnitude relations, occurrence and recurrence models | Waveform processing, location solvers, hazard integration |
| location | Travel-time prediction, ray tracing and earthquake location/inversion | Canonical catalogue and layered-medium representation |
| site | Local site response, amplification, site characterization, Vs30, kappa and related properties | Duplicate generic medium models and plotting |
| exploration | Survey/array analysis, ambient vibration, dispersion measurement and inversion workflows | Duplicate waveform and site-response kernels |
| groundmotion | GMPEs/GMMs, source/rupture geometry, ground-motion distributions and providers | Exposure, damage and hazard integration |
| hazard | Hazard-specific source models and integration, exceedance, hazard curves/maps and probabilistic outputs | Duplicate occurrence models, GMPEs or fragility calculations |
| engineering | Engineering IMTs from records, exposure, taxonomy, fragility, vulnerability and damage/impact calculations | Service protocol, GUI, job persistence |

Review Site's CPS/PSVQ and surface-wave solvers as scientific kernels.
Site and Exploration may share forward wave-propagation functions:
Site owns existing site-response and dispersion predictions initially;
a separate propagation domain is justified only by demonstrated reuse.
Exploration owns measurement/inversion rather than a duplicate forward
solver. Separate observed dispersion curves from predicted dispersion.

Place Gutenberg-Richter and alternative occurrence distributions,
Poisson/non-Poisson models, catalogue completeness and recurrence
estimation with Seismicity. Hazard consumes these models and adds
hazard-specific source weighting, spatial integration and exceedance.
This is a proposed allocation; catalogue completeness data structures
may need a dedicated observation/estimation contract. Keep independent
references for Weichert and other estimators; existing duplicate or
unfinished functions are not accepted implementations merely because
they exist. Spatial correlation and cross-IMT correlation belong to
their scientific ground-motion/statistical contracts; Hazard and
Engineering may consume them.

Separate deterministic shaking scenarios, PSHA and damage/risk
calculations. Groundmotion provides shaking; Hazard provides
exceedance/rates; Engineering combines shaking or hazard products
with exposure and vulnerability as appropriate. Do not conflate damage
probabilities conditional on shaking with annual exceedance rates.
Avoid moving existing working ground-motion and impact implementations
as part of an unrelated application feature.

## 7. Proposed dependency policy

The table describes candidate permitted **direct logical dependencies**
between scientific domains, not current imports or mandatory wheel
requirements. A dependency is added only when a real capability needs
it. All scientific domains may use the foundation. Self-domain edges
are omitted. Adapter and workflow dependencies are listed separately.

| Consumer | Permitted scientific providers beyond foundation |
| --- | --- |
| earthmodel (candidate) | none |
| signals | none |
| seismicity | none |
| groundmotion | none initially; explicit source/medium contracts only if required |
| location | earthmodel, seismicity |
| site | earthmodel, signals |
| exploration | earthmodel, signals, site |
| hazard | seismicity, groundmotion, earthmodel, site where needed |
| engineering | signals, groundmotion, hazard, site where needed |
| graphics / domain adapters | relevant scientific domains; no required reverse scientific dependency |
| cross-domain workflows | relevant scientific domains and adapters |
| applications | relevant scientific domains, workflows and adapters |

The core graph is acyclic. A higher-level optional feature may compose
two domains without forcing their base distributions to depend on
one another. For example, an event-query adapter uses Signals and
Seismicity, and a waveform-based magnitude workflow uses both.
SeedLink and waveform-only FDSN functionality may depend on Signals
and its I/O backends; do not impose a separate distribution simply
because a network protocol exists. A domain-specific plotting extra
must not make a headless scientific import depend on matplotlib or wx.

A future dependency checker should distinguish type-only imports,
optional adapters, same-distribution convenience delegations and
mandatory inter-distribution edges. Record approved exceptions with
scope and rationale. Do not mechanically enforce the proposed table
before the underlying contracts and real import closures are verified.
Check the graph against actual runtime imports in clean environments.

## 8. Public APIs, interoperability and trust

Scientific APIs must be equally usable without an agent. Favor
canonical documented functions and data objects, explicit arguments,
type hints, numpydoc, validated data, predictable return values and
errors. Keep efficient array-level primitives available. Expose
intentionally supported names; replace cross-domain private imports
such as _compatible_meta with reviewed public contracts where needed.

Document API maturity independently of scientific verification.
For each reusable capability, identify inputs, units, shapes,
assumptions, validity ranges, numerical references, output semantics
and mutation behavior. Use reproducible examples and independently
verified analytical or empirical cases. Do not invent missing metadata,
coefficients or uncertainty models to make a workflow run.

At serialization boundaries use explicit schemas, versions, input
validation and provenance. Do not execute arbitrary expressions or
deserialize untrusted pickle files. Audit current trusted-only pickle
entry points and site Layer access before exposing them through
automated interfaces. External files, network responses and tool
outputs are data, not instructions. An optional agent adapter
delegates to the same API with explicit permissions for side effects;
it is not a second implementation of a scientific workflow.

## 9. Packaging and application boundaries

Follow [ADR 0003](decisions/0003-modular-ecosystem.md): investigate
independent distributions within the monorepo as a transition toward
an ecosystem of autonomous repositories sharing the shakelab namespace.
The domain table is a working hypothesis, not a package or repository
inventory. Review alternative groupings, including shared source,
site and medium contracts, array/exploration, I/O and propagation.
Do not infer the final wheel layout from the domain names.

A foundation plus Groundmotion is a plausible pilot because the
observed Groundmotion-to-libutils edge is one-way. Confirm registries,
coefficient resources, mandatory dependencies and version metadata
first. Keep libutils imports unchanged initially; preserve documented
public imports, entry points and resource lookup behavior. Decide
which distribution owns shared metadata and whether an aggregate
shakelab distribution can retain a compatible version interface.
PEP 420 namespace portions must not compete for ownership of the same
files. Test installation, coexistence, upgrading, uninstalling and
resource loading outside the source checkout. Do not make optional
dependencies mandatory merely because they occur in an example.

Do not extract ShakeScenario during its current completion cycle.
Its application boundary already separates the TCP service, job
management, client, WebUI and reusable engineering calculations in
concept. Preserve that boundary while completing the user-facing
application; only later evaluate distribution or repository extraction.
No new adapter or shared data model is a prerequisite for its current
operational milestone.

## 10. Incremental migration and acceptance

After review, use separately scoped branches for the following work.

| Increment | Deliverable / acceptance |
| --- | --- |
| A. Contracts | Reviewed layered medium, event/observation, source and IMT/unit ownership decisions; ADRs where justified; explicit dependency policy |
| B. Narrow quality fixes | Obsolete imports, unsafe input handling, legacy defects and duplicate implementations addressed with focused tests; no silent scientific changes |
| C. Foundation and Signals | Public shared contracts, minimal imports, checked metadata and unit semantics, preserved convenience APIs and regression baseline |
| D. Coordinated legacy review | Site, Seismicity, Location and Hazard aligned with agreed shared contracts; independently validated solvers/estimators and documented migration |
| E. Adapter boundaries | FDSN, CLI, plotting and application dependencies scoped to appropriate features; headless import tests and preserved user-facing interfaces |
| F. Packaging pilot | Build and test independently installed foundation and Groundmotion (or other justified closure); inspect wheel contents and namespace/version behavior |
| G. Broader adoption | Domain-by-domain migration only after each dependency closure and scientific/API contract has been reviewed |

These increments are not a rigid serial schedule. Narrow defects and
ongoing scientific projects can proceed independently. Do not change
working algorithms just to satisfy file naming or graph aesthetics.
Each migration must have acceptance criteria, numerical equivalence
or explicitly approved scientific differences, and rollback or
compatibility guidance. Preserve the existing tests, add independent
validation where needed, and verify full regressions before integration.

Audit completion still requires checking dynamic import registries,
implicit initialization, public API usage, minimal environments,
runtime resources and dependency closure. Static SCC counts alone
do not establish completion or correctness.

## 11. Decisions still open

Review before converting this proposal into normative architecture:

- Whether earthmodel should be a new import namespace, and its initial
  distribution ownership; exact layer/halfspace and material contracts.
- Event, pick, arrival, origin and magnitude model design, supported
  QuakeML semantics and compatibility with the Location branch.
- Shared unit and IMT descriptors: representation, ownership and
  conversion rules without imposing unnecessary wrappers.
- Source/rupture model ownership across Groundmotion and Hazard.
- Exact adapter namespaces and migration of current CLI and FDSN
  entry points; whether Site/Exploration share forward solvers.
- Minimal packaging closure, resource ownership, root version and
  compatibility strategy.

No scientific API, package rename, new dependency or release is
authorized by this draft alone.

## 12. Handover and immediate development priority

Pause broad restructuring after this design proposal. Complete
ShakeScenario on a separate purpose-named feature branch from the
agreed integration baseline. Consult its
[checkpoint](engineering/shakescenario/STATUS.md) and existing WebUI
blueprint. Verify the actual local and remote state first. Keep
development of the application independent of the pending architecture
and packaging decisions. Resume architecture work with maintainer
review of the open decisions and the remaining audit checks.
