# ShakeLab architecture and scientific design

[ShakeLab documentation](README.md) › Architecture

Updated: 2026-11-30. Sections 1–13 originate from development
guidelines v2.12 (2026-11-18), retained and clarified in this review.

This document defines durable architectural and scientific principles.
The normative conventions are in [CONVENTIONS.md](CONVENTIONS.md);
engineering practice and public API contracts are in
[DEVELOPMENT.md](DEVELOPMENT.md). [ROADMAP.md](ROADMAP.md) orders
planned work; [STATUS.md](STATUS.md) records evidence and open work.
These principles apply equally to human and AI contributors.

## Direction

ShakeLab aims to provide a modular, scientifically validated and
composable computational foundation for seismology, geophysics and
engineering, designed for human-driven and AI-assisted scientific
workflows. This is a design objective, not a claim that every existing
module has reached scientific validation or stable API status.

Scientific algorithms and data models are independent of AI providers,
user interfaces, network services and deployment configuration.
Agents discover, compose and invoke the same public Python APIs as
human developers. Optional adapters depend on those APIs, not the
reverse. Prefer explicit contracts, discoverable APIs and reproducible
examples to agent-specific abstractions. Maintain comprehensive user
documentation and interfaces.

## Current structure and target boundaries

At the inspected baseline the distribution is a single Python package,
with subpackages
for signals, seismicity, groundmotion, site, hazard, exploration,
engineering, graphics and libutils. The explicit static dependency
inventory is recorded in [ARCHITECTURE_AUDIT.md](ARCHITECTURE_AUDIT.md);
runtime and packaging checks remain open. The detailed scientific
boundaries in [ARCHITECTURE_TARGET.md](ARCHITECTURE_TARGET.md) are a
proposal, not normative contracts. The target direction is a shared foundation of
scientific primitives, domain algorithms and higher-level composition,
with applications and adapters above them. This is a conceptual
layering, not an assertion that current imports conform to it.

Independent distributions within the monorepo are the transition
strategy toward a modular multi-repository ecosystem. Preserve a common
Python namespace and simple aggregate installation as design goals.
See [ADR 0003](decisions/0003-modular-ecosystem.md). Distribution and
repository boundaries remain subject to review; none is approved by
this strategic direction alone.
Do not introduce a new core package, move existing modules or extract
applications until dependencies, resource ownership, API compatibility
and installation tests have been assessed.

This architecture is a target contract. Existing code may not yet
conform. Record deviations as technical debt or explicitly approved
exceptions; do not silently treat an implementation detail as a new
architectural rule. A domain-specific exception must state its scope,
scientific rationale and impact on interoperability.

## Contents

- [Part I. Architecture](#part-i-architecture)
- [Part II. Scientific semantics](#part-ii-scientific-semantics)

## Part I. Architecture

### 1. Project identity

ShakeLab is a modular scientific Python framework for seismology,
engineering seismology, monitoring, geophysical data processing and
related scientific and operational applications. It is expected to
expand into further scientific and technical domains.

The current modules, classes, formats and applications do not define
the boundaries of ShakeLab. They are implementations of the
architecture, not the architecture itself. ShakeLab must evolve as a
coherent scientific framework, not as a collection of scripts or
project-specific solutions.

Its design objectives are:

- scientific correctness and transparency;
- modularity, composability and reusability;
- clear separation of responsibilities;
- intentionally designed, reasonably stable public APIs;
- limited and justified dependencies;
- computational efficiency;
- applicability to both research and operational workflows.

ShakeLab is a library of functions for seismologists, geophysicists
and engineers. A feature should not merely solve its immediate use
case: whenever reasonable, it should become a reusable scientific
capability of the library. Modules that are not used by other parts of
the code base are still library functionality, and are maintained and
improved as such.

### 2. Scientific software first

Scientific meaning takes precedence over programming convenience.
Abstractions and APIs should reflect scientific concepts, not the
incidental structure of input files, user interfaces or individual
research workflows.

Important scientific assumptions must remain visible in the code and
in the API. Do not hide scientifically relevant choices behind
implementation details or unexplained defaults.

Scientific proposals are evaluated critically before implementation.
Check, as relevant: dimensional and mathematical consistency, physical
interpretation, limiting behavior, numerical stability, sensitivity to
sampling, validity range and compatibility with established
definitions. If a formulation is questionable, resolve the scientific
issue before embedding it in the library. Scientific coding is not
mere translation of an idea into Python.

### 3. Layers and dependency direction

Organize functionality by conceptual responsibility. A recurring
layering, from the top down, is:

```
user-facing interfaces and applications
        |
orchestration
        |
scientific algorithms
        |
domain abstractions
        |
low-level operations
        |
fundamental representations (primitives)
```

Dependencies flow downward: each layer may use the layers below it,
never those above. A lower-level component must remain usable without
importing the components that consume it. The scientific core must not
depend on any application, user interface, service or deployment.

Not every subsystem needs every layer. Do not create artificial layers
to reproduce the diagram; place each responsibility that genuinely
exists at the appropriate level.

Avoid circular dependencies. When one appears, first check whether a
responsibility sits at the wrong level. Local or dynamic imports are
acceptable for genuinely optional dependencies or deferred loading,
never to conceal a wrong structure. A lazy import does not reverse or
remove a dependency. If a convenience operation needs a higher layer,
place it in that layer or document and review an explicit architectural
exception; the lower layer must remain independently usable.

### 4. One canonical implementation

This is the fundamental principle of ShakeLab. Each scientific
operation has one authoritative implementation, placed at the lowest
level at which its meaning is complete and reusable. Higher levels
expose convenience interfaces, coordinate or apply the operation to
collections, and delegate to the canonical implementation:

```
canonical implementation         e.g. great_circle_distance()
        |
domain-object interface          e.g. WgsPoint.epicentral_distance_to()
        |
collection-level delegation
        |
high-level workflow, CLI, service, GUI
```

When a concept exists for individual objects and for collections, the
operation belongs to the element. Collections coordinate and delegate,
and add only behavior that genuinely belongs to the collection:
selection, grouping, synchronization, aggregation and cross-element
validation.

Scientific functionality first exists as a reusable Python API.
Scripts, command-line tools, notebooks, services, web and graphical
applications consume that API; they never reimplement it. One
scientific core, multiple access mechanisms.

### 5. Representation, computation and orchestration

Keep three concerns distinguishable. *Representation* defines what the
data or scientific objects are. *Computation* implements
transformations, measurements, models and algorithms. *Orchestration*
decides which components are used and in which order.

Do not embed workflow decisions inside scientific algorithms, and do
not duplicate scientific calculations inside orchestration code.

More generally, each class, function and module has one clear
responsibility: parsers parse, converters convert, calculators
calculate, aggregators aggregate, renderers render, clients
communicate, orchestrators orchestrate. These are not naming rules;
the point is that distinct responsibilities remain separable. A class
that manages representation, computation, configuration, persistence
and visualization at once is crossing boundaries.

### 6. Domain objects and data representation

Represent meaningful scientific concepts explicitly rather than
propagating loose dictionaries, tuples or unrelated arrays. A domain
object represents a coherent concept, maintains its invariants,
exposes the operations that naturally belong to it and separates
internal representation from external use.

Domain objects are not universal service containers. An object
representing scientific data does not need to read every format,
implement every analysis, render itself, manage configuration or
orchestrate workflows. Place such operations in the appropriate
conversion, scientific, I/O or orchestration layer.

Conversely, do not introduce custom classes when a scalar, a NumPy
array or a standard collection already expresses the concept clearly.
Use NumPy arrays where array semantics are natural, preserve dtype
intentionally and state expected shapes where ambiguity could produce
wrong results.

### 7. Generality, composition and extensibility

Functionality should be reusable beyond the dataset or project that
motivated it. Avoid assumptions about one experiment, station,
network, region, dataset, file location, deployment or workflow,
unless they are intrinsic to the scientific concept.

Avoid premature abstraction as well. Generalize when there is a
genuine conceptual commonality, not because two pieces of code look
similar. Prefer small abstractions that can evolve over frameworks
designed for hypothetical requirements. The target is simple, general,
explicit and composable, not maximally abstract.

Build complex functionality by composing small operations with clear
semantics, each independently useful, rather than monolithic functions
that mix loading, preprocessing, calculation, visualization and
export. High-level convenience workflows compose canonical operations;
they are not alternative implementations.

When several implementations play the same conceptual role (formats,
ground-motion models, providers), define a small contract around that
role, so that consumers do not grow chains of implementation-specific
conditionals. Choose the simplest mechanism that expresses the
contract: a documented convention, duck typing, a `typing.Protocol`, a
base class or composition. Do not create abstract base classes
preemptively.

Before adding functionality, classify it as general scientific,
domain-specific but reusable, application-specific, deployment
configuration or one-off analysis, and place it accordingly. When an
application reveals a missing general capability, extract the
scientific concept rather than moving the application workflow into
the core.

New scientific domains are not forced into existing abstractions
because those abstractions exist. Decide whether the new functionality
uses existing primitives, extends an existing domain, belongs as a
sibling domain or needs a new abstraction. Reuse a concept when its
semantics match, not when its data structure looks similar. The
architecture grows by adding coherent components, not by overloading
existing ones.

---

## Part II. Scientific semantics

### 8. Scientific explicitness and metadata

Make scientifically relevant conventions explicit: units, coordinate
systems, reference frames, time references, sign conventions,
component orientation, normalization, sampling conventions, model
definitions and reference quantities. Where several conventions exist
in practice, state which one ShakeLab implements and apply it
consistently. The conventions adopted library-wide are listed in
[CONVENTIONS.md](CONVENTIONS.md); a module that needs a different one
must declare it.

Metadata read from a source may provide defaults, but explicit user
input takes precedence over metadata-derived or inferred values, and
the precedence must be predictable. Distinguish mandatory, optional,
inferred and explicitly provided values. Do not silently override
explicit parameters with metadata, and do not invent missing mandatory
information. Inference is acceptable only when it is scientifically
well defined and documented.

### 9. Units and physical quantities

Physical quantities keep clear semantics. Units are stated in the API
and documentation, never left to be inferred from variable names.
ShakeLab uses SI units internally, with a short list of declared
exceptions where established practice requires it
([conventions, Units](CONVENTIONS.md#3-units)).

Conversions happen at identifiable boundaries (I/O, a named conversion
function, a clearly named property such as `depth_km`), never repeated
or hidden across several layers. Scientifically different quantities
remain distinct even when their arithmetic is similar: organize code
by physical meaning, not by similarity of formulas.

### 10. Time semantics

Time is scientific data, not a generic scalar. Distinguish absolute
time, relative time, duration, sampling interval and sample index, and
make conversions between them explicit. Absolute times have a
well-defined reference system and deterministic semantics; ambiguous
timestamps are not accepted. Operations that change temporal extent,
sampling or reference time update or preserve the related metadata
consistently. The concrete time conventions are in
[conventions, Time](CONVENTIONS.md#1-time).

### 11. Spatial and coordinate semantics

Coordinates are scientific data, not generic vectors. Distinguish
geographic, projected and local metric coordinates, distances,
directions, orientations and reference frames. Coordinate
transformations are explicit and centralized in the geodetic module.
Quantities in incompatible reference systems are never combined
silently. The concrete conventions, including the order of coordinates
and the vertical reference, are in
[conventions, Space and coordinates](CONVENTIONS.md#2-space-and-coordinates).

### 12. Scientific algorithms and numerics

When implementing a scientific method: understand its mathematical
formulation, assumptions and validity domain; define its inputs and
outputs; map mathematical quantities clearly to code; keep it separate
from I/O and visualization; handle meaningful boundary conditions. Do
not alter an established formulation because another form is easier to
implement. If ShakeLab deliberately implements a particular variant,
say so and cite the reference.

Do not assume that mathematically equivalent formulations are
numerically equivalent. Pay attention to precision, conditioning,
overflow and underflow, boundary effects, missing values, array shapes
and unnecessary copies. Vectorize with NumPy when it improves clarity
and efficiency, not when it obscures the algorithm without a
measurable benefit.

### 13. Reproducibility

Deterministic calculations must be reproducible within justified
numerical tolerances. Stochastic methods (sampling,
simulations, Monte Carlo, random meshes) take an explicit seed,
through a parameter named `seed` (an integer, `None` for a
non-reproducible run, or a `numpy.random.Generator`), and never use
the global NumPy or Python random state
([conventions, Random numbers](CONVENTIONS.md#5-random-numbers-and-reproducibility)).
Library code does not depend on wall-clock time, environment variables
or the iteration order of unordered containers in ways that change
scientific results without explicit input. Capture the effective
parameters, input and model identities, software version or commit,
random seed or initial generator state where relevant, and numerical
environment in reproducible workflows. A seed alone is not a guarantee
of identical results across versions, platforms or changed algorithms.
See [CONVENTIONS.md](CONVENTIONS.md) for the numerical conventions.

---
