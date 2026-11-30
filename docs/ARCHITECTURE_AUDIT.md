# ShakeLab architecture audit

[ShakeLab documentation](README.md) › Architecture audit

Status: complete static inventory received and interpreted; target
architecture and runtime/package verification pending.
Updated: 2026-11-30.

## Scope and baseline

The scientific code is pinned to 991e7c51; the documentation baseline
is [57763f2b](https://github.com/shakelab/shakelab/commit/57763f2b28e9e992ade99c250d4b7cd6627c065c).
The developer reported 2924 tests and 5 subtests passed in 63.30 s
and a clean git diff --check. [CI](https://github.com/shakelab/shakelab/actions/runs/46392977562)
completed successfully. These results establish regression evidence,
not blanket scientific validation.

This audit is observational. Do not move modules, change numerical
behavior, introduce distributions or remove historical modules in this
increment. Compare the implementation with ARCHITECTURE, CONVENTIONS
and DEVELOPMENT. Distinguish observed facts from proposed boundaries.

## Initial repository inventory

The inspected Git tree contains 168 Python files under shakelab,
including the root initializer. Counts include examples, application
code and historical files, not only public scientific modules.

| Domain | Python files |
| --- | ---: |
| engineering | 41 |
| signals | 39 |
| groundmotion | 21 |
| exploration | 17 |
| libutils | 17 |
| site | 14 |
| seismicity | 7 |
| graphics | 6 |
| hazard | 5 |
| package root | 1 |

The distribution is currently monolithic. NumPy, SciPy, requests and
cymseed3 are mandatory metadata dependencies. matplotlib, wxPython
and Flask are optional extras. Six CLI entry points include three
ShakeScenario commands. The distribution includes JSON/XML and
other data resources as well as WebUI assets; these must be assigned
to their owning distribution before packaging changes.

## Targeted source findings

| Finding | Evidence at baseline | Priority / next check |
| --- | --- | --- |
| Geodetic convenience back-dependencies | libutils/geodeticN/primitives.py imports transform and distance inside methods; distance.py imports WgsPoint and transform | Review contract exceptions and avoid duplicated formulas; not necessarily an import-time failure |
| Signal representation and derived data | signals/base.py imports Spectrum, Spectrogram and CircularStream lazily; spectrum.py imports Record and private _check_units | Keep common signal ownership; assess whether private helper belongs in a lower-level module |
| Signal I/O and data model | signals/base.py delegates read/write to io.py; io.py imports Record/StreamCollection in functions and loads format modules dynamically | Separate lexical cycles from runtime import failures; keep I/O contract and assess optional codec dependencies |
| FDSN spans domains | signals/fdsnws/client.py imports EqDatabase and parse_quakeml inside event methods | Review whether seismicity is a dependency of the complete signals distribution or the FDSN adapter is separately installable |
| Site response uses signals | site/response.py imports Spectrum | Review whether the spectral result is fundamental signal functionality; no independent site package without declared dependency or deliberate API design |
| Exploration and plotting | exploration/yarray/cli.py loads graphics.yarray in commands; graphics/yarray.py imports YARRAY result and configuration types | CLI/plotting adapter boundary, not evidence that scientific exploration depends on graphics |
| Optional external libraries | graphics/mpl.py and site/graphics.py import matplotlib at module scope; graphics/yarray.py imports it inside plotting functions | Check import behavior without extras; do not conclude that core import fails without testing |
| Native codec | signals/libio/cymseed.py imports cymseed3; TDMS implementation inspected uses stdlib and NumPy | Check which formats require native dependencies and test minimal installations |
| Legacy/public API hygiene | engineering/gmdata contains dated associator copies; examples and validation scripts occur inside package; selected older modules lack explicit __all__ | Inventory references and external compatibility before archiving/moving; do not delete based on names |
| Serialization trust boundary | signals/io.py and seismicity/catalogue.py contain pickle readers | Verify explicit opt-in and trusted-input requirements; never deserialize untrusted pickle supplied by an agent |
| Application boundary | engineering/shakescenario contains TCP protocol, persistence, CLI, product upload and Flask WebUI | Separate service/UI dependencies from reusable engineering, groundmotion and domain contracts after full import audit |

These were targeted source observations preceding the full scan. Some
are legitimate convenience interfaces rather than defects. No import
cycles, API violations or security vulnerabilities are declared solely
on the basis of names or lexical imports.

## Candidate packaging direction (not approved boundaries)

- A shared foundation derived from time, geometry, constants and
  other genuinely shared primitives. Avoid a general-purpose dumping
  ground or prematurely changing imports.
- Signals, seismicity, groundmotion, site, hazard, exploration and
  engineering remain candidate scientific ownership boundaries.
  Their actual dependency closure and resources must be established.
- Graphics and application adapters depend on scientific capabilities.
  Consider ShakeScenario as a separately installable application
  once contracts and entry points permit. Preserve reusable impact
  computations in the scientific library.
- Retain the shared namespace according to the accepted packaging
  direction (ADR 0002). Do not implement PEP 420 yet.

## Reproducible scan

From the repository root, with Python 3.10 or later:

```sh
python tools/audit/architecture.py > /tmp/shakelab-architecture-audit.json
```

The standard-library scanner does not import ShakeLab, install packages
or execute scientific algorithms. Its JSON contains source paths and
hashes, lexical import edges with line numbers, external import roots,
dynamic import candidates, explicit __all__ markers, tracked resources
and strongly connected components for direct, eager and potential
runtime imports. It distinguishes TYPE_CHECKING and function-local
imports, and lists implicit parent-package initialization separately.

Static analysis is conservative: conditional imports, re-exports,
module registries, implicit initialization, optional dependencies
and actual runtime import behavior need follow-up review. An SCC in
the domain graph is not proof of an import-time cycle. The scanner was executed by the maintainer on a clean checkout at
192eae36 using Python 3.14.7 on macOS. Its JSON output was examined
in full; the scanner has not yet been regression-tested independently.

## Full static scan: results

Input: maintainer-supplied shakelab-architecture-audit.json, generated
at [192eae36](https://github.com/shakelab/shakelab/commit/192eae363ad47086973b640b34976d73c79ea717).
No parse errors. The 168 files contain 94,020 physical lines, including
comments, documentation and examples. The 1,673 import records include
706 resolved internal records, 815 standard-library records, 146
external records and six unresolved internal records. The scanner
emits one record per imported name, not per statement. Deduplicating
resolved internal source-target pairs (excluding self edges) gives
327 pairs including typing imports, 326 excluding typing-only imports,
and 269 excluding function-local imports as well. These are lexical
graphs, not runtime traces.

### Cross-domain dependency graph

Arrows are from importing domain to imported domain.

| Domain | Observed targets (non-type-checking) |
| --- | --- |
| libutils | none |
| hazard | none |
| seismicity | libutils |
| signals | libutils, seismicity, package root |
| groundmotion | libutils |
| site | libutils, signals |
| exploration | libutils, signals, graphics |
| engineering | libutils, signals, groundmotion |
| graphics | exploration, signals |

There are 15 directed cross-domain edges including the package root
version lookup in FDSN transport. The only domain-level SCC is
exploration/graphics. All four imports of graphics from exploration
occur in YARRAY CLI functions (lines 594, 759, 837, 985); removing that
adapter edge leaves an acyclic explicit domain graph. The core
exploration algorithms need no reverse dependency on graphics in the
observed graph. Preserve the CLI and existing plotting interfaces;
assign their dependencies to an adapter or optional installation
rather than remove useful functionality.

### Module-level SCCs

There are no nontrivial SCCs in the scanner's direct or eager explicit
import graphs. Six occur when function-local runtime candidates are
included:

| Group | Members (within domain) |
| --- | --- |
| Geodetic | distance, primitives, transform |
| Signals waveform | base, circular, io, spectrogram, spectrum |
| Signals metadata | metadata, respfile, stationtext, stationxml |
| YARRAY data | data, io |
| YARRAY spectral analysis | beamforming, statistics |
| YARRAY performance | operational, performance, response |

These are mostly reverse delegations from data objects to operations
or adapters. Review their ownership and documented exception status;
do not remove useful methods merely to obtain an acyclic file-level
graph. Distribution-level mandatory dependencies must be acyclic.
Implicit package initialization, dynamic registrations, re-exports
and actual import-order behavior remain to be tested.

### External dependencies and unresolved imports

The scan reports 12 external import roots. NumPy occurs in all nine
domains; SciPy in engineering, exploration, groundmotion, hazard,
libutils, signals and site. Requests occurs in seismicity.isctools;
cymseed3 in signals.libio.cymseed; Flask in ShakeScenario WebUI.
Matplotlib and wx are interface dependencies (and matplotlib is
also imported by a groundmotion example and site.graphics).
IPython is guarded by a try block in graphics.wxbase. certifi is a
conditional TLS-related import in FDSN transport. Import statements
alone do not establish install requirements or runtime optionality.

The three OpenQuake imports in site/sitedb.py:26-28 refer specifically
to openquake.srtk, not hazardlib. This dependency is not declared in
pyproject.toml and belongs to a historical site implementation.
Review rather than add it blindly to the main distribution.
The unqualified exposure/fragility imports in embedded examples are
local-script candidates, not evidence for third-party dependencies.

Six unresolved records correspond to four distinct statements:

- engineering/gmdata/test_groundmotion.py:30,33: obsolete module paths.
- engineering/shakescenario/imts/build_example.py:1: obsolete IMT path.
- engineering/taxonomy/taxonomy_tree.py:55: TYPE_CHECKING relative
  import of fragility from the taxonomy package.

Check references before retiring examples or correcting imports. Do
not imply that the main regression suite exercises these paths.
Dynamic import candidates occur in the GMPE registry (one) and
signals.io (two); inspect registry mapping and test each backend.

A public-API marker (__all__) occurs in 98 of 168 files, including
38/39 Signals files, 16/17 libutils files, 14/17 Exploration files,
15/21 Groundmotion files, 9/41 Engineering files, 5/14 Site files
and 0/7 Seismicity and 0/5 Hazard files. These counts include
initializers and scripts and do not measure scientific maturity.
YARRAY data imports the private Signals helper _compatible_meta;
define a supported cross-domain contract if needed, rather than
duplicate metadata compatibility checks.

Tracked non-Python resources total 87 files in six domains; these
include documentation and other assets, not necessarily wheel data.
Map actual runtime resources and wheel contents before separation.

## Maturity-aware architecture interpretation

The maintainer clarified that Site and Seismicity have not received
the same consolidation as Signals. Current module organization is
evidence of the implementation, not a normative target. Preserve
scientific functionality and independently verified numerical results,
but redesign historical data models and APIs where necessary.
Use recent Signals, libutils and YARRAY work as design references,
not as unquestionable templates. Groundmotion and Engineering
contain substantial recent work alongside historical code.

### Site, Location and shared material models

Source inspection confirms site/soil.py contains Layer and Model1D
with thickness, Vp, Vs, density, Qp and Qs; site/sitedb.py defines
another Model, Site1D and Grid2D. The latter uses openquake.srtk.
site/soil.py:56-68 uses dynamically evaluated attribute expressions;
replace with explicit validated access in a scoped safety/quality
fix. The numerical solvers (CPS, PSVQ and surface-wave algorithms)
need independent validation and ownership review, not wholesale
rewriting. site/response.py imports Spectrum without a further
reference to it; site/soil.py has real spectral dependencies.

The separate a-develop branch (f5e6e037) is not part of this scan.
A targeted read found LayeredModel1D in location/ttsolver.py with
thickness, Vp, Vs and precomputed boundaries (metres, positive depth
down, terminal halfspace supported). Its profiles.py loads CSV/JSON
models. Do not select either current representation as canonical
without a scientific contract review. Agree on a shared layered
medium model with explicit geometry, units, finite/halfspace and
material-property semantics; support solver-specific requirements
(e.g. density and Q for site response, Vp/Vs for ray tracing). Avoid
forcing every solver to accept every material or geometry. Possible
ownership: a distinct shared earth/material model domain, or a
small foundational component if justified by actual reuse.
Site owns local response, site characterization and site-specific
models; Location owns travel-time prediction and inversion workflows
(or travel-time physics in a shared wave-propagation domain if reuse
justifies it). This is a proposal, not an accepted package layout.

### Seismicity and event representation

The existing catalogue.py defines Event, EqDatabase, LocationSolution
and MagnitudeSolution, with preferred and multiple solutions. Retain
that scientific meaning while reviewing identifiers, provenance,
uncertainty, reference time/location and explicit API contracts.
QuakeML and catalogue parsers should share the event model and not
silently discard picks, arrivals or origin/magnitude associations.
On a-develop, location/phases.py defines PhasePick and EventOrigin
and reads QuakeML and other phase files. Coordinate these with the
future canonical earthquake observation and event representations.
Distinguish observations (picks) from associations (arrivals), source
solutions and numerical inversion results. FDSN event queries should
delegate to canonical catalogue readers. Evaluate a cross-domain
FDSN adapter instead of imposing a reverse dependency on Signals
when magnitude computation later uses waveform data.

### Hazard and seismicity statistics

Hazard has no current explicit internal cross-domain imports, not
evidence of completeness. Separate event data and stochastic
occurrence models from hazard-specific integration and exceedance.
Review one authoritative magnitude-frequency/occurrence contract.
Confirmed source issues: hazard/weichert.py defines Weichert twice
(lines 3,123), so the latter shadows the former; both need independent
scientific comparison before selecting a canonical implementation.
seismicity/seismicity.py:61-96 uses undefined magnitudes in time
sampling and returns undefined timesec in catalogue generation.
This file and hazard/magnitude_frequency_distribution.py:102 use
global np.random rather than explicit generators. Establish
analytical cases and independently sourced references before
refactoring; do not treat these prototypes as mature APIs.

### Trust boundary and applications

Signals documents pickle as trusted-only (signals/io.py:46-49) but
the reader contains pickle.load; catalogue.load also calls pickle.load
(seismicity/catalogue.py:645-650). Audit automatic format dispatch
and explicit trust controls before exposing these APIs to agents.
Do not deserialize arbitrary external input. Site Layer dynamic
evaluation is another concrete input-boundary concern.

Keep ShakeScenario reusable impact computations in the scientific
library. Its server, client, protocol, job persistence, upload and
WebUI form an application boundary; verify exact dependency closure,
configuration, resources and deployment before extracting it. Separate
GUI and plotting dependencies from headless scientific calculations.

## Proposed remediation sequence (for review)

1. Establish target ownership of time/geodesy/units and shared
   layered-medium and event/observation models, including Location
   from a-develop. Agree on the boundaries before legacy revisions.
2. Fix verified narrow import, input-trust and legacy functional
   problems in scoped changes with tests; classify embedded examples
   and dated associator copies before removing anything.
3. Consolidate cross-domain public contracts and CLI/plotting/FDSN
   adapter boundaries. Preserve convenience APIs where appropriate.
4. Redesign Site, Seismicity and Hazard in independently testable
   increments; validate scientific algorithms separately from API
   compatibility. Integrate Location against the common contracts.
5. Pilot namespace packaging using libutils and Groundmotion (or
   another reviewed dependency closure); test clean installations,
   version metadata, resource loading, entry points and uninstall.
   No mass relocation or multi-repository split at this stage.

The order is a proposal, not a requirement to stop ongoing
ShakeScenario work. The exact namespace of shared material models,
event representation, FDSN adapters and application packages is open.

## Next steps and exit criteria

1. Static scan received; no parse errors. Record the pinned evidence.
2. Review remaining dynamic import registries, implicit initialization
   and runtime behavior; confirm scientific versus adapter ownership.
3. Test representative imports in minimal environments and map
   entry points and resources to candidates. Inspect API exports,
   duplication, and tests for each domain.
4. Document an evidence-backed target graph and prioritized changes
   with compatibility and independent scientific validation criteria.
5. Review the report before any refactoring or package migration.

The audit is complete only after these results have been inspected
and the target graph and remediation plan reviewed by maintainers.
The [target architecture proposal](ARCHITECTURE_TARGET.md) now records
candidate domain ownership, shared contracts and a migration sequence.
It does not resolve the remaining runtime or packaging checks.
