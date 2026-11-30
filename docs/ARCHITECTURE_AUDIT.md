# ShakeLab architecture audit

[ShakeLab documentation](README.md) › Architecture audit

Status: initial inventory and targeted review; full static scan pending.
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

These are targeted source observations, not the complete graph. Some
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
the domain graph is not proof of an import-time cycle. The inventory
tool has been drafted but has not been executed against the full
checkout in this session.

## Next steps and exit criteria

1. Run the scan on the clean pinned checkout and review parse errors.
2. Review every cross-domain edge, module SCC, dynamic import and
   external dependency; classify scientific versus adapter ownership.
3. Test representative imports in minimal environments and map
   entry points and resources to candidates. Inspect API exports,
   duplication, and tests for each domain.
4. Document an evidence-backed target graph and prioritized changes
   with compatibility and independent scientific validation criteria.
5. Review the report before any refactoring or package migration.

The audit is complete only after these results have been inspected
and the target graph and remediation plan reviewed by maintainers.
