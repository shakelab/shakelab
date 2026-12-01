<img alt="ShakeLab - Tools for Engineering Seismology" class="right" style="width: 100%" src="https://raw.githubusercontent.com/shakelab/shakelab/master/logo/shakelab-header.png" />

[![License: LGPL v3](https://img.shields.io/badge/license-LGPL--3.0--or--later-blue.svg)](https://www.gnu.org/licenses/lgpl-3.0.html)
[![Python](https://img.shields.io/badge/python-3.10%20%7C%203.11%20%7C%203.12%20%7C%203.13%20%7C%203.14-blue.svg)](https://www.python.org/)
[![Tests](https://github.com/shakelab/shakelab/actions/workflows/tests.yml/badge.svg)](https://github.com/shakelab/shakelab/actions/workflows/tests.yml)

# ShakeLab

**ShakeLab** is an open-source Python library of tools for engineering
seismology. It is meant for seismologists, geophysicists and engineers
working on the analysis of ground-motion data, ground-motion modelling,
site response, seismic hazard and rapid seismic impact assessment.
It provides reusable scientific components for both human-driven and
AI-assisted workflows, through the same public Python APIs.

> [!IMPORTANT]
> ShakeLab is under active development and has not reached a stable
> release yet. Most functionalities are usable, but the API may still
> change between versions, and some modules are being reorganised.
> Please pin a specific commit if you depend on ShakeLab in your work.

## Contents

The library is organised in domain subpackages, currently installed
as a single distribution. Their actual dependency boundaries are under
review:

| Subpackage | Content |
|---|---|
| `signals` | Waveform records and streams, filtering, Fourier spectra, spectrograms, instrument response, StationXML, FDSN web services, file formats (MiniSEED, SAC, DYNA, TDMS, ASCII) |
| `groundmotion` | Ground-motion models (GMPEs) and ground-motion providers (e.g. ShakeMap grids) |
| `site` | Soil models, one-dimensional site response, quarter-wavelength methods, surface waves |
| `exploration` | Ambient-noise and MASW analysis |
| `hazard` | Magnitude-frequency distributions, completeness, magnitude scaling |
| `seismicity` | Earthquake catalogues, magnitudes, QuakeML and ISC tools |
| `engineering` | Exposure, fragility and taxonomy models, impact scenarios (ShakeScenario, with client/server and web interface), engineering parameters of records |
| `graphics` | Plotting helpers |
| `libutils` | Shared utilities: time handling, geodesy, JSON and ASCII I/O, time zones, server addresses |

## Installation

ShakeLab requires **Python 3.10 or later**.

### From GitHub (recommended)

Install the most recent version directly from the GitHub repository:

```bash
pip install git+https://github.com/shakelab/shakelab.git
```

To upgrade an existing installation:

```bash
pip install --upgrade git+https://github.com/shakelab/shakelab.git
```

### From a local copy (for development)

To modify the code, clone the repository and install it in editable
mode, so that changes to the source are used immediately:

```bash
git clone https://github.com/shakelab/shakelab.git
cd shakelab
pip install -e ".[dev]"
```

Optionally, create and activate a virtual environment first:

```bash
python3 -m venv venv
source venv/bin/activate  # On Windows: venv\Scripts\activate
```

### From PyPI (outdated)

The release available on [PyPI](https://pypi.org/project/shakelab/)
(0.0.1, 2022) is obsolete and does not reflect the current code. It
will be updated with the first stable release.

## Dependencies

Required packages, installed automatically:

- [NumPy](https://numpy.org/) >= 1.24
- [SciPy](https://scipy.org/) >= 1.10
- [Requests](https://pypi.org/project/requests/) >= 2.32 (used by the
  ISC tools of `seismicity`; the FDSN and SeedLink clients use the
  standard library only)
- [cymseed3](https://pypi.org/project/cymseed3/) >= 0.2.1 (MiniSEED
  I/O based on libmseed, part of the ShakeLab ecosystem; binary wheels
  for Linux, macOS and Windows, so no C compiler is needed there)

Optional extras:

- `plot`: [matplotlib](https://matplotlib.org/), for the figures
  (`shakelab.graphics`);
- `webui`: [Flask](https://flask.palletsprojects.com/), for the
  ShakeScenario web interface (`pip install "shakelab[webui] @ git+https://github.com/shakelab/shakelab.git"`);
- `all`: matplotlib, Flask and [wxPython](https://wxpython.org/), for
  the figures and the graphical tools;
- `dev`: [pytest](https://pytest.org/), for development.

Several extras are given together, separated by commas
(`pip install -e ".[dev,plot]"`).

## Documentation

The documentation is available at [shakelab.org](http://shakelab.org)
(under construction). The repository also contains:

- [Documentation](docs/README.md): the starting point, with the ideas
  behind ShakeLab, its subpackages and the map of all the guides;
- [Conventions](docs/CONVENTIONS.md): time, coordinates, units and
  numerical representation adopted across the library;
- [Architecture](docs/ARCHITECTURE.md): scientific and architectural
  principles;
- [Development guidelines](docs/DEVELOPMENT.md): engineering practice
  and collaboration workflow;
- [Roadmap](docs/ROADMAP.md) and [status](docs/STATUS.md): priorities
  and active development checkpoints;
- [Decision records](docs/decisions/README.md) and
  [agent instructions](AGENTS.md): design rationale and coding-agent entry point;
- [Signals](docs/signals/signals.md): waveforms, metadata and
  response, spectra, formats, FDSN and SeedLink;
- [YARRAY](docs/exploration/yarray.md): seismic-array processing
  (theory, use from Python, the command line and real time, survey
  planning);
- [Examples](examples/README.md): short scripts illustrating the use
  of each subpackage;
- [Changelog](CHANGELOG.md): notable changes, deprecations and
  scientific corrections.

## Contributing

Bug reports, suggestions and contributions are welcome through
[GitHub issues](https://github.com/shakelab/shakelab/issues) and pull
requests. New code should follow the
[development guidelines](docs/DEVELOPMENT.md) and come with tests.

## License

ShakeLab is free software, released under the
**GNU Lesser General Public License v3.0** or (at your option) any
later version. You can redistribute it and/or modify it under the
terms of the license.

The license text is in [`COPYING.LESSER`](COPYING.LESSER), which
supplements the GNU General Public License v3.0 in
[`COPYING`](COPYING). See <https://www.gnu.org/licenses/lgpl-3.0.html>
for details.

## Disclaimer

ShakeLab is distributed in the hope that it will be useful, but
**without any warranty**, including the implied warranty of
merchantability or fitness for a particular purpose. The authors
assume no liability for any use of the software.
