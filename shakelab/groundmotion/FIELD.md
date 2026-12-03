# Standalone ground-motion fields

A field is one provider evaluated on a geographic domain, independent of
exposure and ShakeScenario. Multiple providers produce separate fields.
The impact workflow continues direct site evaluation.

```python
from shakelab.libutils.geodeticN import mesh_cartesian
from shakelab.site import SiteCollection
from shakelab.groundmotion.providers import GroundMotionProvider, ScenarioEvent
from shakelab.groundmotion.field import compute_field

event = ScenarioEvent.from_lonlat_depth(
    6.0, 13.1, 46.3, 8.0, magnitude_type="Mw",
    source_parameters={"rake": 90.0},
)
mesh = mesh_cartesian(12., 14., 45.5, 47., 0.01, 0.01)
sites = SiteCollection(mesh, {"vs30": 760.0})
provider = GroundMotionProvider.gmpe(
    "BooreEtAl2014", config={"source_geometry": "point"},
)
field = compute_field(event, sites, provider, ["PGA", "PGV"])
pga = field["PGA"]
longitude, latitude, elevation = field.mesh.to_arrays()
```

The point-source approximation is illustrative, not a recommendation
for a magnitude-six event; use a constrained finite source as needed.
See [RUPTURE.md](RUPTURE.md) and [GMPE documentation](gmpe/README.md).

- WgsMesh supports scattered sites and arbitrary logical array shapes.
  SiteCollection accepts scalar properties or arrays of exactly that
  shape, including categorical and boolean properties. No implicit
  site characterization is performed; configured provider defaults
  retain their existing precedence below explicit site inputs.
- Each layer retains mesh shape, median in linear units (g for PGA/SA,
  m/s for PGV), sigma_ln and optional tau_ln/phi_ln. Invalid medians
  and unavailable/invalid uncertainties are NaN; valid and sigma_valid
  are independent masks. Zero uncertainty is not missing uncertainty.
- The provider's evaluate_many shares one rupture and site context;
  evaluate retains the existing single-IMT list-pair interface and
  uses the same numerical path. IMT keys are exact model identifiers.
- Provenance contains effective site parameters, distances, source
  parameters, model and configuration, and magnitude conventions.
  Explicit distance overrides are in km, scalar or mesh-shaped.
  A magnitude-scale mismatch warns without silently converting.
  Published model applicability limits remain the user's responsibility.

## Imported products

```python
from shakelab.groundmotion.field import field_from_shakemap, resample_field
from shakelab.groundmotion.observations import read_imt_points

# sm_provider is a configured ShakeMap provider.
native = field_from_shakemap(event, sm_provider, ["PGA", "PGV"])
sampled = resample_field(
    native, mesh, method="linear", median_space="log",
)
# imt_provider is a configured precomputed station IMT provider.
observed = read_imt_points(event, imt_provider, "PGA")
```

Native import retains actual nodes, without interpolation. Regional
rectilinear products are shaped with ascending latitude and longitude;
other products retain file row order. Explicit native acceleration and
velocity units are converted to g and m/s respectively. Log uncertainty
is not rescaled by a linear unit conversion. Its source semantics are
ShakeMap product uncertainty, not necessarily GMPE aleatory sigma.
MMI is excluded from the lognormal field API. Unknown elevation is
represented by zero and flagged in provenance.

Resampling is explicit and currently limited to ascending regional
rectilinear grids, without extrapolation, using the same longitude
convention in both domains. Linear median interpolation in linear or
log space must be chosen by the caller; missing supporting nodes
invalidate the target. Interpolated sigma is a marginal approximation,
not uncertainty propagation. Resampling does not sample site properties.

Station IMT products use actual station codes and coordinates. Values
retain configured provider output units and original IMT definitions.
They are not spatial medians, have no assumed uncertainty, and are not
eligible for compute_field. Missing observations are NaN; malformed
products and unknown station coordinates fail explicitly. Missing
elevation is flagged; no station location is invented. The legacy
explicit station assignment used in impact remains unchanged.

Persistence, independent benchmarks and scientific validation remain
subsequent work. No chunk-size option until measured performance
justifies it. No stochastic spatially correlated realization is
generated. Product checksums and detailed component compatibility
are not yet enforced.
