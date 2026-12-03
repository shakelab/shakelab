"""Required GMPE site parameters remain explicit at evaluation time."""

from __future__ import annotations

import pytest

from shakelab.groundmotion.gmpe.abrahamson_et_al_2014 import (
    AbrahamsonEtAl2014,
)
from shakelab.groundmotion.gmpe.base import RuptureContext, SitesContext
from shakelab.groundmotion.gmpe.campbell_bozorgnia_2014 import (
    CampbellBozorgnia2014,
)
from shakelab.groundmotion.gmpe.chiou_youngs_2014 import ChiouYoungs2014


@pytest.mark.parametrize(
    ("gmpe_type", "required"),
    [
        (AbrahamsonEtAl2014, {"vs30", "vs30measured", "z1pt0"}),
        (ChiouYoungs2014, {"vs30", "vs30measured"}),
        (CampbellBozorgnia2014, {"vs30", "z2pt5"}),
    ],
)
def test_missing_required_site_parameters_are_reported(
    gmpe_type,
    required,
):
    """No generic default is injected for absent basin parameters."""
    gmpe = gmpe_type()
    rupture = RuptureContext()
    sites = SitesContext(size=1, vs30=760.0)
    with pytest.raises(ValueError) as error:
        gmpe.validate_contexts(rupture, sites)

    message = str(error.value)
    assert gmpe_type.__name__ in message
    assert "sites:" in message
    for name in required - {"vs30"}:
        assert name in message


@pytest.mark.parametrize(
    ("gmpe_type", "basin"),
    [
        (ChiouYoungs2014, "z1pt0"),
        (CampbellBozorgnia2014, "z2pt5"),
    ],
)
def test_explicit_unavailable_basin_depth_is_not_missing(
    gmpe_type,
    basin,
):
    """A legacy model-specific sentinel remains a supported input."""
    gmpe = gmpe_type()
    parameters = {"vs30": 760.0, basin: -999.0}
    if "vs30measured" in gmpe.required_site_parameters:
        parameters["vs30measured"] = False

    sites = SitesContext(size=1, **parameters)
    missing = gmpe.required_site_parameters - sites.keys()
    assert not missing


@pytest.mark.parametrize("gmpe_name", [
    "ChiouYoungs2014", "ChiouYoungs2014Italy", "ChiouYoungs2014Japan",
    "ChiouYoungs2014Wenchuan", "ChiouYoungs2014NearFaultEffect",
])
def test_cy14_optional_basin_depth_matches_legacy_reference(gmpe_name):
    import numpy as np
    from shakelab.groundmotion.gmpe import chiou_youngs_2014

    gmpe = getattr(chiou_youngs_2014, gmpe_name)()
    rupture = RuptureContext(mag=6., rake=90., dip=35., ztor=2.)
    parameters = dict(vs30=[300., 760., 1000.], vs30measured=False,
                      rrup=[10., 20., 30.], rjb=[8., 18., 28.],
                      rx=[4., -8., 10.], rcdpp=0.)
    assert "z1pt0" in gmpe.optional_site_parameters
    assert "z1pt0" not in gmpe.required_site_parameters
    absent = gmpe.ground_motion("PGA", rupture, SitesContext(**parameters))
    legacy = gmpe.ground_motion(
        "PGA", rupture, SitesContext(**parameters, z1pt0=-999.),
    )
    reference = gmpe.ground_motion(
        "PGA", rupture, SitesContext(
            **parameters,
            z1pt0=gmpe._z1pt0_reference(np.asarray(parameters["vs30"])),
        ),
    )
    explicit = gmpe.ground_motion(
        "PGA", rupture, SitesContext(**parameters, z1pt0=0.),
    )
    for name in ("mean", "sigma", "tau", "phi"):
        np.testing.assert_allclose(getattr(absent, name),
                                   getattr(legacy, name))
        np.testing.assert_allclose(getattr(absent, name),
                                   getattr(reference, name))
    assert not np.allclose(absent.mean, explicit.mean)
    with pytest.raises(ValueError, match="z1pt0"):
        gmpe.ground_motion(
            "PGA", rupture, SitesContext(**parameters, z1pt0=-1.),
        )
