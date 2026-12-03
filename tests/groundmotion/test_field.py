"""Standalone field and shared provider numerical contract tests."""

import numpy as np
import pytest

from shakelab.groundmotion.field import compute_field
from shakelab.groundmotion.gmpe.base import GroundMotionResult
from shakelab.groundmotion.providers import GroundMotionProvider, ScenarioEvent
from shakelab.libutils.geodeticN import WgsMesh, mesh_cartesian
from shakelab.site import SiteCollection


def event():
    return ScenarioEvent.from_lonlat_depth(
        6., 13., 46., 8., magnitude_type="Mw",
        source_parameters={"rake": 90.},
    )


def provider():
    return GroundMotionProvider.gmpe(
        "BooreEtAl2014", config={"source_geometry": "point"},
    )


def domain():
    mesh = mesh_cartesian(12.9, 13.1, 45.9, 46.1, 0.1, 0.1)
    return SiteCollection(
        mesh, {"vs30": np.linspace(300., 760., mesh.size).reshape(mesh.shape)},
    )


def test_multi_imt_matches_direct_and_prepares_context_once(monkeypatch):
    gmpe = provider()
    sites = domain()
    original = gmpe._build_sites_context
    calls = []

    def spy(*args, **kwargs):
        calls.append(True)
        return original(*args, **kwargs)

    monkeypatch.setattr(gmpe, "_build_sites_context", spy)
    field = compute_field(event(), sites, gmpe, ["PGA", "PGV"])
    assert len(calls) == 1
    assert field.imts == ("PGA", "PGV")
    assert field["PGA"].unit == "g"
    assert field["PGV"].unit == "m/s"
    for imt in field.imts:
        direct, sigma = gmpe.evaluate(
            imt, sites.mesh, event(),
            site_parameters=sites.to_parameters(flat=True),
        )
        layer = field[imt]
        assert layer.shape == sites.shape
        np.testing.assert_allclose(layer.median.ravel(), direct)
        np.testing.assert_allclose(layer.sigma_ln.ravel(), sigma)
        assert layer.valid.all()
        assert layer.sigma_valid.all()
    assert field.provenance["source_geometry"] == "point"
    assert field.provenance["distances_km"]["rjb"].shape == sites.shape
    np.testing.assert_array_equal(
        field.provenance["site_parameters"]["vs30"], sites["vs30"],
    )


def test_explicit_distance_and_finite_source():
    sites = domain()
    gmpe = GroundMotionProvider.gmpe(
        "BooreEtAl2014",
        config={"source_geometry": "finite", "source_parameters": {
            "strike": 120., "dip": 35., "length": 20., "width": 12.,
            "ztor": 2., "along_fraction": 0.5,
        }},
    )
    field = compute_field(event(), sites, gmpe, "PGA")
    direct, _ = gmpe.evaluate(
        "PGA", sites.mesh, event(),
        site_parameters=sites.to_parameters(flat=True),
    )
    np.testing.assert_allclose(field["PGA"].median.ravel(), direct)
    assert field.provenance["source_geometry"] == "finite"
    overridden = compute_field(
        event(), sites, gmpe, "PGA", distances={"rjb": 20.},
    )
    assert overridden.provenance["distance_overrides"] == ("rjb",)
    np.testing.assert_array_equal(
        overridden.provenance["distances_km"]["rjb"],
        np.full(sites.shape, 20.),
    )


def test_invalid_values_and_uncertainty_are_independent(monkeypatch):
    gmpe = provider()
    sites = SiteCollection(
        WgsMesh.from_lonlat([(13., 46.), (13.1, 46.), (13.2, 46.)]),
        {"vs30": 500.},
    )

    def synthetic(*args):
        return GroundMotionResult(
            mean=[0., np.nan, 1000.], sigma=[np.nan, 0., -1.],
            tau=[0.1, 0.2, 0.3],
        )

    monkeypatch.setattr(gmpe._gmpe, "ground_motion", synthetic)
    layer = compute_field(event(), sites, gmpe, "PGA")["PGA"]
    np.testing.assert_array_equal(layer.valid, [True, False, False])
    np.testing.assert_array_equal(layer.sigma_valid, [False, True, False])
    assert layer.sigma_ln[1] == 0.
    assert layer.phi_ln is None
    assert layer.tau_ln[0] == 0.1


def test_field_domain_and_provider_validation():
    gmpe = provider()
    with pytest.raises(ValueError, match="empty"):
        compute_field(event(), WgsMesh(), gmpe, "PGA")
    with pytest.raises(TypeError, match="spatial"):
        compute_field(event(), domain(), object(), "PGA")
    with pytest.raises(ValueError, match="Duplicate"):
        compute_field(event(), domain(), gmpe, ["PGA", "PGA"])
    with pytest.raises(ValueError, match="shape"):
        compute_field(event(), domain(), gmpe, "PGA", distances={"rjb": [1.]})


def test_field_without_site_properties_and_magnitude_warning():
    gmpe = GroundMotionProvider.gmpe("BragatoSlejko2005")
    mesh = domain().mesh
    with pytest.warns(UserWarning, match="without conversion"):
        field = compute_field(event(), mesh, gmpe, "PGA")
    assert field["PGA"].shape == mesh.shape
    assert field.provenance["model_magnitude_type"] == "ML"
