"""Native product import, explicit resampling and point IMTs."""

import json

import numpy as np
import pytest

from shakelab.groundmotion.field import (
    compute_field, field_from_shakemap, resample_field,
)
from shakelab.groundmotion.observations import read_imt_points
from shakelab.groundmotion.providers import GroundMotionProvider, ScenarioEvent
from shakelab.groundmotion.usgs import ShakeMapGMData
from shakelab.libutils.geodeticN import WgsMesh, WgsPoint

from tests.groundmotion.test_shakemap_provider import (  # noqa: F401
    GRID_XML, UNCERTAINTY_XML, event, provider, shakemap_root,
)


def test_native_field_has_original_nodes_and_canonical_units(provider, event):
    field = field_from_shakemap(event, provider, ["PGA", "PGV", "SA(0.3)"])
    assert field.mesh.shape == (2, 2)
    np.testing.assert_allclose(field["PGA"].median, [[.1, .2], [.3, .4]])
    np.testing.assert_allclose(field["PGV"].median, [[.01, .02], [.03, .04]])
    np.testing.assert_allclose(field["PGA"].sigma_ln, .4)
    assert field["PGV"].unit == "m/s"
    assert field.provenance["resampling"] is None
    assert field.provenance["uncertainty_kind"] == "shakemap_product_ln"
    with pytest.raises(ValueError, match="MMI"):
        field_from_shakemap(event, provider, "MMI")


def test_native_unknown_uncertainty(shakemap_root, event):
    (shakemap_root / "TEST-1" / "uncertainty.xml").unlink()
    gm = GroundMotionProvider.shakemap(
        config={"root_path": str(shakemap_root)},
    )
    field = field_from_shakemap(event, gm, "PGA")
    assert field["PGA"].valid.all()
    assert not field["PGA"].sigma_valid.any()


def test_native_rejects_nonlog_uncertainty(shakemap_root, provider, event):
    path = shakemap_root / "TEST-1" / "uncertainty.xml"
    path.write_text(UNCERTAINTY_XML.replace("ln(g)", "g"))
    with pytest.raises(ValueError, match="natural-log"):
        field_from_shakemap(event, provider, "PGA")


def test_explicit_resampling_and_coverage(provider, event):
    field = field_from_shakemap(event, provider, "PGA")
    target = WgsMesh.from_lonlat([(13.5, 46.5), (20., 50.)])
    linear = resample_field(
        field, target, method="linear", median_space="linear",
    )
    log = resample_field(field, target, method="linear", median_space="log")
    assert linear["PGA"].median[0] == pytest.approx(.25)
    assert log["PGA"].median[0] == pytest.approx((.1*.2*.3*.4)**.25)
    assert not linear["PGA"].valid[1]
    assert not linear["PGA"].sigma_valid[1]
    with pytest.raises(ValueError, match="outside"):
        resample_field(
            field, target, method="nearest", median_space="linear",
            outside="raise",
        )


def test_resampling_does_not_fill_invalid_node(shakemap_root, provider, event):
    path = shakemap_root / "TEST-1" / "grid.xml"
    path.write_text(GRID_XML.replace("10.0 1.0", "nan 1.0", 1))
    field = field_from_shakemap(event, provider, "PGA")
    target = WgsMesh.from_lonlat([(13.5, 46.5), (14., 47.)])
    sampled = resample_field(
        field, target, method="linear", median_space="linear",
    )
    assert not sampled["PGA"].valid[0]
    assert sampled["PGA"].median[1] == pytest.approx(.4)


def test_direct_outside_nan_with_uncertainty(provider, event):
    values, sigmas = provider.evaluate(
        "PGA", [WgsPoint(20., 50.)], event, outside="nan",
    )
    assert np.isnan(values[0]) and np.isnan(sigmas[0])


def test_scattered_nearest_does_not_extrapolate():
    data = ShakeMapGMData([
        {"LON": 0., "LAT": 0., "PGA": 1.},
        {"LON": 1., "LAT": 0., "PGA": 2.},
        {"LON": 0., "LAT": 1., "PGA": 3.},
    ])
    values = data.get_ground_motion(
        [(0.1, 0.1), (0.9, 0.9)], ["PGA"], method="nearest",
    )
    assert values[0]["PGA"] == 1.
    assert np.isnan(values[1]["PGA"])


def test_station_imts_remain_point_values(tmp_path):
    payload = {
        "type": "ShakeScenarioIMT", "schema_version": "1.0.0",
        "imts": {"PGA": {"units": "g"}, "SA": {
            "units": "g", "periods": [0.2, 1.0], "damping": 0.05,
        }},
        "stations": [
            {"station_code": "A", "longitude": 13., "latitude": 46.,
             "values": {"PGA": 0., "SA": [.2, .3]}},
            {"station_code": "B", "longitude": 14., "latitude": 47.,
             "values": {"PGA": .4, "SA": [None, .5]}},
        ],
    }
    path = tmp_path / "test.json"
    path.write_text(json.dumps(payload))
    ev = ScenarioEvent.from_lonlat_depth(5., 13., 46., 10., event_id="test")
    provider = GroundMotionProvider.imt(str(tmp_path))
    result = read_imt_points(ev, provider, ["PGA", "SA(0.2)"])
    assert result.station_codes == ("A", "B")
    np.testing.assert_allclose(result["PGA"].values, [0., .4])
    assert result["PGA"].valid.all()
    assert not result["SA(0.2)"].valid[1]
    assert not hasattr(result["PGA"], "median")
    assert result.mesh[1].longitude == 14.
    assert result.provenance["uncertainty_kind"] == "not_provided"
    with pytest.raises(TypeError, match="spatial"):
        compute_field(ev, result.mesh, provider, "PGA")
    selected = read_imt_points(ev, provider, "PGA", station_codes=["B"])
    assert selected.station_codes == ("B",)
    del payload["stations"][0]["longitude"]
    path.write_text(json.dumps(payload))
    provider.clear_cache()
    with pytest.raises(ValueError, match="coordinates"):
        read_imt_points(ev, provider, "PGA")
