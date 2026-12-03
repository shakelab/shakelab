"""SiteCollection alignment and ownership tests."""

import numpy as np
import pytest

from shakelab.libutils.geodeticN import WgsMesh, WgsPoint, mesh_cartesian
from shakelab.site import SiteCollection


def test_structured_properties_and_types():
    mesh = mesh_cartesian(12., 13., 45., 47., 1., 1.)
    vs = np.arange(6.).reshape(3, 2) + 300.
    sites = SiteCollection(mesh, {
        "vs30": vs, "measured": False, "class": "B",
    })
    assert sites.shape == (3, 2)
    assert sites.size == len(sites) == 6
    np.testing.assert_array_equal(sites["vs30"], vs)
    assert sites["measured"].dtype.kind == "b"
    assert sites["class"].dtype.kind == "U"
    np.testing.assert_array_equal(
        sites.to_parameters(flat=True)["vs30"], vs.ravel(),
    )
    vs[:] = 0.
    sites["vs30"][:] = 0.
    assert sites["vs30"][0, 0] == 300.


def test_unstructured_single_and_empty():
    points = [WgsPoint(12., 45.), WgsPoint(13., 46.)]
    assert SiteCollection(points).shape == (2,)
    assert SiteCollection(points[0]).shape == (1,)
    assert SiteCollection(WgsMesh()).size == 0


def test_reject_misaligned_properties():
    mesh = mesh_cartesian(12., 13., 45., 46., 1., 1.)
    with pytest.raises(ValueError, match="shape"):
        SiteCollection(mesh, {"vs30": [300.] * 4})
    with pytest.raises(TypeError):
        SiteCollection(mesh, {"vs30": None})
