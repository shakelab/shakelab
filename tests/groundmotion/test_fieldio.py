"""Scientific archive round trips and independent numerical checks."""

import hashlib
import json
from pathlib import Path
import runpy

import numpy as np
import pytest

from shakelab.groundmotion.field import (
    compute_field, field_from_shakemap,
)
from shakelab.groundmotion.fieldio import (
    load_field, load_observations, save_field, save_observations,
)
from shakelab.groundmotion.observations import (
    GroundMotionObservations, ObservationLayer,
)
from shakelab.groundmotion.providers import GroundMotionProvider, ScenarioEvent
from shakelab.libutils.geodeticN import WgsMesh, mesh_cartesian
from shakelab.libutils.timeN import Date
from shakelab.site import SiteCollection
from tests.groundmotion.test_shakemap_provider import (  # noqa: F401
    event, provider, shakemap_root,
)


def test_field_archive_and_spectral_alias(tmp_path):
    ev = ScenarioEvent.from_lonlat_depth(
        6., 13., 46., 8., magnitude_type="Mw",
        origin_time=Date("2026-01-01T12:34:56.123456789Z"),
        source_parameters={"rake": 90.},
    )
    gmpe = GroundMotionProvider.gmpe(
        "BooreEtAl2014", config={"source_geometry": "point"},
    )
    mesh = mesh_cartesian(12.9, 13.1, 45.9, 46.1, .1, .1)
    sites = SiteCollection(mesh, {"vs30": 500., "label": "B"})
    field = compute_field(ev, sites, gmpe, ["SA(0.2)", "PGA", "PGV"])
    direct, _ = gmpe.evaluate(
        "SA-0.200", mesh, ev, site_parameters={"vs30": 500.},
    )
    np.testing.assert_allclose(field["SA(0.2)"].median.ravel(), direct)
    assert field["SA(0.2)"].unit == "g"
    with pytest.raises(ValueError, match="Duplicate"):
        compute_field(ev, sites, gmpe, ["SA(0.2)", "SA-0.200"])
    path = save_field(field, tmp_path / "field.npz")
    loaded = load_field(path)
    assert loaded.imts == field.imts
    assert loaded.mesh.shape == mesh.shape
    assert loaded.event.origin_time == ev.origin_time
    assert loaded.provenance["model_imt_keys"]["SA(0.2)"] == "SA-0.200"
    np.testing.assert_array_equal(loaded.sites["label"], sites["label"])
    for actual, expected in zip(loaded.mesh.to_arrays(), mesh.to_arrays()):
        np.testing.assert_array_equal(actual, expected)
    for imt in field.imts:
        assert loaded[imt].unit == field[imt].unit
        for key in ("median", "sigma_ln", "tau_ln", "phi_ln"):
            np.testing.assert_array_equal(
                getattr(loaded[imt], key), getattr(field[imt], key),
            )
    np.testing.assert_array_equal(
        loaded.provenance["distances_km"]["rjb"],
        field.provenance["distances_km"]["rjb"],
    )
    with pytest.raises(FileExistsError):
        save_field(field, path)
    save_field(field, path, overwrite=True)
    with pytest.raises(ValueError, match="observations archive"):
        load_observations(path)


def test_observation_archive(tmp_path):
    ev = ScenarioEvent.from_lonlat_depth(5., 13., 46., 8.)
    mesh = WgsMesh.from_lonlat([(13., 46.), (14., 47.)])
    observations = GroundMotionObservations(
        ev, mesh, ("A", "B"),
        {"PGA": ObservationLayer("PGA", "g", np.array([0., np.nan]))},
        {"uncertainty_kind": "not_provided", "flag": True},
    )
    path = save_observations(observations, tmp_path / "obs.npz")
    loaded = load_observations(path)
    assert loaded.station_codes == ("A", "B")
    np.testing.assert_array_equal(loaded["PGA"].values, [0., np.nan])
    np.testing.assert_array_equal(loaded["PGA"].valid, [True, False])
    assert loaded.provenance == observations.provenance
    with pytest.raises(ValueError, match="field archive"):
        load_field(path)


def test_shakemap_archive_and_loaded_byte_checksum(
    tmp_path, shakemap_root, event, provider,
):
    grid_path = shakemap_root / "TEST-1" / "grid.xml"
    digest = hashlib.sha256(grid_path.read_bytes()).hexdigest()
    field = field_from_shakemap(event, provider, "PGA")
    # The cache must retain the hash of the parsed bytes, not a new file.
    grid_path.write_bytes(grid_path.read_bytes() + b"\n")
    cached = field_from_shakemap(event, provider, "PGA")
    assert cached.provenance["grid_sha256"] == digest
    path = save_field(field, tmp_path / "shakemap.npz")
    loaded = load_field(path)
    assert loaded.provenance["grid_sha256"] == digest
    assert loaded.provenance["uncertainty_sha256"]
    np.testing.assert_array_equal(loaded["PGA"].median, field["PGA"].median)
    assert loaded["PGA"].tau_ln is None


def test_reject_unknown_archive_version(tmp_path):
    path = tmp_path / "bad.npz"
    metadata = json.dumps({
        "schema": "ShakeLabGroundMotion",
        "schema_version": "999",
        "kind": "field",
    }).encode()
    np.savez(path, metadata=np.frombuffer(metadata, dtype=np.uint8))
    with pytest.raises(ValueError, match="version"):
        load_field(path)


def test_bragato_formula_reference():
    # Separate scalar evaluation using fixed packaged PGA coefficients.
    # This checks the numerical contract, not independent calibration.
    ev = ScenarioEvent.from_lonlat_depth(
        5., 13., 46., 8., magnitude_type="ML",
    )
    mesh = WgsMesh.from_lonlat([(13., 46.), (13.1, 46.)])
    distances = np.array([10., 40.])
    gmpe = GroundMotionProvider.gmpe("BragatoSlejko2005")
    field = compute_field(ev, mesh, gmpe, "PGA", distances={
        "repi": distances,
    })
    expected = [
        10**(-3.27 + 1.95*5. - .202*5.**2
             + (-3.11 + .00751*5.**3)*np.log10(np.hypot(r, 8.9)))
        for r in distances
    ]
    np.testing.assert_allclose(field["PGA"].median, expected, rtol=1e-12)
    np.testing.assert_allclose(field["PGA"].sigma_ln, .399*np.log(10.))


def test_standalone_example(tmp_path, monkeypatch):
    matplotlib = pytest.importorskip("matplotlib")
    matplotlib.use("Agg")
    example = Path(__file__).resolve().parents[2] / (
        "examples/groundmotion/scenario_field.py"
    )
    main = runpy.run_path(str(example))["main"]
    restored = main(["--spacing", "0.5", "--output-dir", str(tmp_path)])
    assert restored.mesh.shape == (4, 5)
    assert restored.imts == ("PGA", "PGV", "SA(0.2)", "SA(1.0)")
    assert restored.provenance["source_geometry"] == "finite"
    assert (tmp_path / "scenario_field.npz").is_file()
    assert (tmp_path / "scenario_field.png").stat().st_size > 0
