"""Optional ground-motion products and independent field semantics."""

import json
from types import SimpleNamespace

import numpy as np
import pytest

from shakelab.engineering.gmdata.associator import (
    GroundMotionModel, GroundMotionProviderConfig,
)
from shakelab.engineering.shakescenario.ground_motion_products import (
    generate_products, normalize_products, product_limits,
)
from shakelab.groundmotion.fieldio import load_field
from shakelab.groundmotion.providers import ScenarioEvent


def model():
    ground_motion = GroundMotionModel(
        type="ShakeLabGroundMotion", schema_version="1.0.0",
        providers=[GroundMotionProviderConfig(
            "bssa", "gmpe", default=True,
            config={"gmpe_name": "BooreEtAl2014",
                    "source_geometry": "point"},
        )],
        reference_vs30=760.,
    )
    return SimpleNamespace(
        ground_motion=ground_motion,
        exposure=SimpleNamespace(assets=[
            SimpleNamespace(reference_location={
                "longitude": 13., "latitude": 46.,
            }),
            SimpleNamespace(reference_location={
                "longitude": 13.2, "latitude": 46.2,
            }),
        ]),
    )


def product_request():
    return {
        "id": "regional", "provider_id": "bssa", "imts": ["PGA", "PGV"],
        "mesh": {"type": "regular", "bounds": [13., 46., 13.2, 46.2],
                 "spacing_deg": .1},
    }


def test_disabled_and_invalid_requests():
    limits = product_limits({})
    assert normalize_products({}, model(), limits) == []
    for changes in (
        {"id": "../escape"}, {"provider_id": "missing"},
        {"imts": ["PGA", "PGA"]}, {"site": {"type": "raster"}},
        {"site": {"type": "constant", "parameters": {"vs30": False}}},
        {"mesh": {"type": "regular", "bounds": [13, 46, 14, 47],
                  "spacing_deg": 1e-300}},
    ):
        with pytest.raises(ValueError):
            normalize_products(
                {"ground_motion": [{**product_request(), **changes}]},
                model(), limits,
            )
    with pytest.raises(ValueError, match="Duplicate"):
        normalize_products(
            {"ground_motion": [product_request(), product_request()]},
            model(), limits,
        )


def test_reference_vs30_and_explicit_override(tmp_path):
    scenario = model()
    event = ScenarioEvent.from_lonlat_depth(
        6., 13., 46., 8., magnitude_type="Mw",
        source_parameters={"rake": 90.},
    )
    runtime = scenario.ground_motion.runtime(event, record_source_trace=True)
    alternate = {
        **product_request(), "id": "alternate",
        "site": {"type": "constant", "parameters": {"vs30": 400.},
                 "elevation_m": 100.},
        "mesh": {"type": "regular", "domain": "model_extent",
                 "spacing_deg": .1},
    }
    limits = product_limits({})
    products = normalize_products(
        {"ground_motion": [product_request(), alternate]}, scenario, limits,
    )
    trace = runtime.source_trace()
    (tmp_path / "results").mkdir()
    catalog_path = generate_products(products, runtime, tmp_path, limits)
    catalog = json.loads((tmp_path / catalog_path).read_text())
    assert len(catalog["products"]) == 2
    assert runtime.source_trace() == trace
    folder = (tmp_path / catalog_path).parent
    original = load_field(folder / "regional.npz")
    changed = load_field(folder / "alternate.npz")
    assert original.mesh.shape == (3, 3)
    np.testing.assert_allclose(original.provenance["site_parameters"]["vs30"],
                               760.)
    np.testing.assert_allclose(changed.provenance["site_parameters"]["vs30"],
                               400.)
    np.testing.assert_allclose(changed.mesh.to_arrays()[2], 100.)
    assert not np.allclose(original["PGA"].median, changed["PGA"].median)
    direct, _ = runtime.provider("bssa").evaluate(
        "PGA", original.mesh, event, site_parameters={"vs30": 760.},
    )
    np.testing.assert_allclose(original["PGA"].median.ravel(), direct)


def test_imported_native_products(tmp_path):
    from shakelab.groundmotion.fieldio import load_observations
    from tests.groundmotion.test_shakemap_provider import (
        GRID_XML, UNCERTAINTY_XML,
    )

    sm = tmp_path / "map"
    sm.mkdir()
    (sm / "grid.xml").write_text(GRID_XML, encoding="utf-8")
    (sm / "uncertainty.xml").write_text(
        UNCERTAINTY_XML, encoding="utf-8",
    )
    imt = tmp_path / "observations.json"
    imt.write_text(json.dumps({
        "type": "ShakeScenarioIMT", "schema_version": "1.0.0",
        "imts": {"PGA": {"units": "g"}},
        "stations": [{
            "station_code": "A", "longitude": 13., "latitude": 46.,
            "values": {"PGA": 0.},
        }],
    }), encoding="utf-8")
    gm = GroundMotionModel(
        type="ShakeLabGroundMotion", schema_version="1.0.0",
        providers=[
            GroundMotionProviderConfig(
                "map", "shakemap",
                config={"root_path": str(tmp_path)},
            ),
            GroundMotionProviderConfig(
                "stations", "imt",
                config={"root_path": str(tmp_path)},
            ),
        ],
    )
    event = ScenarioEvent.from_lonlat_depth(
        5., 13., 46., 10., event_id="TEST-1",
    )
    runtime = gm.runtime(
        event, product_paths={"map": sm, "stations": imt},
    )
    limits = product_limits({})
    requests = normalize_products({"ground_motion": [
        {"id": "map", "provider_id": "map", "imts": ["PGA"]},
        {"id": "points", "provider_id": "stations", "imts": ["PGA"]},
    ]}, SimpleNamespace(ground_motion=gm), limits)
    (tmp_path / "results").mkdir()
    catalog_path = tmp_path / generate_products(
        requests, runtime, tmp_path, limits,
    )
    field = load_field(catalog_path.parent / "map.npz")
    observations = load_observations(catalog_path.parent / "points.npz")
    np.testing.assert_allclose(field["PGA"].median, [[.1, .2], [.3, .4]])
    assert field.provenance["resampling"] is None
    assert observations.station_codes == ("A",)
    assert observations["PGA"].values[0] == 0.
    entries = json.loads(catalog_path.read_text())["products"]
    assert entries[0]["uncertainty_kind"] == "shakemap_product_ln"
    assert entries[1]["kind"] == "observations"
    assert entries[1]["imts"]["PGA"]["quantities"] == ["values"]


@pytest.mark.parametrize("enabled,fail", [(False, False), (True, False),
                                         (True, True)])
def test_worker_product_publication(tmp_path, monkeypatch, enabled, fail):
    from shakelab.engineering import impact
    from shakelab.engineering.shakescenario import shakeserver
    from shakelab.engineering.shakescenario.database import JobDatabase

    scenario = model()
    scenario.taxonomy_tree = object()
    scenario.fragility = object()
    monkeypatch.setattr(shakeserver, "load_model", lambda *a: scenario)
    monkeypatch.setattr(impact, "ImpactConfig", lambda **kw: kw)
    monkeypatch.setattr(
        impact, "compute_impact_scenario", lambda **kw: {"impact": 123},
    )

    def save_result(result, output_path, **kwargs):
        from pathlib import Path
        Path(output_path).write_text(json.dumps(result), encoding="utf-8")

    monkeypatch.setattr(impact, "save_impact_result", save_result)
    monkeypatch.setattr(impact, "save_impact_summary", save_result)
    db = JobDatabase(tmp_path / "jobs.db")
    db.initialize()
    cfg = SimpleNamespace(
        paths=SimpleNamespace(model_root=tmp_path), server={},
    )
    server = shakeserver.ShakeScenarioServer(
        "127.0.0.1", 0, db, tmp_path / "runs", cfg, workers=1,
    )
    params = {
        "models": {"model_id": "test"},
        "scenario": {"event": {
            "magnitude": 6., "hypocentre": {
                "longitude": 13., "latitude": 46., "elevation": -8000.,
            },
            "source_parameters": {"rake": 90.},
        }},
    }
    if enabled:
        item = product_request()
        if fail:
            item["imts"] = ["unsupported"]
        params["output"] = {"ground_motion": normalize_products(
            {"ground_motion": [item]}, scenario, product_limits({}),
        )}
    job_id = db.create_job(params)
    folder = server._job_dir(job_id)
    (folder / "results").mkdir(parents=True)
    try:
        server._run_job(job_id, params, folder, server._job_generation)
    finally:
        server._executor.shutdown(wait=True)
    manifest = json.loads((folder / "manifest.json").read_text())
    if fail:
        assert db.get_job(job_id)["status"] == "failed"
        assert "ground_motion_catalog" not in manifest["artifacts"]
        assert not (folder / "results/ground_motion/catalog.json").exists()
    else:
        assert db.get_job(job_id)["status"] == "completed", db.get_job(job_id)
        assert json.loads(
            (folder / "results/impact_assets.json").read_text()
        ) == {"impact": 123}
        assert ("ground_motion_catalog" in manifest["artifacts"]) == enabled
