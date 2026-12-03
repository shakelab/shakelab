"""Numerical integration of real fragility models and impact calculation.

The ground-motion evaluator is controlled; the fragility and impact
implementations are real. Parameters are synthetic, not a calibrated
building-class model.
"""

from __future__ import annotations

from dataclasses import replace
from math import log, sqrt
from types import SimpleNamespace

import pytest
from scipy.stats import norm

from shakelab.engineering.exposure.exposure import (
    Asset,
    ExposureModel,
    Typology,
)
from shakelab.engineering.fragility.fragility import (
    DamageScale,
    FragilityCollection,
    FragilityModel,
    IMBounds,
    LognormalDamageModel,
)
from shakelab.engineering.impact import (
    ImpactConfig,
    build_impact_summary,
    compute_impact_scenario,
    save_impact_result,
    state_to_exceedance,
)
from shakelab.engineering.taxonomy.taxonomy_tree import (
    FragilityRef,
    TaxonomyTree,
)


THETA = {"D1": 0.1, "D2": 0.2, "D3": 0.4}
BETA = 0.5
MEDIAN = 0.25
COUNT = 100


def _inputs(sigma):
    levels = tuple(THETA)
    model = FragilityModel(
        id="synthetic_rc",
        taxonomy="RC",
        imt="PGA",
        model_type="lognormal_continuous",
        damage_scale=DamageScale(id="test", levels=levels),
        im_bounds=IMBounds(min=0.0, max=2.0),
        damage_models={
            level: LognormalDamageModel(theta=theta, beta=BETA)
            for level, theta in THETA.items()
        },
    )
    collection = FragilityCollection(models={model.id: model})
    tree = TaxonomyTree(
        mappings={"RC": [FragilityRef(id=model.id, weight=1.0)]},
    )
    exposure = ExposureModel(
        type="ShakeLabExposure",
        schema_version="1.0.0",
        metadata={"name": "Synthetic integration fixture"},
        assets=[
            Asset(
                id="asset_1",
                aggregated=True,
                reference_location={"longitude": 13.0, "latitude": 46.0},
                typologies=[Typology(taxonomy="RC", count=COUNT)],
            ),
        ],
    )

    class Context:
        def evaluate_at_site(self, imt, lon, lat, elevation_m, **kwargs):
            assert imt == "PGA"
            return MEDIAN, sigma

    class Runtime:
        def resolve(self, asset_id):
            return SimpleNamespace(
                provider_id="controlled",
                context=Context(),
                parameters={},
            )

    return Runtime(), exposure, tree, collection


def _expected_states(sigma):
    spread = sqrt(BETA ** 2 + sigma ** 2)
    exceed = [
        norm.cdf(log(MEDIAN / theta) / spread)
        for theta in THETA.values()
    ]
    return dict(zip(
        ("D0", "D1", "D2", "D3"),
        (1.0 - exceed[0],
         exceed[0] - exceed[1],
         exceed[1] - exceed[2],
         exceed[2]),
    ))


@pytest.mark.parametrize("sigma", [0.0, 0.35])
def test_real_fragility_impact_matches_analytic_solution(sigma):
    runtime, exposure, tree, collection = _inputs(sigma)
    result = compute_impact_scenario(
        runtime, exposure, tree, collection,
        config=ImpactConfig(uncertainty_mode="lognormal"),
    )
    asset = result.assets["asset_1"]
    expected = _expected_states(sigma)

    assert asset.n_units == COUNT
    assert asset.ground_motion_by_imt["PGA"].sigma_ln == sigma
    assert sum(asset.probabilities.values()) == pytest.approx(1.0)
    for state, probability in expected.items():
        assert asset.probabilities[state] == pytest.approx(
            probability, abs=1e-12,
        )
        assert asset.expected_counts[state] == pytest.approx(
            COUNT * probability, abs=1e-10,
        )
    assert sum(asset.expected_counts.values()) == pytest.approx(COUNT)


@pytest.mark.parametrize("sigma", [None, float("nan")])
def test_missing_uncertainty_rejected_in_lognormal_mode(sigma):
    runtime, exposure, tree, collection = _inputs(sigma)
    with pytest.raises(ValueError, match="sigma_ln"):
        compute_impact_scenario(
            runtime, exposure, tree, collection,
            config=ImpactConfig(uncertainty_mode="lognormal"),
        )


def test_median_only_ignores_missing_uncertainty():
    runtime, exposure, tree, collection = _inputs(None)
    result = compute_impact_scenario(
        runtime, exposure, tree, collection,
        config=ImpactConfig(uncertainty_mode="median_only"),
    )
    expected = _expected_states(0.0)
    actual = result.assets["asset_1"].probabilities
    for state, probability in expected.items():
        assert actual[state] == pytest.approx(probability, abs=1e-12)


def test_state_and_exceedance_share_one_canonical_distribution():
    inputs = _inputs(0.35)
    states = compute_impact_scenario(*inputs, ImpactConfig(output="state"))
    exceed = compute_impact_scenario(*inputs, ImpactConfig(output="exceed"))
    a = states.assets["asset_1"]
    b = exceed.assets["asset_1"]
    assert a.state_probabilities == b.state_probabilities
    assert a.expected_counts == b.expected_counts
    assert b.probabilities == pytest.approx(a.exceedance_probabilities)
    assert a.exceedance_probabilities == pytest.approx({
        "D1": sum(a.probabilities[k] for k in ("D1", "D2", "D3")),
        "D2": sum(a.probabilities[k] for k in ("D2", "D3")),
        "D3": a.probabilities["D3"],
    })
    with pytest.raises(ValueError, match="normalized"):
        state_to_exceedance({"none": 0.2, "high": 0.3}, ["none", "high"])


def test_mixed_inventory_and_partial_coverage(tmp_path):
    import json

    runtime, exposure, tree, collection = _inputs(0.0)
    exposure.assets[0].typologies.append(Typology(taxonomy="missing", count=25))
    exposure.assets.append(Asset(
        id="single", aggregated=False, critical=True,
        reference_location={"longitude": 13.1, "latitude": 46.0},
        typologies=[Typology(taxonomy="RC", count=1)],
    ))
    exposure.assets.append(Asset(
        id="uncovered", aggregated=True,
        reference_location={"longitude": 13.2, "latitude": 46.0},
        typologies=[Typology(taxonomy="missing", count=10)],
    ))
    cfg = ImpactConfig(missing_taxonomy="skip", output="exceed")
    result = compute_impact_scenario(runtime, exposure, tree, collection, cfg)
    agg = result.assets["asset_1"]
    assert agg.aggregated
    assert agg.n_units == 125
    assert agg.evaluated_units == 100
    assert agg.coverage_fraction == pytest.approx(0.8)
    assert sum(agg.expected_counts.values()) == pytest.approx(100)
    assert sum(agg.expected_fractions.values()) == pytest.approx(1)
    assert not result.assets["single"].aggregated
    assert result.assets["single"].critical is True
    assert result.assets["uncovered"].probabilities == {}
    assert result.assets["uncovered"].expected_counts == {}
    summary = build_impact_summary(result, cfg)
    assert summary["total_units"] == 136
    assert summary["evaluated_units"] == 101
    assert summary["coverage_fraction"] == pytest.approx(101 / 136)
    assert summary["groups"]["aggregated"]["total_units"] == 135
    assert summary["groups"]["individual"]["evaluated_units"] == 1
    assert summary["aggregation_scope"] == "inventory_records_overlap_not_assessed"
    assert sum(summary["expected_counts"].values()) == pytest.approx(101)
    path = tmp_path / "impact.json"
    save_impact_result(result, str(path), cfg)
    payload = json.loads(path.read_text())
    assert payload["damage_scale"]["output"] == "exceed"
    assert payload["damage_scale"]["id"] == "test"
    assets = {asset["id"]: asset for asset in payload["assets"]}
    assert assets["single"]["aggregated"] is False
    assert assets["single"]["critical"] is True
    assert assets["asset_1"]["evaluated_units"] == 100
    assert assets["uncovered"]["damage"]["state_probabilities"] == {}
    assert assets["uncovered"]["damage"]["exceedance_probabilities"] == {}
    damage = assets["asset_1"]["damage"]
    assert damage["state_probabilities"] == pytest.approx(agg.state_probabilities)
    assert damage["exceedance_probabilities"] == pytest.approx(
        agg.exceedance_probabilities,
    )
    assert damage["expected_exceedance_counts"]["D2"] == pytest.approx(
        agg.expected_counts["D2"] + agg.expected_counts["D3"],
    )
    assert damage["expected_exceedance_fractions"]["D2"] == pytest.approx(
        damage["expected_exceedance_counts"]["D2"] / agg.evaluated_units,
    )
    assert summary["expected_exceedance_counts"]["D2"] == pytest.approx(
        summary["expected_counts"]["D2"] + summary["expected_counts"]["D3"],
    )


def test_single_building_cannot_have_multiple_units():
    runtime, exposure, tree, collection = _inputs(0.0)
    exposure.assets[0].aggregated = False
    with pytest.raises(ValueError, match="count=1"):
        compute_impact_scenario(runtime, exposure, tree, collection)


def test_unnormalized_mixture_is_not_a_probability():
    with pytest.raises(ValueError, match="normalized"):
        compute_impact_scenario(
            *_inputs(0.0), ImpactConfig(normalize_asset_probabilities=False),
        )


def test_different_declared_scales_cannot_share_a_summary():
    runtime, exposure, tree, collection = _inputs(0.0)
    model = collection.models["synthetic_rc"]
    other = replace(
        model, id="other", taxonomy="OTHER",
        damage_scale=DamageScale(id="other_scale", levels=tuple(THETA)),
    )
    collection.models[other.id] = other
    tree.mappings["OTHER"] = [FragilityRef(id=other.id, weight=1.0)]
    exposure.assets.append(Asset(
        id="other_asset", aggregated=True,
        reference_location={"longitude": 13.0, "latitude": 46.0},
        typologies=[Typology(taxonomy="OTHER", count=10)],
    ))
    with pytest.raises(ValueError, match="Incompatible damage scales"):
        compute_impact_scenario(runtime, exposure, tree, collection)


def test_uniform_mixture_is_distinct_from_count_weighted_fraction():
    runtime, exposure, tree, collection = _inputs(0.0)
    model = collection.models["synthetic_rc"]
    other = replace(
        model, id="other", taxonomy="OTHER",
        damage_models={
            level: LognormalDamageModel(theta=theta * 2, beta=BETA)
            for level, theta in THETA.items()
        },
    )
    collection.models[other.id] = other
    tree.mappings["OTHER"] = [FragilityRef(id=other.id, weight=1.0)]
    exposure.assets[0].typologies.append(Typology(taxonomy="OTHER", count=1))
    inputs = runtime, exposure, tree, collection
    weighted = compute_impact_scenario(*inputs, ImpactConfig()).assets["asset_1"]
    uniform = compute_impact_scenario(
        *inputs, ImpactConfig(typology_weighting="uniform"),
    ).assets["asset_1"]
    assert uniform.expected_counts == weighted.expected_counts
    assert weighted.probabilities == pytest.approx(weighted.expected_fractions)
    assert uniform.probabilities != pytest.approx(uniform.expected_fractions)
