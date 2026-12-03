# ****************************************************************************
# Copyright (C) 2019-2026, ShakeLab Developers.
# This file is part of ShakeLab.
#
# ShakeLab is free software: you can redistribute it and/or modify
# it under the terms of the GNU Lesser General Public License as
# published by the Free Software Foundation, either version 3 of the
# License, or (at your option) any later version.
#
# ShakeLab is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
# GNU Lesser General Public License for more details.
#
# You should have received a copy of the GNU Lesser General Public License
# with this download. If not, see <http://www.gnu.org/licenses/>
# ****************************************************************************
"""
ShakeScenario: impact scenario calculator.

This module computes damage probabilities (or exceedance) over an exposure
model by combining:
- ground-motion evaluation (GroundMotionRuntime)
- explicit taxonomy->fragility mapping (TaxonomyTree)
- fragility model database (FragilityCollection)

Design choices
--------------
- The impact layer depends on the engineering-level ground-motion runtime,
  which binds the event to configured shared providers and resolves the
  provider associated with each exposure asset.
- Ground motion is evaluated once per (asset, IMT) and the exact value stored
  in the output is also used by the fragility calculation.
- Damage is computed per typology and then aggregated to the asset level.
  Asset aggregation supports both:
    1) normalized damage *probabilities* (mixture over typologies)
    2) expected *counts* (count-weighted, not normalized)

Conventions
-----------
- GroundMotionRuntime returns provider-resolved (im_median_linear, sigma_ln).
- FragilityModel is queried either deterministically (poe_all) or with
  lognormal IM uncertainty (poe_lognormal_im_all).
- Output can be exceedance ("exceed") or mutually-exclusive states ("state").
"""

from __future__ import annotations

from dataclasses import dataclass
from math import isfinite, isclose
from typing import Any, Dict, List, Literal, Mapping, Optional, Sequence, Tuple
import json, os

from shakelab.engineering.gmdata.associator import GroundMotionRuntime
from shakelab.engineering.exposure.exposure import Asset, ExposureModel
from shakelab.engineering.taxonomy.taxonomy_tree import TaxonomyTree
from shakelab.engineering.fragility.fragility import FragilityCollection


DamageOutput = Literal["state", "exceed"]
UncertaintyMode = Literal["lognormal", "median_only"]
MissingTaxonomyPolicy = Literal["raise", "skip"]
TypologyWeighting = Literal["count", "uniform"]


__all__ = [
    "ImpactConfig",
    "GroundMotionValue",
    "TypologyImpactResult",
    "AssetImpactResult",
    "ImpactResult",
    "compute_impact_scenario",
    "damage_probabilities",
    "state_to_exceedance",
    "expected_exceedance_counts",
    "save_impact_result",
    "save_impact_summary",
    "build_impact_summary",
]


@dataclass(frozen=True)
class ImpactConfig:
    """
    Impact scenario configuration.

    Attributes
    ----------
    uncertainty_mode
        - "lognormal": convolve fragility PoE with IM lognormal
          uncertainty using (median IM, sigma_ln).
        - "median_only": deterministic computation using the
          median IM (sigma_ln ignored).
    output
        - "exceed": return exceedance probabilities P(DS >= level)
        - "state": return mutually exclusive probabilities D0..Dn.
    typology_weighting
        How typologies are mixed at asset level:
        - "count": weights proportional to typology.count (default)
        - "uniform": each typology contributes equally.
    normalize_asset_probabilities
        Must be True: an asset probability must be a normalized mixture.
        Unnormalized sums are not probabilities. Expected counts always
        use typology.count, independently of probability weighting.
    missing_taxonomy
        Behavior when a typology.taxonomy is not found in the
        TaxonomyTree ("raise" or "skip").
    no_damage_key
        Output key for the no-damage state (only for output="state").
    include_typology_breakdown
        If True, the output includes per-typology damage results
        within each asset, including ground-motion values,
        damage probabilities, and expected number of units in
        each damage state. If False, only aggregated asset-level
        damage results are returned.
    """

    uncertainty_mode: UncertaintyMode = "lognormal"
    output: DamageOutput = "state"

    typology_weighting: TypologyWeighting = "count"
    normalize_asset_probabilities: bool = True

    missing_taxonomy: MissingTaxonomyPolicy = "raise"

    no_damage_key: str = "D0"

    include_typology_breakdown: bool = False


@dataclass(frozen=True)
class GroundMotionValue:
    """
    Ground-motion values used in the impact calculation.

    Attributes
    ----------
    imt
        Intensity measure type (e.g. "PGA", "PGV", "SA(0.3)").
    median
        Median IM value in linear scale.
    sigma_ln
        Logarithmic standard deviation (natural log units). May be NaN.
    provider_id
        Identifier of the configured ground-motion provider that produced
        this value.
    unit
        Native median unit declared by the provider, if available.
    """

    imt: str
    median: float
    sigma_ln: float
    provider_id: str
    unit: Optional[str] = None


@dataclass
class TypologyImpactResult:
    """
    Per-typology outputs (within one asset).

    Attributes
    ----------
    taxonomy
        Exposure taxonomy string.
    count
        Number of units for this typology (as provided by exposure).
    probabilities
        Damage probabilities for this typology (keys depend on config.output).
    expected_counts
        Expected counts per state for this typology (always "state"
        convention D0..Dn).
    """

    taxonomy: str
    count: float
    state_probabilities: Dict[str, float]
    expected_counts: Dict[str, float]
    probability_output: DamageOutput = "state"

    @property
    def probabilities(self) -> Dict[str, float]:
        """Configured view of the canonical state distribution."""
        if self.probability_output == "state":
            return dict(self.state_probabilities)
        return self.exceedance_probabilities

    @property
    def exceedance_probabilities(self) -> Dict[str, float]:
        """Probability of reaching or exceeding each damage level."""
        return state_to_exceedance(
            self.state_probabilities, tuple(self.state_probabilities),
        )


@dataclass
class AssetImpactResult:
    """
    Per-asset outputs.

    Attributes
    ----------
    name
        Optional descriptive name of the exposure asset.
    reference_location
        Reference location dict with keys: longitude, latitude, elevation.
    n_units
        Total inventory units, including any unevaluated typologies.
    evaluated_units
        Units contributing to the damage calculation.
    aggregated
        Explicit exposure classification, not inferred from geometry.
    critical
        Optional critical-asset flag from exposure.
    ground_motion_by_imt
        Ground motion values used within this asset, keyed by IMT.
    state_probabilities
        Canonical normalized mixture over evaluated typologies.
        Empty if none were evaluated. Uniform weighting is not the same
        as the expected fraction of inventory units.
    expected_counts
        Asset-level expected counts per state, summed over typologies.
    typologies
        Optional per-typology breakdown, if enabled.
    """

    name: Optional[str]
    reference_location: Dict[str, float]
    n_units: float
    evaluated_units: float
    aggregated: bool
    critical: Optional[bool]
    ground_motion_by_imt: Dict[str, GroundMotionValue]
    state_probabilities: Dict[str, float]
    expected_counts: Dict[str, float]
    probability_output: DamageOutput = "state"
    typologies: Optional[List[TypologyImpactResult]] = None

    @property
    def probabilities(self) -> Dict[str, float]:
        """Configured view of the canonical state distribution."""
        if self.probability_output == "state":
            return dict(self.state_probabilities)
        return self.exceedance_probabilities

    @property
    def exceedance_probabilities(self) -> Dict[str, float]:
        """Exceedance view; empty when no typology was evaluated."""
        if not self.state_probabilities:
            return {}
        return state_to_exceedance(
            self.state_probabilities, tuple(self.state_probabilities),
        )

    @property
    def coverage_fraction(self) -> float:
        """Fraction of inventory units evaluated, not a probability."""
        return self.evaluated_units / self.n_units

    @property
    def expected_fractions(self) -> Dict[str, float]:
        """Expected state fractions among evaluated inventory units."""
        if not self.evaluated_units:
            return {}
        return {
            key: value / self.evaluated_units
            for key, value in self.expected_counts.items()
        }


@dataclass
class ImpactResult:
    """
    Scenario outputs.

    Attributes
    ----------
    assets
        Per-asset results keyed by asset id.
    """

    assets: Dict[str, AssetImpactResult]
    damage_scale_id: str
    damage_levels: Tuple[str, ...]
    probability_output: DamageOutput
    typology_weighting: TypologyWeighting

# ---------------------------------------------------------------------------
# Impact evaluation
# ---------------------------------------------------------------------------

def compute_impact_scenario(
    ground_motion: GroundMotionRuntime,
    exposure_model: ExposureModel,
    taxonomy_tree: TaxonomyTree,
    fragility_collection: FragilityCollection,
    config: Optional[ImpactConfig] = None,
) -> ImpactResult:
    """
    Compute a damage scenario for an exposure model.

    Parameters
    ----------
    ground_motion
        Engineering-level ground-motion runtime bound to the scenario event.
        It resolves the configured provider for each exposure asset and
        evaluates the requested IMT.
    exposure_model
        ExposureModel instance.
    taxonomy_tree
        Explicit taxonomy -> fragility mapping.
    fragility_collection
        Fragility model database.
    config
        Optional ImpactConfig.

    Returns
    -------
    ImpactResult
        Per-asset outputs, optionally including per-typology breakdown.

    Notes
    -----
    - Probability output is a normalized mixture over evaluated typologies.
    - Expected counts are computed as sum(count_typ * P_state_typ), and are
      always returned in "state" convention (D0..Dn).
    """
    cfg = config or ImpactConfig()
    if cfg.output not in ("state", "exceed"):
        raise ValueError("Invalid impact probability output.")
    if cfg.typology_weighting not in ("count", "uniform"):
        raise ValueError("Invalid impact typology weighting.")
    if not cfg.normalize_asset_probabilities:
        raise ValueError("Asset probabilities must be normalized.")
    if cfg.missing_taxonomy not in ("raise", "skip"):
        raise ValueError("Invalid missing taxonomy policy.")
    if cfg.uncertainty_mode not in ("lognormal", "median_only"):
        raise ValueError("Invalid impact uncertainty mode.")
    if (not isinstance(cfg.no_damage_key, str)
            or not cfg.no_damage_key.strip()
            or cfg.no_damage_key != cfg.no_damage_key.strip()):
        raise ValueError("Invalid no-damage state key.")

    assets_out: Dict[str, AssetImpactResult] = {}
    scenario_scale = None

    for asset in exposure_model.assets:
        asset_id = str(asset.id)

        # Reference location (stored in output)
        lon, lat, elev = _asset_reference_lonlat(asset)
        ref_loc = {
            "longitude": lon,
            "latitude": lat,
            "elevation": elev,
        }

        # Ground-motion provider resolution is asset-specific in schema v1.
        gm_resolution = ground_motion.resolve(asset_id)

        is_aggregated = asset.aggregated
        if not isinstance(is_aggregated, bool):
            raise ValueError(f"Asset {asset_id!r}: invalid aggregated flag.")
        if not asset.typologies:
            raise ValueError(f"Asset {asset_id!r}: no typologies.")
        if not is_aggregated and len(asset.typologies) > 1:
            # Non-aggregated asset with multiple typologies is
            # ambiguous (composition vs epistemic uncertainty).
            raise ValueError(
                f"Asset {asset_id!r} is not aggregated but has multiple "
                "typologies. Ambiguous composition vs epistemic "
                "uncertainty. Set aggregated=True or provide a single "
                "typology."
            )

        # Inventory counts must not include fictitious individual units.
        n_units = 0.0
        for typ in asset.typologies:
            if type(typ.count) is not int or typ.count < 1:
                raise ValueError(f"Asset {asset_id!r}: invalid typology count.")
            n_units += float(typ.count)
        if not is_aggregated and n_units != 1.0:
            raise ValueError(
                f"Asset {asset_id!r}: a single building requires count=1."
            )
        evaluated_units = 0.0

        # Typology-level probabilities (for asset mixture)
        typ_prob_list: List[Tuple[Dict[str, float], float]] = []

        # Asset-level expected counts (always "state")
        asset_expected: Dict[str, float] = {}

        # Optional typology breakdown
        typology_out: Optional[List[TypologyImpactResult]]
        if getattr(cfg, "include_typology_breakdown", False):
            typology_out = []
        else:
            typology_out = None

        # Ground motion values used within this asset (by IMT)
        gm_by_imt: Dict[str, GroundMotionValue] = {}

        for typ in asset.typologies:
            taxonomy = str(typ.taxonomy)

            if taxonomy not in taxonomy_tree:
                if cfg.missing_taxonomy == "skip":
                    continue
                raise KeyError(
                    "Exposure taxonomy not found in taxonomy tree: "
                    f"{taxonomy!r}"
                )

            resolved = taxonomy_tree.resolve(taxonomy, fragility_collection)
            if not resolved:
                raise ValueError(
                    f"Empty mapping for taxonomy {taxonomy!r} in taxonomy tree."
                )

            # A single scenario summary requires one declared ordered
            # damage scale. Do not silently combine different definitions.
            scale = resolved[0][0].damage_scale
            scale_key = (scale.id, tuple(scale.levels))
            if scenario_scale is None:
                scenario_scale = scale_key
            elif scenario_scale != scale_key:
                raise ValueError(
                    "Incompatible damage scales in scenario: "
                    f"{scenario_scale!r} vs {scale_key!r}."
                )

            # Determine IMT for this typology (all resolved models share IMT).
            imt = str(resolved[0][0].imt).strip()

            # Evaluate ground motion once per (asset, IMT) and cache it.
            if imt in gm_by_imt:
                gm_val = gm_by_imt[imt]
            else:
                # Preserve the original resolve/context contract for
                # lightweight runtimes used by analytical integrations.
                # Real runtimes additionally resolve asset site properties.
                evaluate_asset = getattr(
                    ground_motion, "evaluate_at_asset", None
                )
                if callable(evaluate_asset):
                    im_med, sigma_ln = evaluate_asset(
                        asset=asset,
                        imt=imt,
                    )
                else:
                    im_med, sigma_ln = (
                        gm_resolution.context.evaluate_at_site(
                            imt=imt,
                            lon=float(lon),
                            lat=float(lat),
                            elevation_m=float(elev),
                            **dict(gm_resolution.parameters),
                        )
                    )
                provider = getattr(gm_resolution.context, "provider", None)
                output_unit = getattr(provider, "output_unit", None)
                unit = output_unit(imt) if callable(output_unit) else None
                gm_val = GroundMotionValue(
                    imt=imt,
                    median=float(im_med),
                    sigma_ln=(
                        float("nan")
                        if sigma_ln is None else float(sigma_ln)
                    ),
                    provider_id=str(gm_resolution.provider_id),
                    unit=unit,
                )
                gm_by_imt[imt] = gm_val

            # Always evaluate mutually exclusive states once.
            probs_state = damage_probabilities(
                resolved=resolved,
                im_median=gm_val.median,
                sigma_ln=gm_val.sigma_ln,
                output="state",
                mode=cfg.uncertainty_mode,
                no_damage_key=cfg.no_damage_key,
            )

            # Weight for asset probability mixture
            if cfg.typology_weighting == "uniform":
                w_typ = 1.0
            else:
                w_typ = float(getattr(typ, "count", 0.0) or 0.0)

            typ_prob_list.append((probs_state, w_typ))

            cnt = float(typ.count)
            evaluated_units += cnt
            for k, p in probs_state.items():
                asset_expected[k] = asset_expected.get(k, 0.0) + cnt * float(p)

            # Optional per-typology breakdown
            if typology_out is not None:
                expected_typ: Dict[str, float] = {}
                for k, p in probs_state.items():
                    expected_typ[k] = cnt * float(p)

                typology_out.append(
                    TypologyImpactResult(
                        taxonomy=taxonomy,
                        count=cnt,
                        state_probabilities=probs_state,
                        expected_counts=expected_typ,
                        probability_output=cfg.output,
                    )
                )

        asset_probs = _mix_probabilities(
            typ_prob_list,
            normalize=cfg.normalize_asset_probabilities,
        )

        assets_out[asset_id] = AssetImpactResult(
            name=asset.name,
            reference_location=ref_loc,
            n_units=n_units,
            evaluated_units=evaluated_units,
            aggregated=is_aggregated,
            critical=asset.critical,
            ground_motion_by_imt=gm_by_imt,
            state_probabilities=asset_probs,
            expected_counts=asset_expected,
            probability_output=cfg.output,
            typologies=typology_out,
        )

    if scenario_scale is None:
        raise ValueError("No exposure typologies were evaluated.")
    return ImpactResult(
        assets=assets_out,
        damage_scale_id=scenario_scale[0],
        damage_levels=(cfg.no_damage_key, *scenario_scale[1]),
        probability_output=cfg.output,
        typology_weighting=cfg.typology_weighting,
    )


def damage_probabilities(
    resolved: List[Tuple[Any, float]],
    im_median: float,
    sigma_ln: float,
    output: DamageOutput = "state",
    mode: UncertaintyMode = "lognormal",
    no_damage_key: str = "D0",
) -> Dict[str, float]:
    """
    Compute weighted damage probabilities for one site and one taxonomy.

    Parameters
    ----------
    resolved
        Output of TaxonomyTree.resolve(): list of (FragilityModel, weight).
        Weights represent epistemic logic-tree weights.
    im_median
        Ground-motion median in linear units for the IMT required by the
        resolved fragility models.
    sigma_ln
        Standard deviation of ln(IM). Must be finite and non-negative in
        lognormal mode; ignored in median_only mode.
    output
        "exceed" -> exceedance probabilities P(DS >= level).
        "state"  -> mutually exclusive probabilities D0..Dn.
    mode
        "lognormal" uses (median IM, sigma_ln) and poe_lognormal_im_all.
        "median_only" uses median IM deterministically via poe_all.
    no_damage_key
        Key used for the no-damage state when output="state".

    Returns
    -------
    dict
        Damage probabilities.
    """
    if not resolved:
        raise ValueError("resolved must be a non-empty list.")

    model0 = resolved[0][0]
    levels_ref = list(model0.damage_scale.levels)
    imt_ref = str(model0.imt).strip()

    # Scientific guards: ensure the mapping is internally consistent.
    for m, _w in resolved[1:]:
        if (m.damage_scale.id != model0.damage_scale.id
                or list(m.damage_scale.levels) != levels_ref):
            raise ValueError(
                "Inconsistent damage scale in taxonomy mapping: "
                f"{model0.damage_scale.id!r} {levels_ref!r} vs "
                f"{m.damage_scale.id!r} {list(m.damage_scale.levels)!r}."
            )
        if str(m.imt).strip() != imt_ref:
            raise ValueError(
                "Inconsistent IMT in taxonomy mapping: "
                f"{imt_ref!r} vs {str(m.imt).strip()!r}. "
                "Do not mix fragility models with different IMT under "
                "the same taxonomy mapping."
            )

    combined: Dict[str, float] = {}
    wsum = 0.0

    for model, w in resolved:
        w_f = float(w)
        if not isfinite(w_f) or w_f <= 0.0:
            continue

        imt = str(model.imt).strip()
        im_med = float(im_median)

        # Scientific guards: avoid silently producing nonsense.
        if not isfinite(im_med) or im_med <= 0.0:
            raise ValueError(
                f"Non-positive IM supplied for IMT={imt}: {im_med}"
            )

        if mode == "lognormal":
            if sigma_ln is None:
                raise ValueError(
                    f"Missing sigma_ln for lognormal IMT={imt}."
                )
            sig = float(sigma_ln)
            if not isfinite(sig) or sig < 0.0:
                raise ValueError(
                    f"Invalid sigma_ln for lognormal IMT={imt}: {sig}"
                )
            poe = model.poe_lognormal_im_all(im_med, sig)
        else:
            poe = _poe_det(model, im_med, levels_ref)

        # Enforce PoE monotonicity before mixing/conversion.
        _enforce_poe_monotone(poe, levels_ref)

        if output == "exceed":
            for lv in levels_ref:
                combined[lv] = combined.get(lv, 0.0) + w_f * _clip01(poe[lv])
        else:
            state = _exceed_to_state(
                poe,
                levels_ref,
                no_damage_key=no_damage_key,
            )
            for key, p in state.items():
                combined[key] = combined.get(key, 0.0) + w_f * _clip01(p)

        wsum += w_f

    if wsum > 0.0:
        for k in list(combined.keys()):
            combined[k] = float(combined[k]) / wsum
    else:
        raise ValueError(
            "No valid fragility weights found in resolved mapping "
            "(wsum <= 0)."
        )

    return combined


def state_to_exceedance(
    states: Mapping[str, float],
    levels: Sequence[str],
) -> Dict[str, float]:
    """Convert normalized state probabilities into ordered exceedances.

    Args:
        states: Mutually exclusive state probabilities.
        levels: All states in ascending severity order, starting with
            the no-damage state.

    Returns:
        Exceedance probabilities, excluding the no-damage state.

    Raises:
        ValueError: If the levels or distribution are invalid.
    """
    ordered = tuple(levels)
    if (len(ordered) < 2 or len(set(ordered)) != len(ordered)
            or set(states) != set(ordered)):
        raise ValueError("State probabilities do not match damage levels.")
    values = [float(states[level]) for level in ordered]
    if (any(not isfinite(p) or p < 0.0 or p > 1.0 for p in values)
            or not isclose(sum(values), 1.0, rel_tol=0.0, abs_tol=1e-10)):
        raise ValueError("State probabilities must be normalized.")
    return {
        level: min(1.0, sum(values[i:]))
        for i, level in enumerate(ordered) if i > 0
    }


def _ensure_output_dir(output_path: str) -> None:
    """
    Create the parent directory of an output file if needed.
    """
    directory = os.path.dirname(os.path.abspath(output_path))
    if directory and not os.path.exists(directory):
        os.makedirs(directory, exist_ok=True)


def _build_damage_scale(
    result: ImpactResult,
    config: ImpactConfig,
) -> Dict[str, Any]:
    """
    Build damage-scale metadata from an impact result.

    Fragility levels represent ordered damage states D1..Dn and their
    associated exceedance probabilities P(DS >= Dk). Expected counts are
    always expressed as mutually exclusive state counts D0..Dn.

    Both probability views are archived. The output configuration
    records the preferred library view (state or exceedance).
    """
    if not result.assets:
        raise ValueError("Empty ImpactResult: no assets were computed.")

    state_levels = list(result.damage_levels)
    no_damage_key = str(config.no_damage_key)
    if (no_damage_key != state_levels[0]
            or config.output != result.probability_output
            or config.typology_weighting != result.typology_weighting):
        raise ValueError("Impact configuration does not match the result.")
    for asset in result.assets.values():
        if not asset.evaluated_units:
            continue
        if (list(asset.state_probabilities) != state_levels
                or list(asset.expected_counts) != state_levels):
            raise ValueError("Incompatible ordered damage states in result.")

    return {
        "id": result.damage_scale_id,
        "output": result.probability_output,
        "levels": state_levels,
        "state_probability_levels": state_levels,
        "exceedance_probability_levels": state_levels[1:],
        "no_damage_key": no_damage_key,
        "expected_counts_convention": "state",
        "probability_weighting": result.typology_weighting,
        "probability_population": (
            "evaluated_units" if result.typology_weighting == "count"
            else "evaluated_typologies"
        ),
        "expected_fraction_denominator": "evaluated_units",
    }


def expected_exceedance_counts(
    counts: Mapping[str, float],
    levels: Sequence[str],
) -> Dict[str, float]:
    """Sum mutually exclusive expected counts at or above each level.

    The first ordered level is the no-damage state. An empty distribution
    denotes unavailable results, not zero damage.
    """
    if not counts:
        return {}
    if (len(levels) < 2 or len(set(levels)) != len(levels)
            or set(counts) != set(levels)):
        raise ValueError("Expected counts do not match damage levels.")
    values = [float(counts[level]) for level in levels]
    if any(not isfinite(value) or value < 0 for value in values):
        raise ValueError("Invalid expected counts.")
    return {
        level: sum(values[index:])
        for index, level in enumerate(levels) if index > 0
    }


def _expected_metrics(
    counts: Mapping[str, float],
    levels: Sequence[str],
    evaluated_units: float,
) -> Dict[str, Any]:
    """Return both expected-count and evaluated-unit fraction views."""
    if not evaluated_units:
        return {
            key: {} for key in (
                "expected_counts", "expected_exceedance_counts",
                "expected_fractions", "expected_exceedance_fractions",
            )
        }
    cumulative = expected_exceedance_counts(counts, levels)
    return {
        "expected_counts": dict(counts),
        "expected_exceedance_counts": cumulative,
        "expected_fractions": {
            key: value / evaluated_units for key, value in counts.items()
        },
        "expected_exceedance_fractions": {
            key: value / evaluated_units for key, value in cumulative.items()
        },
    }


def _serialize_impact_assets(
    result: ImpactResult,
) -> List[Dict[str, Any]]:
    """Serialize per-asset impact results using stable asset ordering."""
    assets_out: List[Dict[str, Any]] = []

    for asset_id in sorted(result.assets.keys()):
        asset = result.assets[asset_id]

        gm_out: Dict[str, Any] = {}
        for imt, gm_val in asset.ground_motion_by_imt.items():
            gm_out[str(imt)] = {
                "median": float(gm_val.median),
                "sigma_ln": (float(gm_val.sigma_ln)
                             if isfinite(gm_val.sigma_ln) else None),
                "provider_id": str(gm_val.provider_id),
                "unit": gm_val.unit,
            }

        asset_obj: Dict[str, Any] = {
            "id": str(asset_id),
            "name": asset.name,
            "reference_location": {
                "longitude": float(asset.reference_location["longitude"]),
                "latitude": float(asset.reference_location["latitude"]),
                "elevation": float(
                    asset.reference_location.get("elevation", 0.0)
                ),
            },
            "n_units": float(asset.n_units),
            "evaluated_units": float(asset.evaluated_units),
            "coverage_fraction": asset.coverage_fraction,
            "aggregated": asset.aggregated,
            "critical": asset.critical,
            "ground_motion": gm_out,
            "damage": {
                "state_probabilities": asset.state_probabilities,
                "exceedance_probabilities": asset.exceedance_probabilities,
                **_expected_metrics(
                    asset.expected_counts, result.damage_levels,
                    asset.evaluated_units,
                ),
            },
        }

        if asset.typologies is not None:
            typ_list: List[Dict[str, Any]] = []
            for typ in asset.typologies:
                typ_list.append(
                    {
                        "taxonomy": str(typ.taxonomy),
                        "count": float(typ.count),
                        "damage": {
                            "state_probabilities": typ.state_probabilities,
                            "exceedance_probabilities":
                                typ.exceedance_probabilities,
                            **_expected_metrics(
                                typ.expected_counts, result.damage_levels,
                                typ.count,
                            ),
                        },
                    }
                )
            asset_obj["typologies"] = typ_list

        assets_out.append(asset_obj)

    return assets_out


def save_impact_result(
    result: ImpactResult,
    output_path: str,
    config: ImpactConfig,
    metadata: Optional[Dict[str, Any]] = None,
    create_dirs: bool = True,
) -> None:
    """
    Save canonical asset-level impact results to JSON.

    The file intentionally does not duplicate scenario or impact
    configuration blocks. Those belong to the resolved job request.

    Parameters
    ----------
    result
        Computed impact result.
    output_path
        Destination JSON file.
    config
        Impact configuration used to derive damage-scale metadata.
    metadata
        Optional lightweight metadata. Avoid file-system paths.
    create_dirs
        If True, create the output parent directory.
    """
    if create_dirs:
        _ensure_output_dir(output_path)

    if not result.assets:
        raise ValueError("Empty ImpactResult: no assets were computed.")

    payload: Dict[str, Any] = {
        "type": "ShakeScenarioImpactAssets",
        "schema_version": "3.0.0",
        "damage_scale": _build_damage_scale(result, config),
        "assets": _serialize_impact_assets(result),
    }

    if metadata:
        payload["metadata"] = metadata

    with open(output_path, "w", encoding="utf-8") as f:
        json.dump(payload, f, indent=2, allow_nan=False)


def build_impact_summary(
    result: ImpactResult,
    config: ImpactConfig,
) -> Dict[str, Any]:
    """
    Build a lightweight impact summary for dashboards and job listings.

    The summary contains only objective aggregate information derived from
    canonical asset-level results. Ranking and presentation-specific metrics
    are intentionally left to the WebUI.
    """
    if not result.assets:
        raise ValueError("Empty ImpactResult: no assets were computed.")

    damage_scale = _build_damage_scale(result, config)
    levels = list(damage_scale["levels"])

    total_units = 0.0
    evaluated_units = 0.0
    expected_totals = {level: 0.0 for level in levels}
    groups = {
        key: {
            "asset_count": 0, "total_units": 0.0,
            "evaluated_units": 0.0,
            "expected_counts": {level: 0.0 for level in levels},
        }
        for key in ("aggregated", "individual")
    }
    imt_stats: Dict[str, Dict[Tuple[Optional[str], str], Any]] = {}

    for asset in result.assets.values():
        total_units += float(asset.n_units)
        evaluated_units += float(asset.evaluated_units)
        group = groups["aggregated" if asset.aggregated else "individual"]
        group["asset_count"] += 1
        group["total_units"] += asset.n_units
        group["evaluated_units"] += asset.evaluated_units

        if asset.evaluated_units:
            for level in levels:
                value = float(asset.expected_counts[level])
                expected_totals[level] += value
                group["expected_counts"][level] += value

        for imt, gm_val in asset.ground_motion_by_imt.items():
            key = str(imt)
            median = float(gm_val.median)
            groups_by_imt = imt_stats.setdefault(key, {})
            group_key = (gm_val.unit, gm_val.provider_id)
            stats = groups_by_imt.setdefault(group_key, {
                "unit": gm_val.unit,
                "provider_id": gm_val.provider_id,
                "min_median": median,
                "max_median": median,
                "asset_count": 0,
            })
            stats["min_median"] = min(stats["min_median"], median)
            stats["max_median"] = max(stats["max_median"], median)
            stats["asset_count"] += 1

    for group in groups.values():
        inventory = group["total_units"]
        evaluated = group["evaluated_units"]
        group["coverage_fraction"] = evaluated / inventory if inventory else None
        group.update(_expected_metrics(
            group["expected_counts"], levels, evaluated,
        ))

    return {
        "type": "ShakeScenarioImpactSummary",
        "schema_version": "3.0.0",
        "asset_count": len(result.assets),
        "total_units": float(total_units),
        "evaluated_units": float(evaluated_units),
        "coverage_fraction": evaluated_units / total_units,
        "aggregation_scope": "inventory_records_overlap_not_assessed",
        "groups": groups,
        "damage_scale": damage_scale,
        **_expected_metrics(expected_totals, levels, evaluated_units),
        "ground_motion": {
            imt: list(by_provider.values())
            for imt, by_provider in imt_stats.items()
        },
    }


def save_impact_summary(
    result: ImpactResult,
    output_path: str,
    config: ImpactConfig,
    create_dirs: bool = True,
) -> None:
    """Save a lightweight impact summary to JSON."""
    if create_dirs:
        _ensure_output_dir(output_path)

    payload = build_impact_summary(
        result=result,
        config=config,
    )

    with open(output_path, "w", encoding="utf-8") as f:
        json.dump(payload, f, indent=2, allow_nan=False)


# ---------------------------------------------------------------------------
# Internals
# ---------------------------------------------------------------------------


def _asset_reference_lonlat(asset: Asset) -> Tuple[float, float, float]:
    """
    Extract reference lon/lat/elevation from an ExposureAsset.

    The exposure schema uses `reference_location` with keys:
    - longitude, latitude, elevation
    """
    loc = getattr(asset, "reference_location", None)
    if not isinstance(loc, Mapping):
        raise ValueError(
            f"Asset {asset.id!r} has no valid reference_location mapping."
        )

    lon = float(loc.get("longitude"))
    lat = float(loc.get("latitude"))
    elev = float(loc.get("elevation", 0.0))

    if not (isfinite(lon) and isfinite(lat) and isfinite(elev)):
        raise ValueError(
            f"Asset {asset.id!r} reference_location has non-finite values."
        )

    return lon, lat, elev


def _mix_probabilities(
    prob_list: Sequence[Tuple[Dict[str, float], float]],
    normalize: bool = True,
) -> Dict[str, float]:
    """
    Mix a list of probability dictionaries with associated weights.

    Scientific guard
    ---------------
    This function enforces that all non-zero-weight probability dictionaries
    share the same set of keys. Mixing distributions with different damage
    keys (e.g. D1D3 vs D1D5) is not scientifically interpretable without an
    explicit remapping policy, so we fail fast.
    """
    out: Dict[str, float] = {}
    wsum = 0.0

    ref_keys: Optional[set[str]] = None

    for probs, w in prob_list:
        w_f = float(w)
        if not isfinite(w_f) or w_f <= 0.0:
            continue

        keys = set(probs.keys())
        if ref_keys is None:
            ref_keys = keys
        elif keys != ref_keys:
            missing = sorted(ref_keys - keys)
            extra = sorted(keys - ref_keys)
            raise ValueError(
                "Inconsistent damage keys while mixing typologies. "
                f"Missing: {missing}. Extra: {extra}."
            )

        for k, p in probs.items():
            out[k] = out.get(k, 0.0) + w_f * float(p)

        wsum += w_f

    if normalize and wsum > 0.0:
        for k in list(out.keys()):
            out[k] = float(out[k]) / wsum

    return out


def _poe_det(model: Any, im: float, levels: Sequence[str]) -> Dict[str, float]:
    """
    Deterministic PoE for all levels; returns scalar floats.
    """
    poe_arr = model.poe_all(float(im))
    out: Dict[str, float] = {}
    for lv in levels:
        # poe_all returns 1D arrays (length 1 for scalar input).
        out[lv] = float(poe_arr[lv][0])
    return out


def _clip01(x: float) -> float:
    """Clip a probability to [0, 1]."""
    if x < 0.0:
        return 0.0
    if x > 1.0:
        return 1.0
    return float(x)


def _exceed_to_state(
    poe: Mapping[str, float],
    levels: Sequence[str],
    no_damage_key: str = "D0",
) -> Dict[str, float]:
    """
    Convert exceedance probabilities into mutually exclusive states.

    Parameters
    ----------
    poe
        Exceedance probabilities keyed by ordered damage state:
        P(DS >= Dk).
    levels
        Ordered damage states from least to most severe, e.g.
        ("D1", "D2", ..., "D5").
    no_damage_key
        Output key for the no-damage state.

    Returns
    -------
    dict
        Mutually exclusive probabilities with keys
        ``no_damage_key, D1, ..., Dn``.

    Notes
    -----
    For q_k = P(DS >= Dk):

        P(D0) = 1 - q_1
        P(Dk) = q_k - q_(k+1),  k = 1..n-1
        P(Dn) = q_n

    The input PoE is expected to be monotone. Numerical monotonicity is
    enforced before this function is called by ``_enforce_poe_monotone``.
    """
    if not levels:
        raise ValueError("levels must be a non-empty sequence.")

    if not isinstance(no_damage_key, str) or not no_damage_key.strip():
        raise ValueError("no_damage_key must be a non-empty string.")

    no_damage_key = no_damage_key.strip()

    if no_damage_key in levels:
        raise ValueError(
            "no_damage_key must not duplicate a damage-state level."
        )

    q = [_clip01(float(poe[lv])) for lv in levels]

    out: Dict[str, float] = {
        no_damage_key: _clip01(1.0 - q[0])
    }

    for i in range(len(levels) - 1):
        out[str(levels[i])] = _clip01(q[i] - q[i + 1])

    out[str(levels[-1])] = _clip01(q[-1])

    # Numerical safety only. With monotone q values the sum is exactly 1
    # apart from floating-point roundoff.
    ssum = sum(out.values())
    if not isfinite(ssum) or ssum <= 0.0:
        raise ValueError(
            "Invalid state-probability sum after exceedance conversion."
        )

    if abs(ssum - 1.0) > 1e-12:
        for key in list(out.keys()):
            out[key] = _clip01(out[key] / ssum)

    return out

def _enforce_poe_monotone(poe: Dict[str, float], levels: Sequence[str]) -> None:
    # Enforce PoE(L1) >= PoE(L2) >= ... >= PoE(Ln)
    prev = 1.0
    for lv in levels:
        val = _clip01(float(poe[lv]))
        if val > prev:
            val = prev
        poe[lv] = val
        prev = val
