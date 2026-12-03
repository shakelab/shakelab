"""Tabular exports of canonical asset results, without recalculation."""

import csv
import io
import math
from typing import Any

from .errors import invalid_artifact


def _csv_text(value: Any) -> str:
    """Neutralize spreadsheet formula prefixes in untrusted text cells."""
    if value is None:
        return ""
    if not isinstance(value, (str, int, float)) or isinstance(value, bool):
        raise invalid_artifact()
    text = str(value)
    if (text.lstrip().startswith(("=", "+", "-", "@"))
            or text.startswith(("\t", "\r", "\n"))):
        return "'" + text
    return text


def _csv_number(value: Any) -> int | float | str:
    """Preserve zero and signed numeric values; do not invent missing data."""
    if value is None:
        return ""
    if (isinstance(value, bool) or not isinstance(value, (int, float))
            or (isinstance(value, float) and not math.isfinite(value))):
        raise invalid_artifact()
    return value


def impact_assets_csv(data: dict[str, Any]) -> str:
    """Export all assets, ordered damage levels and native IMT values."""
    scale = data["damage_scale"]
    levels = scale["levels"]
    base = [
        "asset_id", "name", "aggregated", "critical", "longitude_deg",
        "latitude_deg", "elevation_m", "n_units", "evaluated_units",
        "coverage_fraction", "damage_scale_id", "probability_weighting",
    ]
    metrics = (
        ("expected_counts", "expected_state_", levels),
        ("expected_exceedance_counts", "expected_ge_", levels[1:]),
        ("expected_fractions", "fraction_state_", levels),
        ("expected_exceedance_fractions", "fraction_ge_", levels[1:]),
        ("state_probabilities", "prob_state_", levels),
        ("exceedance_probabilities", "prob_ge_", levels[1:]),
    )
    rows = []
    imts = set()
    for asset in data["assets"]:
        location = asset["reference_location"]
        row = dict(zip(base, [
            _csv_text(asset["id"]), _csv_text(asset.get("name")),
            str(asset["aggregated"]).lower(),
            "" if asset.get("critical") is None
            else str(asset["critical"]).lower(),
            _csv_number(location["longitude"]),
            _csv_number(location["latitude"]),
            _csv_number(location.get("elevation")),
            _csv_number(asset["n_units"]),
            _csv_number(asset["evaluated_units"]),
            _csv_number(asset["coverage_fraction"]),
            _csv_text(scale.get("id")),
            _csv_text(scale.get("probability_weighting")),
        ]))
        for group, prefix, names in metrics:
            for level in names:
                row[prefix + level] = _csv_number(
                    asset["damage"][group].get(level),
                )
        for imt, value in asset["ground_motion"].items():
            imts.add(imt)
            row[f"imt_{imt}_median"] = _csv_number(value.get("median"))
            row[f"imt_{imt}_sigma_ln"] = _csv_number(value.get("sigma_ln"))
            row[f"imt_{imt}_provider_id"] = _csv_text(value.get("provider_id"))
            row[f"imt_{imt}_unit"] = _csv_text(value.get("unit"))
        rows.append(row)

    fields = base + [
        prefix + level for _, prefix, names in metrics for level in names
    ]
    fields += [
        f"imt_{imt}_{suffix}" for imt in sorted(imts)
        for suffix in ("median", "sigma_ln", "provider_id", "unit")
    ]
    buffer = io.StringIO(newline="")
    writer = csv.DictWriter(buffer, fieldnames=fields)
    writer.writeheader()
    writer.writerows(rows)
    return buffer.getvalue()
