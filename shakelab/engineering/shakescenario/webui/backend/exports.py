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


def impact_assets_csv(assets: list[dict[str, Any]]) -> str:
    """Export all assets, all available damage states and all IMTs.

    The wide table uses original IMT units and natural-log sigma.
    Missing values are empty cells. Typology-level results remain in JSON.
    """
    base = ["asset_id", "name", "longitude_deg", "latitude_deg",
            "elevation_m", "n_units"]
    rows = []
    counts = set()
    probabilities = set()
    imts = set()
    for asset in assets:
        location = asset.get("reference_location") or {}
        row = dict(zip(base, [
            _csv_text(asset.get("id")), _csv_text(asset.get("name")),
            _csv_number(location.get("longitude")),
            _csv_number(location.get("latitude")),
            _csv_number(location.get("elevation")),
            _csv_number(asset.get("n_units")),
        ]))
        damage = asset.get("damage") or {}
        for group, prefix, names in (
            ("expected_counts", "expected_", counts),
            ("probabilities", "prob_", probabilities),
        ):
            for level, value in (damage.get(group) or {}).items():
                names.add(level)
                row[prefix + level] = _csv_number(value)
        for imt, value in (asset.get("ground_motion") or {}).items():
            imts.add(imt)
            if value is None:
                continue
            if isinstance(value, (int, float)) and not isinstance(value, bool):
                value = {"median": value}
            if not isinstance(value, dict):
                raise invalid_artifact()
            row[f"imt_{imt}_median"] = _csv_number(value.get("median"))
            row[f"imt_{imt}_sigma_ln"] = _csv_number(value.get("sigma_ln"))
            row[f"imt_{imt}_provider_id"] = _csv_text(
                value.get("provider_id"),
            )
        rows.append(row)

    fields = base + ["expected_" + level for level in sorted(counts)]
    fields += ["prob_" + level for level in sorted(probabilities)]
    fields += [
        f"imt_{imt}_{suffix}" for imt in sorted(imts)
        for suffix in ("median", "sigma_ln", "provider_id")
    ]
    buffer = io.StringIO(newline="")
    writer = csv.DictWriter(buffer, fieldnames=fields)
    writer.writeheader()
    writer.writerows(rows)
    return buffer.getvalue()
