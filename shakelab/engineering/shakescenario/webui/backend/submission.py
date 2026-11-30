"""Validate the WebUI scenario request before canonical client submission."""

from datetime import datetime, timezone
import math
import re
from typing import Any

from shakelab.groundmotion.providers import (
    validate_source_geometry,
    validate_source_parameters,
)


class SubmissionError(ValueError):
    """Invalid form fields, with structured diagnostics."""

    def __init__(
        self, fields: dict[str, str], missing: tuple | list = (),
    ) -> None:
        self.fields = fields
        self.missing = list(missing)
        super().__init__("Invalid scenario parameters.")


def _blank(value: Any) -> bool:
    return value is None or (isinstance(value, str) and not value.strip())


def _number(value: Any) -> float:
    if isinstance(value, bool) or not isinstance(value, (str, int, float)):
        raise ValueError("Must be a finite number.")
    try:
        number = float(value)
    except (ValueError, OverflowError) as exc:
        raise ValueError("Must be a finite number.") from exc
    if not math.isfinite(number):
        raise ValueError("Must be a finite number.")
    return number


def _utc(value: str) -> str:
    """Require an ISO-8601 datetime with explicit offset; normalize UTC."""
    if not re.fullmatch(
        r"[0-9]{4}-[0-9]{2}-[0-9]{2}T[0-9]{2}:[0-9]{2}:"
        r"[0-9]{2}(?:\.[0-9]{1,6})?(?:Z|[+-][0-9]{2}:[0-9]{2})",
        value,
    ):
        raise ValueError("Use ISO-8601 with an explicit timezone.")
    if not value.endswith("Z"):
        hours = int(value[-5:-3])
        minutes = int(value[-2:])
        if hours > 23 or minutes > 59:
            raise ValueError("Invalid timezone offset.")
    # Python 3.10 accepts three or six fractional-second digits.
    value = re.sub(
        r"\.([0-9]{1,6})(?=Z|[+-])",
        lambda match: "." + match.group(1).ljust(6, "0"),
        value,
    )
    try:
        dt = datetime.fromisoformat(value.replace("Z", "+00:00"))
        if dt.utcoffset() is None:
            raise ValueError()
        return dt.astimezone(timezone.utc).isoformat().replace(
            "+00:00", "Z",
        )
    except (ValueError, OverflowError) as exc:
        raise ValueError("Invalid origin time.") from exc


def parse_scenario(data: Any) -> dict[str, Any]:
    """Return validated keyword arguments for the WebUI client adapter.

    Blank optional fields do not override model defaults. Rupture
    consistency and provider-specific requirements belong to the server.
    """
    if not isinstance(data, dict):
        raise SubmissionError({"request": "Expected a JSON object."})
    required = ("model_id", "magnitude", "longitude", "latitude", "depth")
    allowed = set(required) | {
        "tag", "origin_time", "event_id", "source_geometry",
        "source_parameters",
    }
    missing = [key for key in required if _blank(data.get(key))]
    errors = {key: "Required field." for key in missing}
    values = {}
    if set(data) - allowed:
        errors["request"] = "Unknown scenario field(s)."

    for key in ("model_id", "tag", "origin_time", "event_id"):
        value = data.get(key)
        if _blank(value):
            continue
        if not isinstance(value, str):
            errors[key] = "Must be a string."
            continue
        value = value.strip()
        if key == "origin_time":
            try:
                value = _utc(value)
            except ValueError as exc:
                errors[key] = str(exc)
                continue
        values[key] = value

    for key in ("magnitude", "longitude", "latitude", "depth"):
        if key in missing:
            continue
        try:
            number = _number(data[key])
            if key == "longitude" and not -180 <= number <= 180:
                raise ValueError("Must be between -180 and 180 degrees.")
            if key == "latitude" and not -90 <= number <= 90:
                raise ValueError("Must be between -90 and 90 degrees.")
            if key == "depth" and not math.isfinite(number * 1000):
                raise ValueError("Depth in metres must be finite.")
            values[key] = number
        except ValueError as exc:
            errors[key] = str(exc)

    geometry = data.get("source_geometry")
    if not _blank(geometry):
        try:
            validate_source_geometry(geometry)
            values["source_geometry"] = geometry
        except (ValueError, TypeError) as exc:
            errors["source_geometry"] = str(exc)

    parameters = data.get("source_parameters")
    if parameters is not None:
        if not isinstance(parameters, dict):
            errors["source_parameters"] = "Expected an object."
        else:
            for name, value in parameters.items():
                field = f"source_parameters.{name}"
                try:
                    validate_source_parameters({name: value})
                    if name in ("length", "width", "area", "aspect_ratio"):
                        if value <= 0:
                            raise ValueError("Must be strictly positive.")
                    if name in ("along_fraction", "down_fraction"):
                        if not 0 <= value <= 1:
                            raise ValueError("Must be between 0 and 1.")
                    if name in ("ztor", "upper_seismogenic_depth",
                                "lower_seismogenic_depth") and value < 0:
                        raise ValueError("Must be nonnegative.")
                except (ValueError, TypeError, OverflowError) as exc:
                    errors[field] = str(exc)
            if parameters:
                values["source_parameters"] = parameters

    if errors:
        raise SubmissionError(errors, missing)
    return values
