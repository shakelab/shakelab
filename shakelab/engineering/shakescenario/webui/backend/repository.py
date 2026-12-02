"""Filesystem repository for ShakeScenario WebUI data."""

from __future__ import annotations

import json
import logging
import math
import re
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

from shakelab.engineering.shakescenario.models import JobStatus
from shakelab.engineering.shakescenario.model_revision import file_sha256

from .config import WebUIConfig
from .errors import (
    ArtifactError, confined_path, invalid_artifact, missing_artifact,
)
from .models import (
    EventInfo,
    JsonDict,
    AssetImpact,
    ResultLayer,
    ScenarioRun,
    parse_run_id,
)
from .layers import build_impact_geojson

LOGGER = logging.getLogger(__name__)

JOB_STATES = {status.value for status in JobStatus}


def _job_status(value: Any) -> str:
    """Return a recognized status or unknown."""
    if isinstance(value, str) and value in JOB_STATES:
        return value
    return "unknown"


def _utc_timestamp(value: Any) -> str | None:
    """Convert database Unix seconds to a UTC presentation timestamp."""
    if not isinstance(value, (int, float)):
        return None
    try:
        return datetime.fromtimestamp(value, tz=timezone.utc).isoformat()
    except (ValueError, OverflowError, OSError):
        return None


class ScenarioRepository:
    """Read ShakeScenario runs, models, and outputs from the filesystem."""

    def __init__(self, config: WebUIConfig):
        self.config = config

    def has_run_directory(self, job_id: str) -> bool:
        """Check for a canonical, non-symlink run directory."""
        parse_run_id(job_id)
        try:
            return self._run_dir(job_id).is_dir()
        except ArtifactError:
            return False

    def list_runs(
        self, jobs: dict[int, JsonDict] | None = None,
    ) -> list[ScenarioRun]:
        """Combine registered jobs with historical filesystem runs.

        None denotes unavailable server data; an empty dictionary
        denotes a successful server response with no registered jobs.
        """
        runs_dir = self.config.runs_dir
        job_ids = set(jobs or {})
        if runs_dir.is_dir():
            for path in runs_dir.iterdir():
                try:
                    job_id = parse_run_id(path.name)
                except ValueError:
                    continue
                if self.has_run_directory(path.name):
                    job_ids.add(job_id)

        return [
            self.read_run(
                f"job_{job_id:06d}",
                job=(jobs or {}).get(job_id),
                server_available=jobs is not None,
            )
            for job_id in sorted(job_ids, reverse=True)
        ]

    @staticmethod
    def _read_metadata(root: Path, relative: str) -> JsonDict:
        """Read summary metadata without breaking the whole archive."""
        try:
            path = confined_path(root, relative)
            value = ScenarioRepository._read_json(path, default={})
            if isinstance(value, dict):
                return value
            LOGGER.warning("Invalid run metadata object: %s", path)
        except (OSError, ValueError):
            LOGGER.warning("Unable to read run metadata: %s", relative)
        return {}

    def read_run(
        self, job_id: str, *, job: JsonDict | None = None,
        server_available: bool = False,
    ) -> ScenarioRun:
        """Read a run summary; a server record takes status precedence."""
        has_directory = self.has_run_directory(job_id)
        manifest = {}
        request = {}
        has_error = False
        if has_directory:
            run_dir = self._run_dir(job_id)
            manifest = self._read_metadata(run_dir, "manifest.json")
            request = self._read_metadata(run_dir, "request.json")
            for relative in ("logs/error.log", "error.txt"):
                try:
                    path = confined_path(run_dir, relative)
                    has_error = has_error or self._has_non_empty_file(path)
                except (OSError, ArtifactError):
                    LOGGER.warning("Unable to inspect run error: %s",
                                   relative)

        error = manifest.get("error")
        if not isinstance(error, dict):
            error = None

        if job is not None:
            request = self._first_dict(job, ["params"])

        event_data = self._extract_event_data(
            request, manifest if job is None else {},
        )
        hypocentre = self._first_dict(
            event_data,
            ["hypocentre", "hypocenter", "source", "location"],
        )

        event = EventInfo(
            origin_time=self._first_value(
                event_data,
                ["origin_time", "time", "datetime"],
            ),
            magnitude=self._as_float(self._first_value(
                event_data,
                ["magnitude", "mag", "mw", "Mw", "ML", "ml"],
            )),
            depth_km=self._extract_depth_km(event_data, hypocentre),
            latitude=self._as_float(self._first_value(
                hypocentre or event_data,
                ["latitude", "lat"],
            )),
            longitude=self._as_float(self._first_value(
                hypocentre or event_data,
                ["longitude", "lon", "lng"],
            )),
            place=self._first_value(
                event_data,
                ["place", "location", "description", "name"],
            ),
            event_id=self._first_value(event_data, ["event_id"]),
            source_geometry=self._first_value(
                event_data, ["source_geometry"],
            ),
            source_parameters=self._first_dict(
                event_data, ["source_parameters"],
            ),
        )

        status = _job_status(self._first_value(manifest, ["status", "state"]))
        status_source = "manifest" if status != "unknown" else "unknown"
        if status == "unknown" and has_error:
            status = "failed"
            status_source = "error_log"

        model_id = None
        if job is None:
            model_id = self._first_value(
                manifest, ["model_id", "model", "exposure_model"],
            )
        if model_id is None:
            model_id = self._first_value(
                self._first_dict(request, ["models", "model"]),
                ["model_id", "id", "name"],
            )

        created_at = self._first_value(
            manifest, ["created_at", "creation_time", "started_at"],
        )
        completed_at = self._first_value(
            manifest, ["completed_at", "end_time", "finished_at"],
        )
        if job is not None:
            status = _job_status(job.get("status"))
            status_source = "server"
            created_at = _utc_timestamp(job.get("created_at"))
            completed_at = _utc_timestamp(job.get("ended_at"))
            if status != "failed":
                error = None
                has_error = False
            else:
                message = job.get("error")
                has_error = True
                if error is None and isinstance(message, str) and message:
                    error = {"message": message}

        return ScenarioRun(
            job_id=job_id,
            status=status,
            model_id=model_id,
            event=event,
            created_at=created_at,
            completed_at=completed_at,
            has_error=has_error,
            error=error,
            status_source=status_source,
            registered=True if job is not None else (
                False if server_available else None
            ),
            has_run_directory=has_directory,
        )

    def read_source_summary(self, job_id: str) -> list[JsonDict] | None:
        """Summarize distinct resolved source snapshots from the trace.

        Repeated IMT/site evaluations with the same source are grouped.
        Legacy runs need not contain a source trace.
        """
        run_dir = self._require_run_dir(job_id)
        path = self._artifact_path(job_id, "source_trace")
        if not path.exists():
            return None
        trace = self._read_json(path)
        if (
            not isinstance(trace, dict)
            or trace.get("type") != "ShakeScenarioSourceTrace"
            or not isinstance(trace.get("providers"), dict)
        ):
            raise invalid_artifact()
        summaries = []
        for provider_id, provider in trace["providers"].items():
            if not isinstance(provider, dict):
                raise invalid_artifact()
            evaluations = provider.get("evaluations")
            if not isinstance(evaluations, list):
                raise invalid_artifact()
            groups = {}
            for record in evaluations:
                if not isinstance(record, dict):
                    raise invalid_artifact()
                rupture = record.get("rupture")
                scaling = record.get("scaling")
                if rupture is not None and not isinstance(rupture, dict):
                    raise invalid_artifact()
                if scaling is not None and not isinstance(scaling, dict):
                    raise invalid_artifact()
                item = {
                    "provider_id": provider_id,
                    "source_geometry": record.get("source_geometry"),
                    "rupture": None if rupture is None else {
                        key: rupture.get(key) for key in (
                            "strike", "dip", "length_km", "width_km",
                            "area_km2", "ztor_km", "along_fraction",
                            "down_fraction",
                        )
                    },
                    "scaling": scaling,
                    "builder_origins": record.get("builder_origins"),
                }
                key = json.dumps(item, sort_keys=True, allow_nan=False)
                if key not in groups:
                    groups[key] = dict(item, evaluation_count=0)
                groups[key]["evaluation_count"] += 1
            summaries.extend(groups.values())
        return summaries

    def list_models(self) -> list[JsonDict]:
        """Return available input models."""
        models_dir = self.config.models_dir

        if not models_dir.exists():
            return []

        models = []

        for path in sorted(models_dir.iterdir()):
            if path.is_dir():
                models.append({
                    "model_id": path.name,
                    "path": str(path),
                })

        return models

    def list_layers(self, job_id: str) -> list[ResultLayer]:
        """Return available layers for a run."""
        run_dir = self._require_run_dir(job_id)
        manifest = self._read_manifest(run_dir)

        layers = self._layers_from_manifest(manifest)

        if layers:
            for layer in layers:
                confined_path(run_dir, layer.path)
            return layers

        layers = self._guess_layers(run_dir)

        if layers:
            return layers

        if self._impact_assets_path(job_id).exists():
            return [ResultLayer(
                name="damage",
                layer_type="geojson",
                path=None,
                title="Damage",
            )]

        return []

    def read_layer(self, job_id: str, layer_name: str) -> JsonDict:
        """Read or build one GeoJSON result layer."""
        run_dir = self._require_run_dir(job_id)

        for layer in self.list_layers(job_id):
            if layer.name != layer_name:
                continue

            if layer.path:
                return self._read_geojson(
                    confined_path(run_dir, layer.path),
                )

        if layer_name in ("damage", "impact", "assets"):
            return self._build_damage_layer(job_id)

        raise missing_artifact()

    def read_impact_assets_summary(self, job_id: str) -> list[AssetImpact]:
        """Read asset-level impact summary for the impact table."""
        assets = self._read_impact_assets(job_id)
        items = []

        for asset in assets:
            if not isinstance(asset, dict):
                continue

            asset_id = str(asset.get("id", ""))
            asset_name = asset.get("name")
    
            properties = self._damage_properties(asset_id, asset)
    
            items.append(AssetImpact(
                name=(
                    str(asset_name)
                    if asset_name is not None
                    else None
                ),
                asset_id=asset_id,
                damaged_buildings=properties.get("damage"),
                d4_d5=properties.get("damage_d4_d5"),
                pga=properties.get("pga"),
                intensity=None,
                raw=properties,
            ))

        items.sort(
            key=lambda item: self._as_float(item.d4_d5) or 0.0,
            reverse=True,
        )

        return items[:10]

    def read_error(self, job_id: str) -> str | None:
        """Read an optional error log from a verified run directory."""
        run_dir = self._require_run_dir(job_id)
        for relative in ("logs/error.log", "error.txt"):
            path = confined_path(run_dir, relative)
            if path.exists():
                if not path.is_file():
                    raise invalid_artifact()
                try:
                    return path.read_text(
                        encoding="utf-8", errors="replace",
                    )
                except FileNotFoundError as exc:
                    raise missing_artifact() from exc
                except OSError as exc:
                    raise invalid_artifact() from exc
        return None

    def _run_dir(self, job_id: str) -> Path:
        """Return a confined canonical run path."""
        parse_run_id(job_id)
        return confined_path(self.config.runs_dir, job_id)

    def _require_run_dir(self, job_id: str) -> Path:
        path = self._run_dir(job_id)
        if not path.is_dir():
            raise missing_artifact()
        return path

    def _read_manifest(self, run_dir: Path) -> JsonDict:
        manifest = self._read_json(
            confined_path(run_dir, "manifest.json"), default={},
        )
        if not isinstance(manifest, dict):
            raise invalid_artifact()
        return manifest

    def _artifact_path(self, job_id: str, name: str) -> Path:
        run_dir = self._require_run_dir(job_id)
        artifacts = self._read_manifest(run_dir).get("artifacts", {})
        if not isinstance(artifacts, dict):
            raise invalid_artifact()
        return confined_path(
            run_dir, artifacts.get(name, f"results/{name}.json"),
        )

    def _impact_assets_path(self, job_id: str) -> Path:
        return self._artifact_path(job_id, "impact_assets")

    def _impact_summary_path(self, job_id: str) -> Path:
        return self._artifact_path(job_id, "impact_summary")

    def _read_impact_assets(self, job_id: str) -> list[JsonDict]:
        return self._read_impact_assets_object(job_id)["assets"]

    def read_impact_summary(self, job_id: str) -> JsonDict:
        """Read the canonical aggregate summary, preserving damage levels."""
        summary = self._read_json(self._impact_summary_path(job_id))
        if not isinstance(summary, dict):
            raise invalid_artifact()
        scale = summary.get("damage_scale")
        counts = summary.get("expected_counts")
        assets = summary.get("asset_count")
        units = summary.get("total_units")

        def nonnegative(value: Any) -> bool:
            return (
                isinstance(value, (int, float))
                and not isinstance(value, bool)
                and (not isinstance(value, float) or math.isfinite(value))
                and value >= 0
            )

        if (
            not isinstance(scale, dict)
            or not isinstance(counts, dict)
            or type(assets) is not int or assets < 0
            or not nonnegative(units)
        ):
            raise invalid_artifact()
        levels = scale.get("levels")
        if (
            not isinstance(levels, list) or not levels
            or any(not isinstance(level, str) or not level
                   for level in levels)
            or len(set(levels)) != len(levels)
            or set(levels) != set(counts)
            or any(not nonnegative(value) for value in counts.values())
            or scale.get("expected_counts_convention") != "state"
            or scale.get("no_damage_key") not in levels
        ):
            raise invalid_artifact()
        return summary

    def read_model_provenance(
        self, job_id: str, *, job: JsonDict | None = None,
    ) -> JsonDict:
        """Expose recorded bundle identity; never infer a legacy revision."""
        manifest = {}
        request = {}
        if self.has_run_directory(job_id):
            directory = self._run_dir(job_id)
            manifest = self._read_metadata(directory, "manifest.json")
            request = self._read_metadata(directory, "request.json")
        if job is not None:
            request = self._first_dict(job, ["params"])
        revision = request.get("_model_revision",
                               manifest.get("model_revision"))
        if revision is None:
            return {"revision": None, "geometry_source": "legacy_model"}
        if not isinstance(revision, dict):
            raise invalid_artifact()
        digest = revision.get("fingerprint")
        geometry = revision.get("geometry_sha256")
        if (
            revision.get("algorithm") != "sha256-bundle-v1"
            or not isinstance(digest, str)
            or not re.fullmatch(r"[a-f0-9]{64}", digest)
            or (geometry is not None and (
                not isinstance(geometry, str)
                or not re.fullmatch(r"[a-f0-9]{64}", geometry)
            ))
        ):
            raise invalid_artifact()
        return {
            "revision": {key: revision.get(key) for key in (
                "model_id", "algorithm", "fingerprint", "scope",
                "file_count", "size_bytes", "geometry_sha256",
            )},
            "geometry_source": (
                "run_snapshot" if revision.get("geometry_sha256")
                else "asset_points"
            ),
        }

    def _model_geometry_path(self, job_id: str) -> Path | None:
        """Return the geometry file associated with a run model."""
        provenance = self.read_model_provenance(job_id)
        revision = provenance["revision"]
        if revision is not None:
            expected = revision.get("geometry_sha256")
            if expected is None:
                return None
            path = confined_path(
                self._require_run_dir(job_id), "model_geometry.geojson",
            )
            try:
                if not path.is_file() or file_sha256(path) != expected:
                    raise invalid_artifact()
            except OSError as exc:
                raise invalid_artifact() from exc
            return path

        run = self.read_run(job_id)

        if not run.model_id:
            return None

        model_id = run.model_id
        if (
            not isinstance(model_id, str)
            or Path(model_id).name != model_id
            or model_id in (".", "..")
        ):
            raise invalid_artifact()
        return confined_path(
            self.config.models_dir, f"{model_id}/geometry.geojson",
        )

    def _read_model_geometry(self, job_id: str) -> JsonDict:
        """Read the geometry GeoJSON associated with a run."""
        path = self._model_geometry_path(job_id)

        if path is None:
            return {
                "type": "FeatureCollection",
                "features": [],
            }

        if not path.exists():
            return {"type": "FeatureCollection", "features": []}
        return self._read_geojson(path)

    def read_impact_assets_object(self, job_id: str) -> JsonDict:
        """Read the canonical impact-assets JSON object."""
        return self._read_impact_assets_object(job_id)

    def _read_impact_assets_object(self, job_id: str) -> JsonDict:
        """Read a canonical or historical impact-assets object."""
        impact = self._read_json(self._impact_assets_path(job_id))
        if isinstance(impact, list):
            impact = {"assets": impact}
        if not isinstance(impact, dict):
            raise invalid_artifact()
        assets = impact.get("assets")
        if not isinstance(assets, list):
            raise invalid_artifact()
        for asset in assets:
            if not isinstance(asset, dict):
                raise invalid_artifact()
            for key in ("damage", "ground_motion", "reference_location"):
                if asset.get(key) is not None and not isinstance(
                    asset[key], dict,
                ):
                    raise invalid_artifact()
            damage = asset.get("damage") or {}
            for key in ("expected_counts", "probabilities"):
                if damage.get(key) is not None and not isinstance(
                    damage[key], dict,
                ):
                    raise invalid_artifact()
            pga = (asset.get("ground_motion") or {}).get("PGA")
            if pga is not None and not isinstance(pga, (dict, int, float)):
                raise invalid_artifact()
        return impact

    def _build_damage_layer(self, job_id: str) -> JsonDict:
        """Build the damage GeoJSON layer for one run."""
        impact_assets = self._read_impact_assets_object(job_id)
        geometry = self._read_model_geometry(job_id)

        try:
            return build_impact_geojson(
                impact_assets,
                geometry,
                missing_geometry="skip",
            )

        except ValueError as error:
            LOGGER.warning(
                "Unable to build polygon damage layer for %s: %s. "
                "Falling back to point damage layer.",
                job_id,
                error,
            )

        return self._build_point_damage_layer(job_id)

    def _build_point_damage_layer(self, job_id: str) -> JsonDict:
        """Build a point GeoJSON damage layer from asset impacts."""
        features = []

        for asset in self._read_impact_assets(job_id):
            asset_id = asset.get("id")
            location = asset.get("reference_location") or {}

            lon = self._as_float(location.get("longitude"))
            lat = self._as_float(location.get("latitude"))

            if asset_id is None or lon is None or lat is None:
                continue

            features.append({
                "type": "Feature",
                "geometry": {
                    "type": "Point",
                    "coordinates": [lon, lat],
                },
                "properties": self._damage_properties(
                    str(asset_id),
                    asset,
                ),
            })

        return {
            "type": "FeatureCollection",
            "features": features,
        }

    def _damage_properties(
        self,
        asset_id: str,
        impact: JsonDict,
    ) -> JsonDict:
        """Return flattened damage properties for one asset."""
        damage = impact.get("damage") or {}
        expected = damage.get("expected_counts") or {}
        probabilities = damage.get("probabilities") or {}
        ground_motion = impact.get("ground_motion") or {}
        pga = ground_motion.get("PGA") or {}
        if isinstance(pga, (int, float)):
            pga = {"median": pga}
        location = impact.get("reference_location") or {}

        d0 = self._as_number(expected.get("D0")) or 0
        d1 = self._as_number(expected.get("D1")) or 0
        d2 = self._as_number(expected.get("D2")) or 0
        d3 = self._as_number(expected.get("D3")) or 0
        d4 = self._as_number(expected.get("D4")) or 0
        d5 = self._as_number(expected.get("D5")) or 0
        pga_median = self._as_float(pga.get("median"))
        pga_provider = pga.get("provider_id")
        severe = d4 + d5
        damage_total = severe

        return {
            "id": asset_id,
            "asset_id": asset_id,
            "name": impact.get("name"),
            "n_units": self._as_number(impact.get("n_units")),
            "longitude": self._as_float(location.get("longitude")),
            "latitude": self._as_float(location.get("latitude")),
            "pga": pga_median,
            "PGA": pga_median,
            "damage": damage_total,
            "damage_d4_d5": severe,
            "D0": d0,
            "D1": d1,
            "D2": d2,
            "D3": d3,
            "D4": d4,
            "D5": d5,
            "prob_D0": self._as_float(probabilities.get("D0")),
            "prob_D1": self._as_float(probabilities.get("D1")),
            "prob_D2": self._as_float(probabilities.get("D2")),
            "prob_D3": self._as_float(probabilities.get("D3")),
            "prob_D4": self._as_float(probabilities.get("D4")),
            "prob_D5": self._as_float(probabilities.get("D5")),
            "ground_motion_provider": (
                str(pga_provider) if pga_provider is not None else None
            ),
        }

    @staticmethod
    def _extract_event_data(
        request: JsonDict,
        manifest: JsonDict,
    ) -> JsonDict:
        """Extract event information from request or manifest."""
        scenario = ScenarioRepository._first_dict(request, ["scenario"])
        event = ScenarioRepository._first_dict(scenario, ["event"])

        if event:
            return event

        return ScenarioRepository._first_dict(
            manifest,
            ["event", "earthquake", "source"],
        )

    @staticmethod
    def _extract_depth_km(
        event_data: JsonDict,
        hypocentre: JsonDict,
    ) -> float | None:
        """Extract hypocentral depth in kilometres."""
        depth = ScenarioRepository._first_value(
            event_data,
            ["depth_km", "depth", "depth_in_km"],
        )

        if depth is not None:
            return ScenarioRepository._as_float(depth)

        elevation = ScenarioRepository._first_value(
            hypocentre,
            ["elevation", "elev", "z"],
        )
        elevation = ScenarioRepository._as_float(elevation)

        if elevation is None:
            return None

        return -elevation / 1000.0

    @staticmethod
    def _layers_from_manifest(manifest: JsonDict) -> list[ResultLayer]:
        """Extract declared GeoJSON layers from manifest artifacts."""
        artifacts = manifest.get("artifacts", {})

        if not isinstance(artifacts, dict):
            raise invalid_artifact()

        layers_data = artifacts.get("layers", [])

        if not isinstance(layers_data, list):
            raise invalid_artifact()

        layers = []

        for item in layers_data:
            if not isinstance(item, dict):
                raise invalid_artifact()

            name = item.get("name")
            path = item.get("path")

            if not isinstance(name, str) or not name:
                raise invalid_artifact()
            if not isinstance(path, str) or not path:
                raise invalid_artifact()

            layers.append(ResultLayer(
                name=str(name),
                layer_type=str(item.get("type", "geojson")),
                path=str(path),
                title=item.get("title"),
            ))

        return layers

    @staticmethod
    def _guess_layers(run_dir: Path) -> list[ResultLayer]:
        """Guess available layers if no manifest declaration exists."""
        layers = []
        candidate_dirs = [
            confined_path(run_dir, "results/layers"),
            confined_path(run_dir, "layers"),
            run_dir,
        ]

        for directory in candidate_dirs:
            if not directory.exists():
                continue
            if not directory.is_dir():
                raise invalid_artifact()

            for path in sorted(directory.glob("*.geojson")):
                confined_path(run_dir, str(path.relative_to(run_dir)))
                if not path.is_file():
                    raise invalid_artifact()
                layers.append(ResultLayer(
                    name=path.stem,
                    layer_type="geojson",
                    path=str(path.relative_to(run_dir)),
                    title=path.stem.replace("_", " ").title(),
                ))

        return layers

    @staticmethod
    def _read_geojson(path: Path) -> JsonDict:
        value = ScenarioRepository._read_json(path)
        if (
            not isinstance(value, dict)
            or value.get("type") != "FeatureCollection"
            or not isinstance(value.get("features"), list)
            or any(not isinstance(item, dict)
                   or item.get("type") != "Feature"
                   for item in value["features"])
        ):
            raise invalid_artifact()
        return value

    @staticmethod
    def _read_json(path: Path, default: Any = None) -> Any:
        """Read JSON; an explicit default permits an absent file."""
        try:
            if not path.exists():
                if default is not None:
                    return default
                raise missing_artifact()
            if not path.is_file():
                raise invalid_artifact()
            with path.open("r", encoding="utf-8") as file:
                return json.load(
                    file,
                    parse_constant=ScenarioRepository._reject_constant,
                    parse_float=ScenarioRepository._finite_float,
                )
        except ArtifactError:
            raise
        except FileNotFoundError as exc:
            if default is not None:
                return default
            raise missing_artifact() from exc
        except (OSError, ValueError) as exc:
            raise invalid_artifact() from exc

    @staticmethod
    def _reject_constant(value: str) -> None:
        raise invalid_artifact()

    @staticmethod
    def _finite_float(value: str) -> float:
        number = float(value)
        if not math.isfinite(number):
            raise invalid_artifact()
        return number

    @staticmethod
    def _has_non_empty_file(path: Path) -> bool:
        """Return true if a regular file exists and contains data."""
        return path.is_file() and path.stat().st_size > 0

    @staticmethod
    def _first_value(
        data: JsonDict,
        keys: list[str],
        default: Any = None,
    ) -> Any:
        """Return the first available value from a dictionary."""
        if not isinstance(data, dict):
            return default

        for key in keys:
            if key in data and data[key] is not None:
                return data[key]

        return default

    @staticmethod
    def _first_dict(data: JsonDict, keys: list[str]) -> JsonDict:
        """Return the first dictionary value from a dictionary."""
        value = ScenarioRepository._first_value(data, keys, default={})

        if isinstance(value, dict):
            return value

        return {}

    @staticmethod
    def _as_float(value: Any) -> float | None:
        """Convert a value to float when possible."""
        if value is None or value == "":
            return None

        try:
            number = float(value)
        except (TypeError, ValueError, OverflowError):
            return None
        return number if math.isfinite(number) else None

    @staticmethod
    def _as_number(value: Any) -> float | int | None:
        """Convert a value to int or float when possible."""
        if value is None or value == "":
            return None

        try:
            number = float(value)
        except (TypeError, ValueError, OverflowError):
            return None

        if not math.isfinite(number):
            return None

        if number.is_integer():
            return int(number)

        return number
