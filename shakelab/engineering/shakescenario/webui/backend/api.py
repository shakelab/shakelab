"""Flask API routes for the ShakeScenario WebUI."""

from __future__ import annotations

import json
import ipaddress
from pathlib import Path
from tempfile import TemporaryDirectory
from urllib.parse import urlsplit

from flask import Blueprint, current_app, jsonify, request, Response
from flask import send_file
from werkzeug.exceptions import RequestEntityTooLarge

from shakelab.engineering.shakescenario.protocol import RemoteError
from shakelab.engineering.shakescenario import model_admin
from shakelab.engineering.shakescenario.product_upload import (
    CHUNK_SIZE, MAX_ATTACHMENT_BYTES,
)

from .client import Client
from .config import WebUIConfig
from .errors import ArtifactError, missing_artifact
from . import ground_motion
from .exports import impact_assets_csv
from .models import parse_run_id
from .repository import ScenarioRepository
from .submission import SubmissionError, scenario_arguments


def create_api_blueprint(config: WebUIConfig) -> Blueprint:
    """Create and configure the WebUI API blueprint."""
    api = Blueprint("api", __name__, url_prefix="/api/v1")
    repository = ScenarioRepository(config)
    client = Client(config)

    @api.errorhandler(ArtifactError)
    def artifact_error(exc):
        """Return a structured response without local path disclosure."""
        return jsonify({
            "error": exc.code, "message": str(exc),
        }), exc.status

    @api.errorhandler(RequestEntityTooLarge)
    def request_too_large(exc):
        return jsonify({
            "error": "request_too_large",
            "message": "Scenario request exceeds the HTTP size limit.",
        }), 413

    @api.before_request
    def validate_run_identifier():
        job_id = (request.view_args or {}).get("job_id")
        if job_id is not None:
            try:
                parse_run_id(job_id)
            except ValueError as exc:
                return jsonify({
                    "error": "invalid_run", "message": str(exc),
                }), 400
        return None

    # ------------------------------------------------------------------
    # Backend and server status
    # ------------------------------------------------------------------

    @api.get("/status")
    def status():
        """Return WebUI backend status."""
        return jsonify({
            "status": "online",
            "home": str(config.home),
            "runs_dir": str(config.runs_dir),
            "models_dir": str(config.models_dir),
            "database": str(config.database_path),
            "runs_dir_exists": config.runs_dir.exists(),
            "models_dir_exists": config.models_dir.exists(),
        })

    @api.get("/server")
    def server():
        """Return ShakeScenario server status."""
        server_info = {
            "host": config.server_host,
            "port": config.server_port,
            "timeout": config.server_timeout,
        }

        try:
            capabilities = client.ping()
            if (
                capabilities.get("name") != "shakescenario-server"
                or capabilities.get("api_version") != 1
                or capabilities.get("protocol") != "json-tcp-length-prefixed"
            ):
                raise ValueError("Unexpected ShakeScenario ping response.")

            return jsonify({
                "status": "online",
                "server": server_info,
                "capabilities": capabilities,
            })

        except Exception:
            current_app.logger.warning(
                "Calculation service unavailable", exc_info=True,
            )
            return jsonify({
                "status": "offline",
                "server": server_info,
                "error": "Calculation service is unavailable.",
            }), 503

    @api.get("/models")
    def models():
        """Return registered ShakeScenario models."""
        try:
            return jsonify(client.list_models())

        except Exception as exc:
            return jsonify({
                "error": "server_unavailable",
                "message": str(exc),
            }), 503

    def admin_transport_safe() -> bool:
        if request.is_secure:
            return True
        # Plain HTTP is permitted only for local development. A deployed
        # reverse proxy must expose HTTPS and set the trusted WSGI scheme.
        try:
            peer = ipaddress.ip_address(request.remote_addr or "")
            host = urlsplit("//" + request.host).hostname
            return peer.is_loopback and host in (
                "localhost", "127.0.0.1", "::1",
            )
        except ValueError:
            return False

    def admin_error(exc):
        if isinstance(exc, RemoteError):
            if exc.code == "ADMIN_FORBIDDEN":
                return jsonify({"error": "admin_forbidden",
                                "message": exc.message}), 403
            if exc.code == "MODEL_INVALID":
                return jsonify({"error": "model_invalid",
                                "message": exc.message}), 422
        current_app.logger.warning("Model administration outcome unconfirmed.")
        return jsonify({
            "error": "admin_unconfirmed",
            "message": "Operation could not be confirmed. "
                       "Refresh the model catalog before retrying.",
        }), 503

    def admin_token():
        token = request.headers.get("X-ShakeScenario-Admin")
        if not admin_transport_safe() or not model_admin.authorized(token):
            return None
        return token

    @api.get("/model-catalog")
    def model_catalog():
        try:
            data = client.model_catalog()
            data["administration_enabled"] = bool(
                data.get("administration_enabled")
                and model_admin.administration_enabled()
                and admin_transport_safe()
            )
            return jsonify(data)
        except Exception:
            return jsonify({
                "error": "server_unavailable",
                "message": "Model catalog unavailable.",
            }), 503

    @api.post("/models/import")
    def import_model():
        token = admin_token()
        if token is None:
            return jsonify({"error": "admin_forbidden",
                            "message": "Administration not authorized."}), 403
        if (request.mimetype != "multipart/form-data"
                or set(request.form) != {"model_id"}
                or len(request.form.getlist("model_id")) != 1
                or set(request.files) != {"model_zip"}
                or len(request.files.getlist("model_zip")) != 1):
            return jsonify({"error": "invalid_request",
                            "message": "Supply model ID and one ZIP."}), 400
        model_id = request.form["model_id"]
        upload = request.files["model_zip"]
        try:
            model_admin.archive_marker(Path("."), model_id)
        except ValueError:
            return jsonify({"error": "invalid_request",
                            "message": "Invalid model ID."}), 400
        if not (upload.filename or "").lower().endswith(".zip"):
            return jsonify({"error": "invalid_request",
                            "message": "Expected a model ZIP."}), 400
        try:
            with TemporaryDirectory(prefix="shakewebui_model_") as folder:
                path = Path(folder) / "model.zip"
                size = 0
                with path.open("wb") as stream:
                    while True:
                        block = upload.stream.read(CHUNK_SIZE)
                        if not block:
                            break
                        size += len(block)
                        if size > MAX_ATTACHMENT_BYTES:
                            raise RequestEntityTooLarge()
                        stream.write(block)
                if not size:
                    return jsonify({"error": "invalid_request",
                                    "message": "Empty model ZIP."}), 400
                result = client.import_model(model_id, path, token)
                return jsonify(result), 201
        except RequestEntityTooLarge:
            raise
        except Exception as exc:
            return admin_error(exc)

    @api.post("/models/<model_id>/archive")
    @api.post("/models/<model_id>/restore")
    def change_model_availability(model_id: str):
        token = admin_token()
        if token is None:
            return jsonify({"error": "admin_forbidden",
                            "message": "Administration not authorized."}), 403
        archived = request.path.endswith("/archive")
        try:
            return jsonify(client.archive_model(
                model_id, token, archived=archived,
            ))
        except Exception as exc:
            return admin_error(exc)

    @api.get("/models/<model_id>")
    def inspect_model(model_id: str):
        """Inspect a model without changing its configuration."""
        try:
            return jsonify(client.inspect_model(model_id))
        except RemoteError as exc:
            if exc.code == "MODEL_INVALID":
                return jsonify({
                    "error": "model_invalid", "message": exc.message,
                }), 422
            return jsonify({
                "error": "model_inspection_failed",
                "message": "Model inspection unavailable.",
            }), 502
        except (OSError, EOFError):
            return jsonify({
                "error": "server_unavailable",
                "message": "Calculation service unavailable.",
            }), 503
        except Exception:
            current_app.logger.exception("Model inspection failed.")
            return jsonify({
                "error": "model_inspection_failed",
                "message": "Model inspection unavailable.",
            }), 502

    # ------------------------------------------------------------------
    # Scenario submission
    # ------------------------------------------------------------------

    @api.post("/scenarios")
    def create_scenario():
        """Submit a new scenario to the ShakeScenario server."""
        try:
            with scenario_arguments(request) as values:
                return jsonify(client.submit(**values)), 202
        except SubmissionError as exc:
            return jsonify({
                "error": "invalid_request",
                "message": str(exc),
                "fields": exc.fields,
                "missing": exc.missing,
            }), 400

        except RequestEntityTooLarge:
            raise
        except RemoteError as exc:
            current_app.logger.warning("Scenario rejected: %s", exc)
            if exc.code in {
                "INVALID_SCENARIO", "MODEL_INVALID",
                "SOURCE_VALIDATION_FAILED", "INVALID_GROUND_MOTION",
            }:
                return jsonify({
                    "error": exc.code.lower(),
                    "message": exc.message,
                }), 422
            return jsonify({
                "error": "submission_failed",
                "message": str(exc),
            }), 502
        except (OSError, EOFError):
            current_app.logger.exception("Submission connection failed")
            return jsonify({
                "error": "server_unavailable",
                "message": "Submission could not be confirmed. "
                           "Check the archive before retrying.",
            }), 503
        except Exception:
            current_app.logger.exception("Scenario submission failed")
            return jsonify({
                "error": "submission_failed",
                "message": "Submission could not be confirmed. "
                           "Check the archive before retrying.",
            }), 502

    # ------------------------------------------------------------------
    # Scenario archive
    # ------------------------------------------------------------------

    @api.get("/runs")
    def runs():
        """Return available scenario runs."""
        try:
            jobs = client.list_jobs()
        except Exception:
            current_app.logger.warning(
                "Unable to retrieve job registry; using filesystem archive.",
                exc_info=True,
            )
            jobs = None

        return jsonify({
            "runs": [run.to_dict() for run in repository.list_runs(jobs)],
            "registry_available": jobs is not None,
        })

    @api.get("/runs/<job_id>")
    def run_detail(job_id: str):
        """Return details with the current server state when available."""
        try:
            numeric_id = parse_run_id(job_id)
        except ValueError as exc:
            return jsonify({
                "error": "invalid_run", "message": str(exc),
            }), 400

        job = None
        registry_available = False
        try:
            job = client.get_job(numeric_id)
            registry_available = True
        except RemoteError as exc:
            if exc.code == "JOB_NOT_FOUND":
                registry_available = True
            else:
                current_app.logger.warning(
                    "Unable to retrieve job %s", job_id, exc_info=True,
                )
        except Exception:
            current_app.logger.warning(
                "Unable to retrieve job %s", job_id, exc_info=True,
            )

        if job is None and not repository.has_run_directory(job_id):
            if registry_available:
                return jsonify({
                    "error": "not_found",
                    "message": f"Scenario run not found: {job_id}",
                }), 404
            return jsonify({
                "error": "server_unavailable",
                "message": "Run existence could not be verified.",
            }), 503

        run = repository.read_run(
            job_id, job=job, server_available=registry_available,
        )
        detail = run.to_dict()
        detail["model_provenance"] = repository.read_model_provenance(
            job_id, job=job,
        )
        if run.status == "completed" and run.has_run_directory:
            try:
                summary = repository.read_source_summary(job_id)
                if summary is not None:
                    detail["resolved_sources"] = summary
            except ArtifactError:
                current_app.logger.warning(
                    "Unable to read source trace for %s", job_id,
                    exc_info=True,
                )
                detail["source_trace_error"] = "Source trace unavailable."
        return jsonify(detail)

    @api.delete("/runs/<job_id>")
    def delete_run(job_id: str):
        """Delete a terminal job via the authoritative TCP service."""
        try:
            numeric_id = parse_run_id(job_id)
        except ValueError as exc:
            return jsonify({
                "error": "invalid_run",
                "message": str(exc),
            }), 400

        try:
            result = client.delete_job(numeric_id)
        except RemoteError as exc:
            if exc.code == "JOB_NOT_FOUND":
                return jsonify({
                    "error": "not_found",
                    "message": f"Scenario job not found: {job_id}",
                }), 404
            if exc.code == "JOB_ACTIVE":
                return jsonify({
                    "error": "job_active",
                    "message": "An active scenario cannot be deleted.",
                }), 409

            current_app.logger.exception("Deletion failed for %s", job_id)
            return jsonify({
                "error": "deletion_failed",
                "message": "Server could not complete the deletion. "
                           "Refresh the archive before retrying.",
            }), 502
        except (OSError, EOFError):
            current_app.logger.exception(
                "Deletion connection failed for %s", job_id
            )
            return jsonify({
                "error": "server_unavailable",
                "message": "Deletion could not be confirmed. "
                           "Refresh the archive before retrying.",
            }), 503
        except Exception:
            current_app.logger.exception("Deletion failed for %s", job_id)
            return jsonify({
                "error": "deletion_failed",
                "message": "Deletion could not be confirmed. "
                           "Refresh the archive before retrying.",
            }), 502

        if (
            result.get("job_id") != numeric_id
            or result.get("deleted") is not True
            or result.get("purge") is not True
            or not isinstance(result.get("purged"), bool)
        ):
            return jsonify({
                "error": "deletion_failed",
                "message": "Unexpected deletion response. "
                           "Refresh the archive before retrying.",
            }), 502

        return jsonify({
            "job_id": job_id,
            "deleted": True,
            "purged": result["purged"],
        })

    @api.get("/runs/<job_id>/error")
    def run_error(job_id: str):
        """Return error text for a failed run, if available."""
        error_text = repository.read_error(job_id)

        return jsonify({
            "job_id": job_id,
            "error": error_text,
        })

    # ------------------------------------------------------------------
    # Layers and impact data
    # ------------------------------------------------------------------

    @api.get("/runs/<job_id>/layers")
    def run_layers(job_id: str):
        """Return available layers for one run."""
        layers = [
            layer.to_dict()
            for layer in repository.list_layers(job_id)
        ]

        return jsonify({
            "layers": layers,
        })

    @api.get("/runs/<job_id>/layer/<layer_name>")
    def run_layer(job_id: str, layer_name: str):
        """Return one GeoJSON layer for one run."""
        return jsonify(repository.read_layer(job_id, layer_name))

    @api.get("/runs/<job_id>/impact-assets")
    def run_impact_assets(job_id: str):
        """Return all impact assets and their declared scale."""
        return jsonify(repository.read_impact_assets_summary(job_id))

    @api.get("/runs/<job_id>/impact-summary")
    def run_impact_summary(job_id: str):
        """Return the canonical aggregate impact summary."""
        return jsonify(repository.read_impact_summary(job_id))

    # ------------------------------------------------------------------
    # Scientific ground-motion products (archive-only, no recalculation)
    # ------------------------------------------------------------------

    @api.get("/runs/<job_id>/ground_motion")
    def run_ground_motion(job_id: str):
        return jsonify(ground_motion.read_catalog(repository, job_id))

    @api.get("/runs/<job_id>/ground_motion/<product_id>")
    def run_ground_motion_product(job_id: str, product_id: str):
        return jsonify(ground_motion.product_entry(
            repository, job_id, product_id,
        ))

    @api.get("/runs/<job_id>/ground_motion/<product_id>/data")
    def run_ground_motion_data(job_id: str, product_id: str):
        return jsonify(ground_motion.read_data(
            repository, job_id, product_id,
            request.args.get("imt"), request.args.get("quantity"),
        ))

    @api.get("/runs/<job_id>/ground_motion/<product_id>/geojson")
    def run_ground_motion_geojson(job_id: str, product_id: str):
        data = ground_motion.read_data(
            repository, job_id, product_id,
            request.args.get("imt"), request.args.get("quantity"),
        )
        return Response(
            json.dumps(ground_motion.point_geojson(data), allow_nan=False),
            mimetype="application/geo+json",
            headers={"Content-Disposition": (
                f"attachment; filename={job_id}_{product_id}.geojson"
            )},
        )

    @api.get("/runs/<job_id>/ground_motion/<product_id>/download")
    def download_ground_motion(job_id: str, product_id: str):
        entry = ground_motion.product_entry(repository, job_id, product_id)
        path = ground_motion.product_path(repository, job_id, entry)
        try:
            return send_file(
                path, mimetype="application/octet-stream",
                as_attachment=True,
                download_name=f"{job_id}_{product_id}.npz",
            )
        except FileNotFoundError as exc:
            raise missing_artifact() from exc

    # ------------------------------------------------------------------
    # Downloads
    # ------------------------------------------------------------------

    @api.get("/runs/<job_id>/download/csv")
    def download_run_csv(job_id: str):
        """Export every impact asset, not only the top-ten table."""
        data = repository.read_impact_assets_object(job_id)
        return Response(
            impact_assets_csv(data),
            content_type="text/csv; charset=utf-8",
            headers={
                "Content-Disposition": (
                    f"attachment; filename={job_id}_impact_assets.csv"
                )
            },
        )

    @api.get("/runs/<job_id>/download/json")
    def download_run_json(job_id: str):
        """Download canonical impact assets JSON for one run."""
        data = repository.read_impact_assets_object(job_id)

        return Response(
            json.dumps(data, indent=2, ensure_ascii=False),
            mimetype="application/json",
            headers={
                "Content-Disposition": (
                    f"attachment; filename={job_id}_impact_assets.json"
                )
            },
        )

    @api.get("/runs/<job_id>/download/geojson")
    def download_run_geojson(job_id: str):
        """Download generated GeoJSON damage layer for one run."""
        data = repository.read_layer(job_id, "damage")

        return Response(
            json.dumps(data, indent=2, ensure_ascii=False),
            mimetype="application/geo+json",
            headers={
                "Content-Disposition": (
                    f"attachment; filename={job_id}_damage.geojson"
                )
            },
        )

    return api