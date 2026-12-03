# shakeserver.py
# -*- coding: utf-8 -*-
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
ShakeLab - ShakeScenario service (TCP server).

This module provides a small TCP server that exposes a job-based API for
running rapid damage/impact scenarios.

Protocol
--------
- Length-prefixed JSON messages over TCP.
- Each request/response is a JSON object with:
  - v: int (API version)
  - op: str (operation)
  - req_id: str (client request id)
  - payload: dict (operation parameters)

Persistence
-----------
Jobs are persisted in a sqlite3 database. Job artifacts are stored on the
filesystem in a per-job directory under the configured workdir.

Notes
-----
- This is intentionally "simple layout" (flat files) to fit inside
  shakelab.engineering, while keeping the service self-contained.
- Scientific ground-motion configuration is part of the selected
  ScenarioModel. The server only binds it to the submitted event.

"""

from __future__ import annotations

import shutil
import os
import tempfile
import argparse
import json
import logging
import socket
import threading
import signal
import traceback
import ipaddress
import zipfile

from concurrent.futures import ThreadPoolExecutor
from dataclasses import asdict
from pathlib import Path
from typing import Any

from shakelab.engineering.shakescenario.database import JobDatabase
from shakelab.engineering.shakescenario.models import (
    JobStatus,
    ServerConfig,
    ServerInfo,
    ScenarioModel,
    describe_model,
    load_model,
    load_server_config,
    list_models,
)
from shakelab.engineering.shakescenario import model_admin
from shakelab.engineering.shakescenario.ground_motion_products import (
    generate_products, normalize_products, product_limits,
)
from shakelab.engineering.shakescenario.model_revision import (
    read_model_revision,
    verify_model_revision,
    snapshot_model_geometry,
)
from shakelab.engineering.shakescenario.product_upload import (
    Attachment,
    materialize_product,
    receive_attachment,
    select_provider,
    validate_product,
)
from shakelab.engineering.shakescenario.protocol import (
    ProtocolError,
    recv_message,
    send_message,
)


LOGGER = logging.getLogger(__name__)

SERVER_DEFAULT_HOST = "127.0.0.1"
SERVER_DEFAULT_PORT = 6000
SERVER_DEFAULT_DB = "shakescenario.db"
SERVER_DEFAULT_WORKDIR = "./runs"
SERVER_DEFAULT_WORKERS = 2

JOB_MANIFEST = "manifest.json"
JOB_REQUEST = "request.json"
JOB_RESULTS_DIR = "results"
JOB_LOGS_DIR = "logs"
IMPACT_ASSETS = "impact_assets.json"
IMPACT_SUMMARY = "impact_summary.json"
SOURCE_TRACE = "source_trace.json"
JOB_ERROR_LOG = "error.log"
MODEL_GEOMETRY = "model_geometry.geojson"


class _JobOperationError(ValueError):
    """A rejected job operation with a machine-readable error code."""

    def __init__(self, code: str, message: str) -> None:
        self.code = code
        super().__init__(message)


def _safe_json(obj: Any) -> Any:
    """
    Return an object suitable for JSON serialization.

    This is a defensive helper to avoid crashes when writing "result" fields.
    """
    try:
        json.dumps(obj)
        return obj
    except TypeError:
        return str(obj)


def _deep_merge(
    base: dict[str, Any],
    override: dict[str, Any],
) -> dict[str, Any]:
    out = dict(base)
    for k, v in override.items():
        if (
            k in out
            and isinstance(out[k], dict)
            and isinstance(v, dict)
        ):
            out[k] = _deep_merge(out[k], v)
        else:
            out[k] = v
    return out


def _server_defaults_payload(cfg) -> dict[str, Any]:
    """Build the default submit payload from server configuration."""
    return {
        "models": {"model_id": cfg.defaults.model_id},
        "impact_config": dict(cfg.defaults.impact_config),
    }



def _build_scenario_event(event_data: dict[str, Any]):
    """Convert the submitted event into a ground-motion ScenarioEvent."""
    from shakelab.groundmotion.providers import ScenarioEvent
    from shakelab.libutils.geodeticN.primitives import WgsPoint

    ev = event_data
    hypoc = ev.get("hypocentre", {})
    if not isinstance(hypoc, dict):
        raise ValueError(
            "scenario.event.hypocentre must be an object."
        )
    
    event_id = ev.get("event_id")
    if event_id is not None:
        if not isinstance(event_id, str):
            raise ValueError(
                "scenario.event.event_id must be a string "
                "or omitted."
            )
        event_id = event_id.strip()
        if not event_id:
            raise ValueError(
                "scenario.event.event_id must not be empty."
            )
    
    origin_time = ev.get("origin_time")
    if "mechanism" in ev:
        raise ValueError(
            "Use scenario.event.source_parameters instead of mechanism."
        )
    source_parameters = ev.get("source_parameters")
    if source_parameters is not None and not isinstance(source_parameters, dict):
        raise ValueError(
            "scenario.event.source_parameters must be an object or null."
        )
    
    event = ScenarioEvent(
        hypocentre=WgsPoint(
            longitude=float(hypoc["longitude"]),
            latitude=float(hypoc["latitude"]),
            elevation=float(hypoc.get("elevation", -10000.0)),
        ),
        magnitude=float(ev["magnitude"]),
        event_id=event_id,
        origin_time=origin_time,
        source_parameters=source_parameters,
        source_geometry=ev.get("source_geometry"),
    )
    return event


def _submission_event(event_data: dict[str, Any]) -> Any:
    """Convert event validation failures into confirmed rejections."""
    try:
        return _build_scenario_event(event_data)
    except (ValueError, TypeError, KeyError, OverflowError) as exc:
        raise _JobOperationError(
            "INVALID_SCENARIO", str(exc),
        ) from exc


def _validate_model_source(model: ScenarioModel, event: Any) -> None:
    """Preflight each distinct assigned GMPE source/distance context.

    Resolve actual exposure assignments, not the union of nominal
    provider requirements. Check a representative site for each unique
    provider and override mapping without computing an IMT or impact.
    """
    from shakelab.groundmotion.providers import GroundMotionProvider
    from shakelab.libutils.geodeticN.primitives import WgsPoint

    providers = {}
    checked = set()
    for asset in model.exposure.assets:
        asset_id = str(asset.id)
        try:
            config, assigned, _ = model.ground_motion.resolve_config(
                asset_id,
            )
        except (KeyError, ValueError, TypeError) as exc:
            raise _JobOperationError(
                "MODEL_INVALID", "Ground-motion assignment unavailable "
                f"for asset {asset_id!r}.",
            ) from exc
        if config.provider != "gmpe":
            continue

        overrides = assigned.get("rupture_parameters")
        distances = assigned.get("distances")
        key = (config.id, json.dumps(
            [overrides, distances], sort_keys=True,
        ))
        if key in checked:
            continue
        if config.id not in providers:
            try:
                providers[config.id] = GroundMotionProvider.from_id(
                    "gmpe", config=config.config,
                )
            except (ValueError, TypeError, KeyError, OSError,
                    ImportError, OverflowError) as exc:
                raise _JobOperationError(
                    "MODEL_INVALID",
                    f"GMPE provider {config.id!r} cannot be initialized.",
                ) from exc
        try:
            location = asset.reference_location
            site = WgsPoint(
                longitude=float(location["longitude"]),
                latitude=float(location["latitude"]),
                elevation=float(location.get("elevation", 0.0) or 0.0),
            )
        except (ValueError, TypeError, KeyError, AttributeError,
                OverflowError) as exc:
            raise _JobOperationError(
                "MODEL_INVALID",
                f"Invalid reference location for asset {asset_id!r}.",
            ) from exc
        try:
            providers[config.id].validate_source_context(
                event, site, rupture_parameters=overrides,
                distances=distances,
            )
        except (ValueError, TypeError, KeyError, OverflowError) as exc:
            raise _JobOperationError(
                "SOURCE_VALIDATION_FAILED",
                f"Provider {config.id!r}, asset {asset_id!r}: {exc}",
            ) from exc
        checked.add(key)


class ShakeScenarioServer:
    """
    TCP server for ShakeScenario jobs.

    Parameters
    ----------
    host, port
        Bind address and port.
    db
        Job database wrapper (sqlite3).
    workdir
        Root directory for job artifacts.
    workers
        Number of scenario workers executing jobs in parallel.

    """

    api_version = 1
    server_name = "shakescenario-server"

    def __init__(
        self,
        host: str,
        port: int,
        db: JobDatabase,
        workdir: Path,
        config: ServerConfig,
        workers: int = 2,
    ) -> None:
        self._host = host
        self._port = port
        self._db = db
        self._config = config
        self._workdir = workdir
        self._workdir.mkdir(parents=True, exist_ok=True)

        self._sock: socket.socket | None = None
        self._stop = threading.Event()

        self._executor = ThreadPoolExecutor(max_workers=max(1, workers))
        self._submission_lock = threading.RLock()
        self._active_uploads = 0
        self._job_generation = 0

    def serve_forever(self) -> None:
        """Start accepting connections."""
        sock = socket.socket(socket.AF_INET, socket.SOCK_STREAM)
        sock.setsockopt(socket.SOL_SOCKET, socket.SO_REUSEADDR, 1)
        sock.bind((self._host, self._port))
        sock.listen(64)
        self._sock = sock

        try:
            while not self._stop.is_set():
                try:
                    conn, addr = sock.accept()
                except OSError:
                    # Socket closed during shutdown or transient accept error
                    if self._stop.is_set():
                        break
                    continue

                t = threading.Thread(
                    target=self._handle_connection,
                    args=(conn, addr),
                    daemon=True,
                )
                t.start()
        finally:
            try:
                sock.close()
            except OSError:
                pass
            self._executor.shutdown(wait=False, cancel_futures=True)

    def shutdown(self) -> None:
        """Request server shutdown."""
        self._stop.set()
        if self._sock is not None:
            try:
                self._sock.close()
            except OSError:
                pass

    def _handle_connection(self, conn: socket.socket, addr: Any) -> None:
        """Handle a single TCP client connection."""
        try:
            with conn:
                conn.settimeout(60.0)
                while True:
                    try:
                        req = recv_message(conn)
                    except EOFError:
                        return
                    except ProtocolError as exc:
                        self._send_error(
                            conn,
                            req_id=None,
                            code="BAD_PROTOCOL",
                            message=str(exc),
                        )
                        return

                    req_id = req.get("req_id")
                    op = req.get("op")
                    v = req.get("v")
                    payload = req.get("payload", {})

                    if v != self.api_version:
                        self._send_error(
                            conn,
                            req_id=req_id,
                            code="BAD_VERSION",
                            message=f"Unsupported API version: {v}",
                        )
                        continue

                    if not isinstance(op, str):
                        self._send_error(
                            conn,
                            req_id=req_id,
                            code="INVALID_REQUEST",
                            message="Missing or invalid 'op'.",
                        )
                        continue

                    try:
                        if op in {"models.import", "models.archive",
                                  "models.restore"}:
                            if not isinstance(addr, tuple) or not (
                                ipaddress.ip_address(addr[0]).is_loopback
                            ):
                                raise _JobOperationError(
                                    "ADMIN_FORBIDDEN",
                                    "Model administration requires local TCP.",
                                )
                            self._authorize_model_admin(payload)
                        if op == "models.import":
                            res = self._op_models_import(
                                payload, req.get("attachment"), conn,
                                req_id=req_id,
                            )
                        elif op == "submit" and req.get("attachment") is not None:
                            res = self._op_submit_attachment(
                                payload, req["attachment"], conn
                            )
                        else:
                            if "attachment" in req:
                                raise ValueError(
                                    "Unexpected attachment for operation."
                                )
                            res = self._dispatch(op, payload)
                    except Exception as exc:  # noqa: BLE001
                        code = (
                            exc.code if isinstance(exc, _JobOperationError)
                            else "SERVER_ERROR"
                        )
                        self._send_error(
                            conn,
                            req_id=req_id,
                            code=code,
                            message=str(exc),
                        )
                        if (req.get("attachment") is not None
                                or op == "models.import"):
                            return
                        continue

                    send_message(
                        conn,
                        {
                            "v": self.api_version,
                            "req_id": req_id,
                            "ok": True,
                            "result": _safe_json(res),
                        },
                    )
        except Exception:  # noqa: BLE001
            # Intentionally silent: avoid crashing the server thread.
            return

    def _send_error(
        self,
        conn: socket.socket,
        req_id: str | None,
        code: str,
        message: str,
    ) -> None:
        send_message(
            conn,
            {
                "v": self.api_version,
                "req_id": req_id,
                "ok": False,
                "error": {"code": code, "message": message},
            },
        )

    def _dispatch(self, op: str, payload: dict[str, Any]) -> dict[str, Any]:
        """Dispatch an operation."""
        if op == "ping":
            return self._op_ping()

        if op == "submit":
            return self._op_submit(payload)

        if op == "list":
            return self._op_list(payload)

        if op == "models.list":
            return self._op_models_list(payload)

        if op == "models.inspect":
            return self._op_models_inspect(payload)

        if op in ("models.archive", "models.restore"):
            return self._op_models_archive(
                payload, archived=op == "models.archive",
            )

        if op == "get":
            return self._op_get(payload)

        if op == "cancel":
            return self._op_cancel(payload)

        if op == "delete":
            return self._op_delete(payload)

        if op == "reset":
            return self._op_reset(payload)

        raise ValueError(f"Unknown operation: {op}")

    def _op_ping(self) -> dict[str, Any]:
        info = ServerInfo(
            name=self.server_name,
            api_version=self.api_version,
            protocol="json-tcp-length-prefixed",
        )
        return asdict(info)

    def _op_submit_attachment(
        self, payload: dict[str, Any], descriptor: Any,
        conn: socket.socket,
    ) -> dict[str, Any]:
        """Receive, validate and atomically publish one attached product."""
        if not isinstance(payload, dict):
            raise ValueError("Payload must be a JSON object.")
        if "_product" in payload or "_model_revision" in payload:
            raise ValueError("Reserved server metadata in request.")
        attachment = Attachment.parse(descriptor)
        resolved = _deep_merge(
            _server_defaults_payload(self._config), payload
        )
        models = resolved.get("models")
        if not isinstance(models, dict):
            raise ValueError("models must be an object.")
        model_id = models.get("model_id")
        if not isinstance(model_id, str):
            raise ValueError("Invalid models.model_id.")
        model, revision = self._load_submission_model(model_id)
        provider = select_provider(model, attachment)
        event_data = resolved.get("scenario", {}).get("event")
        if not isinstance(event_data, dict):
            raise ValueError("Missing scenario.event.")
        event = _submission_event(event_data)

        # Protect in-progress staging from concurrent reset/purge.
        with self._submission_lock:
            self._active_uploads += 1
        try:
            return self._receive_and_submit_attachment(
                resolved, attachment, provider, event.event_id, conn,
                model, revision,
            )
        finally:
            with self._submission_lock:
                self._active_uploads -= 1

    def _receive_and_submit_attachment(
        self, resolved: dict[str, Any], attachment: Attachment,
        provider: Any, event_id: str | None, conn: socket.socket,
        model: ScenarioModel, revision: dict[str, Any],
    ) -> dict[str, Any]:
        """Stage and finalize the already-authorized attachment."""
        # A staging directory on the same filesystem allows atomic rename.
        with tempfile.TemporaryDirectory(
            prefix=".upload_", dir=self._workdir
        ) as tempdir:
            stage = Path(tempdir)
            received = stage / "received.bin"
            receive_attachment(conn, received, attachment)
            prepared = stage / "inputs"
            prepared.mkdir()
            product = materialize_product(
                attachment, received, prepared
            )
            validate_product(
                product, attachment, provider, event_id
            )
            # Protect job inputs against accidental in-place modification.
            for file_path in prepared.rglob("*"):
                if file_path.is_file():
                    file_path.chmod(0o444)
            relative = product.relative_to(prepared).as_posix()
            resolved["_product"] = {
                "kind": attachment.kind,
                "provider_id": provider.id,
                "path": relative,
                "sha256": attachment.sha256,
                "size": attachment.size,
                "filename": attachment.filename,
            }
            return self._op_submit(
                resolved, prepared_inputs=prepared, model=model,
                revision=revision,
            )

    def _load_submission_model(
        self, model_id: str,
    ) -> tuple[ScenarioModel, dict[str, Any]]:
        """Capture a model revision before loading its scientific data."""
        stage = "availability"
        try:
            root = self._config.paths.model_root
            if model_admin.is_archived(root, model_id):
                raise ValueError("Model is archived.")
            stage = "bundle integrity"
            revision = read_model_revision(root, model_id)
            stage = "scientific components"
            return load_model(root, model_id), revision
        except (ValueError, TypeError, KeyError, OSError,
                ImportError, OverflowError) as exc:
            LOGGER.exception("Model %r failed validation (%s).", model_id,
                             stage)
            raise _JobOperationError(
                "MODEL_INVALID",
                f"Model {model_id!r} is unavailable or invalid "
                f"({stage}). See the calculation service log.",
            ) from exc

    def _op_submit(
        self, payload: dict[str, Any],
        prepared_inputs: Path | None = None,
        model: ScenarioModel | None = None,
        revision: dict[str, Any] | None = None,
    ) -> dict[str, Any]:
        """
        Submit a new scenario job.
    
        Payload (v1)
        ------------
        - scenario.event (required)
          - magnitude (required)
          - hypocentre (required)
          - event_id (optional; required by event-specific providers)
          - origin_time (optional)
        - models.model_id (optional; defaults from server config)
        - impact_config (optional; defaults from server config)
        - output (optional)
        - tag (optional)

        Ground-motion configuration is part of the selected ScenarioModel
        and is not specified in the submit payload.
        """
        if not isinstance(payload, dict):
            raise ValueError("Payload must be a JSON object.")
    
        tag = payload.get("tag")
        if tag is not None and not isinstance(tag, str):
            raise ValueError("'tag' must be a string or omitted.")
    
        defaults = _server_defaults_payload(self._config)
        resolved = _deep_merge(defaults, payload)
    
        scenario = resolved.get("scenario", {})
        if not isinstance(scenario, dict):
            raise ValueError("'scenario' must be a JSON object.")
    
        event = scenario.get("event")
        if not isinstance(event, dict):
            raise ValueError("Missing required 'scenario.event' object.")
    
        models = resolved.get("models", {})
        if not isinstance(models, dict):
            raise ValueError("'models' must be a JSON object.")
    
        model_id = models.get("model_id")
        if not isinstance(model_id, str) or not model_id:
            raise ValueError("'models.model_id' must be a non-empty string.")
    
        if ("_model_revision" in resolved or
                (prepared_inputs is None and "_product" in resolved)):
            raise ValueError("Reserved server metadata in request.")

        scenario_event = _submission_event(event)
        if model is None:
            model, revision = self._load_submission_model(model_id)
        if revision is None:
            raise ValueError("Missing server model revision.")
        _validate_model_source(model, scenario_event)
        if "output" in resolved:
            output = resolved["output"]
            try:
                products = normalize_products(
                    output, model,
                    product_limits(getattr(self._config, "server", {})),
                )
            except (ValueError, TypeError, KeyError) as exc:
                raise _JobOperationError(
                    "INVALID_GROUND_MOTION", str(exc),
                ) from exc
            if "ground_motion" in output:
                resolved["output"] = {**output, "ground_motion": products}

        # Keep full-bundle hashing outside the job lifecycle lock.
        # Installed models must not be edited concurrently. The worker
        # verifies the same revision again before and after calculation.
        try:
            verify_model_revision(
                self._config.paths.model_root, model_id, revision,
            )
        except (ValueError, TypeError, OSError) as exc:
            raise _JobOperationError(
                "MODEL_INVALID",
                f"Model {model_id!r} changed or is unavailable.",
            ) from exc
        with self._submission_lock:
            if model_admin.is_archived(
                self._config.paths.model_root, model_id,
            ):
                raise _JobOperationError(
                    "MODEL_INVALID", "Selected model is archived.",
                )
            resolved["_model_revision"] = revision
            return self._publish_job(resolved, tag, prepared_inputs)

    def _publish_job(
        self,
        resolved: dict[str, Any],
        tag: str | None,
        prepared_inputs: Path | None,
    ) -> dict[str, Any]:
        """Publish a validated job while holding the lifecycle lock."""
        job_id = self._db.create_job(params=resolved, tag=tag)
        job_dir = self._job_dir(job_id)
        created_dir = False
        try:
            job_dir.mkdir(parents=True, exist_ok=False)
            created_dir = True
            revision = resolved["_model_revision"]
            try:
                snapshot_model_geometry(
                    self._config.paths.model_root, revision["model_id"],
                    revision, job_dir / MODEL_GEOMETRY,
                )
            except (ValueError, OSError) as exc:
                raise _JobOperationError(
                    "MODEL_INVALID", "Model geometry changed or unavailable.",
                ) from exc
            if prepared_inputs is not None:
                os.replace(prepared_inputs, job_dir / "inputs")
            (job_dir / JOB_RESULTS_DIR).mkdir()
            (job_dir / JOB_LOGS_DIR).mkdir()
            (job_dir / JOB_REQUEST).write_text(
                json.dumps(resolved, indent=2, sort_keys=True),
                encoding="utf-8",
            )
            self._executor.submit(
                self._run_job, job_id, resolved, job_dir,
                self._job_generation,
            )
        except Exception:
            if created_dir:
                shutil.rmtree(job_dir, ignore_errors=True)
            self._db.delete_job(job_id)
            raise

        return {"job_id": job_id, "status": JobStatus.QUEUED.value}

    def _op_list(self, payload: dict[str, Any]) -> dict[str, Any]:
        status = payload.get("status")
        limit = payload.get("limit", 50)
        offset = payload.get("offset", 0)

        if status is not None and not isinstance(status, str):
            raise ValueError("'status' must be a string or omitted.")

        rows = self._db.list_jobs(
            status=status,
            limit=int(limit),
            offset=int(offset),
        )
        return {"jobs": rows}

    def _op_models_list(
        self, payload: dict[str, Any] | None = None,
    ) -> dict[str, Any]:
        root = self._config.paths.model_root
        mids = list_models(root)
        result = {"model_ids": mids}
        if (payload or {}).get("include_archived") is True:
            archive = root / ".archived"
            result["archived_ids"] = sorted(
                p.name for p in archive.iterdir()
                if p.is_file() and (root / p.name).is_dir()
            ) if archive.is_dir() else []
            result["administration_enabled"] = (
                model_admin.administration_enabled()
            )
            result["default_model_id"] = getattr(
                getattr(self._config, "defaults", None), "model_id", None,
            )
        include = (payload or {}).get("include_capabilities", False)
        if not isinstance(include, bool):
            raise ValueError("include_capabilities must be boolean.")
        if include:
            capabilities = {}
            for model_id in mids:
                try:
                    capabilities[model_id] = describe_model(root, model_id)
                except (ValueError, TypeError, OSError, OverflowError):
                    capabilities[model_id] = {
                        "model_id": model_id,
                        "error": "Provider configuration unavailable.",
                    }
            result["capabilities"] = capabilities
        return result

    @staticmethod
    def _authorize_model_admin(payload: dict[str, Any]) -> None:
        if not isinstance(payload, dict) or not model_admin.authorized(
            payload.get("admin_token"),
        ):
            raise _JobOperationError(
                "ADMIN_FORBIDDEN", "Model administration is not authorized.",
            )

    def _op_models_import(
        self, payload: dict[str, Any], descriptor: Any,
        conn: socket.socket, *, req_id: str | None,
    ) -> dict[str, Any]:
        """Authorize transfer, then validate and publish a staged bundle."""
        self._authorize_model_admin(payload)
        root = self._config.paths.model_root
        model_id = payload.get("model_id")
        try:
            if not isinstance(model_id, str):
                raise ValueError("Invalid model ID.")
            # Validate before constructing a destination path.
            model_admin.archive_marker(root, model_id)
            attachment = Attachment.parse(descriptor, allow_model=True)
            if (root / model_id).exists() or (root / model_id).is_symlink():
                raise _JobOperationError(
                    "MODEL_INVALID", "Model ID already exists.",
                )
            if model_admin.is_archived(root, model_id):
                raise _JobOperationError(
                    "MODEL_INVALID", "Model ID is reserved by the archive.",
                )
            with tempfile.TemporaryDirectory(
                prefix=".model_import_", dir=root,
            ) as folder:
                stage = Path(folder)
                received = stage / "model.zip"
                bundles = stage / "bundles"
                bundles.mkdir()
                bundle = bundles / model_id
                # A rejected header must never race with binary writes.
                send_message(conn, {
                    "v": self.api_version, "req_id": req_id,
                    "ok": True, "ready": True,
                })
                receive_attachment(conn, received, attachment)
                try:
                    model_admin.extract_model_zip(received, bundle)
                except (ValueError, zipfile.BadZipFile) as exc:
                    raise _JobOperationError(
                        "MODEL_INVALID", "Invalid or unsafe model ZIP.",
                    ) from exc
                revision = model_admin.validate_import(bundles, model_id)
                with self._submission_lock:
                    target = root / model_id
                    if (target.exists() or target.is_symlink() or
                            model_admin.is_archived(root, model_id)):
                        raise _JobOperationError(
                            "MODEL_INVALID", "Model ID already exists.",
                        )
                    bundle.rename(target)
                return {"model_id": model_id, "revision": revision}
        except _JobOperationError:
            raise
        except (ValueError, TypeError, KeyError, OSError, ImportError,
                OverflowError, RuntimeError, zipfile.BadZipFile) as exc:
            # Scientific reader exceptions can contain server paths.
            raise _JobOperationError(
                "MODEL_INVALID",
                "Model import rejected. Check ZIP structure, model ID, "
                "GMPE-only configuration and scientific components.",
            ) from exc

    def _op_models_archive(
        self, payload: dict[str, Any], *, archived: bool,
    ) -> dict[str, Any]:
        """Remove from or restore to selection, without deleting files."""
        self._authorize_model_admin(payload)
        root = self._config.paths.model_root
        model_id = payload.get("model_id")
        try:
            if not isinstance(model_id, str):
                raise ValueError("Invalid model ID.")
            if archived and model_id == self._config.defaults.model_id:
                raise _JobOperationError(
                    "MODEL_INVALID", "Cannot archive the default model.",
                )
            with self._submission_lock:
                model_admin.set_archived(root, model_id, archived)
            return {"model_id": model_id, "archived": archived}
        except _JobOperationError:
            raise
        except (ValueError, TypeError, OSError) as exc:
            raise _JobOperationError(
                "MODEL_INVALID", "Model unavailable or default model.",
            ) from exc

    def _op_models_inspect(self, payload: dict[str, Any]) -> dict[str, Any]:
        """Describe one installed model and its current content identity."""
        model_id = payload.get("model_id")
        if not isinstance(model_id, str):
            raise _JobOperationError("MODEL_INVALID", "Invalid model ID.")
        root = self._config.paths.model_root
        try:
            revision = read_model_revision(root, model_id)
            description = describe_model(root, model_id)
            verify_model_revision(root, model_id, revision)
        except (ValueError, TypeError, KeyError, OSError,
                ImportError, OverflowError) as exc:
            raise _JobOperationError(
                "MODEL_INVALID", "Model is unavailable or invalid.",
            ) from exc
        return {**description, "revision": revision}

    def _op_get(self, payload: dict[str, Any]) -> dict[str, Any]:
        job_id = payload.get("job_id")
        if job_id is None:
            raise ValueError("Missing 'job_id'.")
        job = self._db.get_job(int(job_id))
        if job is None:
            raise _JobOperationError(
                "JOB_NOT_FOUND", f"Job not found: {job_id}"
            )
        return job

    def _op_cancel(self, payload: dict[str, Any]) -> dict[str, Any]:
        job_id = payload.get("job_id")
        if job_id is None:
            raise ValueError("Missing 'job_id'.")

        job_id = int(job_id)
        with self._submission_lock:
            job = self._db.get_job(job_id)
            if job is None:
                raise ValueError(f"Job not found: {job_id}")

            status = job["status"]
            # Serialize cancellation with the worker's queued -> running
            # transition. Running jobs are not force-killed in v1.
            if status == JobStatus.QUEUED.value:
                self._db.update_status(job_id, JobStatus.CANCELED)
                status = JobStatus.CANCELED.value

            return {"job_id": job_id, "status": status}

    def _remove_job_dir(self, job_id: int) -> bool:
        """Remove a job artifact directory, if it exists."""
        job_dir = self._job_dir(job_id)
        if not job_dir.exists():
            return False

        if not job_dir.is_dir():
            raise ValueError(f"Job path is not a directory: {job_dir}")

        shutil.rmtree(job_dir)
        return True

    def _op_delete(self, payload: dict[str, Any]) -> dict[str, Any]:
        job_id = payload.get("job_id")
        purge = bool(payload.get("purge", False))

        if job_id is None:
            raise ValueError("Missing 'job_id'.")

        job_id = int(job_id)
        with self._submission_lock:
            job = self._db.get_job(job_id)
            if job is None:
                raise _JobOperationError(
                    "JOB_NOT_FOUND", f"Job not found: {job_id}"
                )
            if job["status"] not in (
                JobStatus.COMPLETED.value,
                JobStatus.FAILED.value,
                JobStatus.CANCELED.value,
            ):
                raise _JobOperationError(
                    "JOB_ACTIVE", f"Cannot delete active job: {job_id}."
                )

            purged = False
            if purge:
                # Retain the database record if filesystem removal fails.
                purged = self._remove_job_dir(job_id)
            self._db.delete_job(job_id)

        return {
            "job_id": int(job_id),
            "deleted": True,
            "purge": purge,
            "purged": purged,
        }

    def _op_reset(self, payload: dict[str, Any]) -> dict[str, Any]:
        confirm = bool(payload.get("confirm", False))
        purge = bool(payload.get("purge", False))

        if not confirm:
            raise ValueError("Reset requires confirm=true.")

        with self._submission_lock:
            if self._active_uploads:
                raise ValueError(
                    "Cannot reset while an upload is in progress."
                )
            if any(
                self._db.list_jobs(status=status.value, limit=1)
                for status in (JobStatus.QUEUED, JobStatus.RUNNING)
            ):
                raise ValueError("Cannot reset while jobs are active.")

            purged = False
            if purge and self._workdir.exists():
                for path in self._workdir.iterdir():
                    if path.is_dir():
                        shutil.rmtree(path)
                    else:
                        path.unlink()
                purged = True

            self._db.reset()
            # Reset reuses numeric IDs. Canceled tasks still waiting in
            # the executor must never claim a newly submitted job.
            self._job_generation += 1

        return {
            "reset": True,
            "purge": purge,
            "purged": purged,
        }

    def _job_dir(self, job_id: int) -> Path:
        return self._workdir / f"job_{job_id:06d}"

    def _run_job(
        self,
        job_id: int,
        params: dict[str, Any],
        job_dir: Path,
        generation: int,
    ) -> None:
        with self._submission_lock:
            if generation != self._job_generation:
                return
            job = self._db.get_job(job_id)
            if job is None or job["status"] != JobStatus.QUEUED.value:
                return
            self._db.update_status(job_id, JobStatus.RUNNING)
    
        try:
            cfg = self._config
            models_cfg = params["models"]
            scenario_cfg = params["scenario"]
            impact_cfg = params.get("impact_config", {})
    
            model_id = models_cfg["model_id"]
            revision = params.get("_model_revision")
            if revision is not None:
                verify_model_revision(cfg.paths.model_root, model_id, revision)
            model = load_model(cfg.paths.model_root, model_id)
            
            # Import here to keep server startup light
            from shakelab.engineering.impact import (
                ImpactConfig,
                compute_impact_scenario,
                save_impact_result,
                save_impact_summary,
            )
            
            # Build event from the submitted scenario parameters.
            event = _build_scenario_event(scenario_cfg["event"])

            # Ground motion
            #
            # The selected ScenarioModel owns the engineering-level
            # ground-motion configuration. Build a runtime bound to this
            # event; configured providers and asset assignments are resolved
            # inside the ground-motion layer.
            product = params.get("_product")
            product_paths = None
            if product is not None:
                input_root = (job_dir / "inputs").resolve()
                product_path = (input_root / product["path"]).resolve()
                if not product_path.is_relative_to(input_root):
                    raise ValueError("Product path escapes job inputs.")
                product_paths = {
                    product["provider_id"]: product_path
                }
            ground_motion = model.ground_motion.runtime(
                event, record_source_trace=True,
                product_paths=product_paths,
            )

            # Impact config
            config = ImpactConfig(**impact_cfg)
            
            # Compute
            impact = compute_impact_scenario(
                ground_motion=ground_motion,
                exposure_model=model.exposure,
                taxonomy_tree=model.taxonomy_tree,
                fragility_collection=model.fragility,
                config=config,
            )
            
            # Optional scientific products never feed the impact calculation.
            trace = ground_motion.source_trace()
            catalog = None
            requests = params.get("output", {}).get("ground_motion", [])
            if requests:
                catalog = generate_products(
                    requests, ground_motion, job_dir,
                    product_limits(getattr(cfg, "server", {})),
                )

            if revision is not None:
                verify_model_revision(cfg.paths.model_root, model_id, revision)

            results_dir = job_dir / JOB_RESULTS_DIR
            logs_dir = job_dir / JOB_LOGS_DIR
            results_dir.mkdir(parents=True, exist_ok=True)
            logs_dir.mkdir(parents=True, exist_ok=True)

            impact_path = results_dir / IMPACT_ASSETS
            summary_path = results_dir / IMPACT_SUMMARY

            save_impact_result(
                result=impact,
                output_path=str(impact_path),
                config=config,
                metadata={"job_id": job_id},
            )

            save_impact_summary(
                result=impact,
                output_path=str(summary_path),
                config=config,
            )

            if not impact_path.exists():
                raise RuntimeError(f"{IMPACT_ASSETS} was not created.")

            if not summary_path.exists():
                raise RuntimeError(f"{IMPACT_SUMMARY} was not created.")

            trace_path = results_dir / SOURCE_TRACE
            trace_path.write_text(
                json.dumps(trace, indent=2, sort_keys=True,
                           allow_nan=False),
                encoding="utf-8",
            )

            manifest = {
                "job_id": job_id,
                "job_name": f"job_{job_id:06d}",
                "tag": params.get("tag"),
                "status": JobStatus.COMPLETED.value,
                "model_id": model_id,
                "event_id": event.event_id,
                "ground_motion": {
                    "provider_ids": [
                        provider.id
                        for provider in model.ground_motion.providers
                    ],
                    "default_provider_id": (
                        model.ground_motion.default_provider_id
                    ),
                },
                "schema_version": "1.0.0",
                "artifacts": {
                    "request": JOB_REQUEST,
                    "impact_assets": (
                        f"{JOB_RESULTS_DIR}/{IMPACT_ASSETS}"
                    ),
                    "impact_summary": (
                        f"{JOB_RESULTS_DIR}/{IMPACT_SUMMARY}"
                    ),
                    "source_trace": (
                        f"{JOB_RESULTS_DIR}/{SOURCE_TRACE}"
                    ),
                },
            }
            if catalog is not None:
                manifest["artifacts"]["ground_motion_catalog"] = catalog
            if revision is not None:
                manifest["model_revision"] = revision
                if revision["geometry_sha256"] is not None:
                    manifest["artifacts"]["model_geometry"] = MODEL_GEOMETRY
            (job_dir / JOB_MANIFEST).write_text(
                json.dumps(manifest, indent=2, sort_keys=True),
                encoding="utf-8",
            )

            self._db.update_result_meta(
                job_id,
                {"workdir": str(job_dir), "manifest": JOB_MANIFEST},
            )
            self._db.update_status(job_id, JobStatus.COMPLETED)
    
        except Exception as exc:
            try:
                logs_dir = job_dir / JOB_LOGS_DIR
                logs_dir.mkdir(parents=True, exist_ok=True)

                (logs_dir / JOB_ERROR_LOG).write_text(
                    traceback.format_exc(),
                    encoding="utf-8",
                )

                models_cfg = params.get("models", {})
                model_id = models_cfg.get("model_id")

                manifest = {
                    "job_id": job_id,
                    "job_name": f"job_{job_id:06d}",
                    "tag": params.get("tag"),
                    "status": JobStatus.FAILED.value,
                    "model_id": model_id,
                    "event_id": (
                        params.get("scenario", {})
                        .get("event", {})
                        .get("event_id")
                    ),
                    "schema_version": "1.0.0",
                    "artifacts": {
                        "request": JOB_REQUEST,
                        "error": f"{JOB_LOGS_DIR}/{JOB_ERROR_LOG}",
                    },
                    "error": {
                        "type": type(exc).__name__,
                        "message": str(exc),
                    },
                }
                if params.get("_model_revision") is not None:
                    manifest["model_revision"] = params["_model_revision"]
                (job_dir / JOB_MANIFEST).write_text(
                    json.dumps(manifest, indent=2, sort_keys=True),
                    encoding="utf-8",
                )
            except Exception:
                pass

            self._db.update_error(job_id, str(exc))
            self._db.update_status(job_id, JobStatus.FAILED)


def _build_arg_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="shakescenario-server",
        description="ShakeScenario TCP server (job-based).",
    )
    p.add_argument("--host", default=None)
    p.add_argument("--port", type=int, default=None)
    p.add_argument("--db", default=None)
    p.add_argument("--config", default="config.json")
    p.add_argument("--workdir", default=None)
    p.add_argument("--workers", type=int, default=None)
    return p


def main() -> None:
    args = _build_arg_parser().parse_args()

    if args.config is None:
        raise ValueError("Server requires --config /path/to/config.json")

    cfg = load_server_config(args.config)

    host = (
        args.host
        if args.host is not None
        else cfg.server.get("host", SERVER_DEFAULT_HOST)
    )

    port = (
        args.port
        if args.port is not None
        else cfg.server.get("port", SERVER_DEFAULT_PORT)
    )

    workers = (
        args.workers
        if args.workers is not None
        else cfg.server.get("workers", SERVER_DEFAULT_WORKERS)
    )

    db_path = (
        args.db
        if args.db is not None
        else getattr(cfg.paths, "db", SERVER_DEFAULT_DB)
    )

    workdir = (
        args.workdir
        if args.workdir is not None
        else getattr(cfg.paths, "workdir", SERVER_DEFAULT_WORKDIR)
    )

    db = JobDatabase(db_path)
    db.initialize()

    available_models = list_models(cfg.paths.model_root)

    print("ShakeScenario server")
    print(f"  host:       {host}")
    print(f"  port:       {port}")
    print(f"  workers:    {workers}")
    print(f"  model root: {cfg.paths.model_root}")
    print(f"  default:    {cfg.defaults.model_id}")

    if available_models:
        print(
            "  models:     "
            + ", ".join(available_models)
        )
    else:
        print("  models:     none")

    print("")
    print("Server ready. Press Ctrl+C to stop.")

    srv = ShakeScenarioServer(
        host=host,
        port=port,
        db=db,
        workdir=Path(workdir),
        workers=workers,
        config=cfg,
    )

    def _handle_signal(signum, frame):
        # Idempotent, safe if called multiple times.
        print("")
        print("Shutting down ShakeScenario server...")
        srv.shutdown()
        print("Server stopped.")
        raise SystemExit(0)

    signal.signal(signal.SIGTERM, _handle_signal)
    signal.signal(signal.SIGINT, _handle_signal)

    srv.serve_forever()


if __name__ == "__main__":
    main()
