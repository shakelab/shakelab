"""Offline maintenance for an installer-managed ShakeScenario instance."""

from __future__ import annotations

import argparse
import json
from contextlib import closing
from pathlib import Path
import sqlite3
import subprocess
import time


DATABASE = Path("/var/lib/shakescenario/db/shakescenario.db")
SERVER_CONFIG = Path("/etc/shakescenario/server.json")
SERVICES = ("shakescenario-server.service", "shakescenario-webui.service")
INTERRUPTED_ERROR = (
    "Calculation interrupted by server shutdown; "
    "recovered offline. Submit a new scenario if needed."
)


def active_jobs(connection: sqlite3.Connection) -> list[tuple[int, str]]:
    """Read queued and running job identifiers without modifying the DB."""
    return connection.execute(
        "SELECT id, status FROM jobs WHERE status IN (?, ?) ORDER BY id",
        ("queued", "running"),
    ).fetchall()


def fail_interrupted_jobs(connection: sqlite3.Connection) -> int:
    """Atomically mark interrupted jobs failed; retain all artifacts."""
    with connection:
        cursor = connection.execute(
            """
            UPDATE jobs SET status = ?, ended_at = ?, error = ?
            WHERE status IN (?, ?)
            """,
            ("failed", time.time(), INTERRUPTED_ERROR, "queued", "running"),
        )
        return cursor.rowcount


def require_stopped_services() -> None:
    """Require both systemd units to be inactive, not transitioning."""
    for service in SERVICES:
        state = subprocess.run(
            ["systemctl", "show", "--property=ActiveState", "--value",
             service],
            check=True, capture_output=True, text=True,
        ).stdout.strip()
        if state not in ("inactive", "failed"):
            raise RuntimeError(f"Stop {service} before recovery ({state}).")


def validate_database_path(config: Path, database: Path) -> None:
    """Refuse maintenance against a customized or redirected registry."""
    data = json.loads(config.read_text(encoding="utf-8"))
    configured = Path(data["paths"]["db"])
    if configured != database or database.resolve() != database:
        raise RuntimeError(
            "Database path differs from the managed deployment layout."
        )


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("check-idle", "recover"))
    parser.add_argument(
        "--apply", action="store_true",
        help="Mark interrupted jobs failed (recover only; offline).",
    )
    args = parser.parse_args()
    if args.apply and args.action != "recover":
        parser.error("--apply requires recover.")
    if args.action == "recover":
        require_stopped_services()
    validate_database_path(SERVER_CONFIG, DATABASE)
    if not DATABASE.exists():
        if args.action == "check-idle" and not DATABASE.is_symlink():
            print("No job database has been created.")
            return
        raise RuntimeError("Job database is missing.")
    if DATABASE.is_symlink() or not DATABASE.is_file():
        raise RuntimeError("Invalid job database path.")
    mode = "rw" if args.apply else "ro"
    uri = DATABASE.as_uri() + "?mode=" + mode
    with closing(sqlite3.connect(uri, uri=True)) as connection:
        jobs = active_jobs(connection)
        for job_id, status in jobs:
            print(f"job_{job_id:06d}: {status}")
        if args.action == "check-idle":
            if jobs:
                raise SystemExit("Active jobs exist; drain or recover first.")
            print("No active jobs.")
        elif args.apply:
            require_stopped_services()
            print(f"Marked {fail_interrupted_jobs(connection)} jobs failed.")
        else:
            print(f"{len(jobs)} interrupted jobs; no changes made.")
            print("Use recover --apply after making a backup.")


if __name__ == "__main__":
    main()
