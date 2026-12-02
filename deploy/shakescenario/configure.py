"""Generate matching server and WebUI configuration for a fresh deployment."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import re


MODEL_ID = re.compile(r"[A-Za-z0-9][A-Za-z0-9._-]{0,63}")


def build_configs(
    template: dict,
    data_root: Path,
    model_id: str,
    workers: int = 2,
) -> tuple[dict, dict]:
    """Build configurations with a shared, absolute data root."""
    if not MODEL_ID.fullmatch(model_id):
        raise ValueError("Invalid default model ID.")
    if type(workers) is not int or not 1 <= workers <= 64:
        raise ValueError("Calculation workers must be between 1 and 64.")
    if not data_root.is_absolute():
        raise ValueError("Data root must be absolute.")
    server = {
        "schema_version": template["schema_version"],
        "paths": {
            "db": str(data_root / "db" / "shakescenario.db"),
            "workdir": str(data_root / "runs"),
            "model_root": str(data_root / "models"),
        },
        "server": {"host": "127.0.0.1", "port": 6000, "workers": workers},
        "defaults": {
            **template["defaults"],
            "model_id": model_id,
        },
    }
    web = {
        "home": str(data_root),
        "server_host": server["server"]["host"],
        "server_port": server["server"]["port"],
        "server_timeout": 10.0,
        "web_host": "127.0.0.1",
        "web_port": 8000,
        "debug": False,
    }
    return server, web


def write_configs(output: Path, server: dict, web: dict) -> None:
    """Write new files only; never replace an existing configuration."""
    entries = [
        (output / "server.json", server),
        (output / "webui.json", web),
    ]
    if any(path.exists() or path.is_symlink() for path, _ in entries):
        raise FileExistsError("Deployment configuration already exists.")
    for path, value in entries:
        with path.open("x", encoding="utf-8") as stream:
            json.dump(value, stream, indent=2)
            stream.write("\n")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--template", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--data-root", type=Path, required=True)
    parser.add_argument("--default-model", required=True)
    parser.add_argument("--workers", type=int, default=2)
    args = parser.parse_args()
    template = json.loads(args.template.read_text(encoding="utf-8"))
    server, web = build_configs(
        template, args.data_root, args.default_model, args.workers,
    )
    write_configs(args.output, server, web)


if __name__ == "__main__":
    main()
