#!/usr/bin/env python3
"""Read-only deployment smoke check; exits nonzero on any failure."""

from __future__ import annotations

import json
from pathlib import Path
from urllib.request import urlopen


def check() -> None:
    from shakelab.engineering.shakescenario.models import load_server_config
    from shakelab.engineering.shakescenario.shakeclient import (
        ShakeScenarioClient,
    )

    cfg = load_server_config("/etc/shakescenario/server.json")
    web = json.loads(
        Path("/etc/shakescenario/webui.json").read_text(encoding="utf-8")
    )
    client = ShakeScenarioClient(
        cfg.server["host"], cfg.server["port"], timeout=10.0,
    )
    ping = client.ping()
    if ping.get("name") != "shakescenario-server":
        raise RuntimeError("Unexpected calculation server.")
    catalog = client.models_list()
    if cfg.defaults.model_id not in catalog["model_ids"]:
        raise RuntimeError("Default model is not active.")
    info = client.models_inspect(cfg.defaults.model_id)
    if not info.get("revision", {}).get("fingerprint"):
        raise RuntimeError("Default model revision is unavailable.")
    print("TCP and model inspection: OK")

    base = f'http://{web["web_host"]}:{web["web_port"]}/api/v1'
    for endpoint in ("status", "server", "runs", "models"):
        with urlopen(f"{base}/{endpoint}", timeout=60) as response:
            result = json.load(response)
        if endpoint in ("status", "server") and result.get("status") != "online":
            raise RuntimeError(f"WebUI {endpoint} is offline.")
        if endpoint == "status":
            if (Path(result["runs_dir"]) != cfg.paths.workdir or
                    Path(result["models_dir"]) != cfg.paths.model_root or
                    Path(result["database"]) != cfg.paths.db):
                raise RuntimeError("WebUI/server data paths differ.")
        if endpoint == "runs" and result.get("registry_available") is not True:
            raise RuntimeError("WebUI job registry is unavailable.")
        if (endpoint == "models" and cfg.defaults.model_id not in
                result.get("model_ids", [])):
            raise RuntimeError("WebUI default model is unavailable.")
        print(f"WebUI {endpoint}: OK")


if __name__ == "__main__":
    check()
