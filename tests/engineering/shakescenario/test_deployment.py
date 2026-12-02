"""Non-invasive deployment configuration and script regression checks."""

import importlib.util
import json
from pathlib import Path
import shutil
import subprocess

import pytest

from shakelab.engineering.shakescenario.models import load_server_config
from shakelab.engineering.shakescenario.product_upload import (
    MAX_ATTACHMENT_BYTES,
)
from shakelab.engineering.shakescenario.webui.backend.config import (
    load_config,
)
from tests.engineering.shakescenario.test_model_revision import make_bundle


REPO = Path(__file__).resolve().parents[3]
DEPLOY = REPO / "deploy" / "shakescenario"
TEMPLATE = (
    REPO / "shakelab" / "engineering" / "shakescenario" / "config.json"
)


@pytest.fixture
def generator():
    spec = importlib.util.spec_from_file_location(
        "deployment_configure", DEPLOY / "configure.py",
    )
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_matching_absolute_deployment_configs(tmp_path, monkeypatch, generator):
    data = tmp_path / "data"
    make_bundle(data / "models")
    (data / "runs").mkdir()
    (data / "db").mkdir()
    template = json.loads(TEMPLATE.read_text(encoding="utf-8"))
    server, web = generator.build_configs(template, data, "test", 3)
    output = tmp_path / "etc"
    output.mkdir()
    generator.write_configs(output, server, web)
    cfg = load_server_config(output / "server.json")

    # The WebUI normally gives environment overrides priority over JSON.
    import os
    for name in tuple(os.environ):
        if name.startswith("SHAKESCENARIO_"):
            monkeypatch.delenv(name)
    monkeypatch.setenv(
        "SHAKESCENARIO_WEBUI_CONFIG", str(output / "webui.json"),
    )
    ui = load_config()
    assert cfg.paths.workdir == ui.runs_dir
    assert cfg.paths.model_root == ui.models_dir
    assert cfg.paths.db == ui.database_path
    assert cfg.server["host"] == ui.server_host == "127.0.0.1"
    assert cfg.server["port"] == ui.server_port == 6000
    assert cfg.server["workers"] == 3
    assert ui.web_host == "127.0.0.1"
    assert ui.web_port == 8000
    assert ui.debug is False
    assert cfg.defaults.impact_config == template["defaults"]["impact_config"]


@pytest.mark.parametrize("model,workers", [
    ("../outside", 2), ("bad\n", 2), ("", 2), ("test", 0), ("test", 65),
    ("test", True),
])
def test_config_generator_rejects_bad_inputs(tmp_path, generator, model, workers):
    template = json.loads(TEMPLATE.read_text(encoding="utf-8"))
    with pytest.raises(ValueError):
        generator.build_configs(template, tmp_path, model, workers)


def test_config_generator_never_replaces_files(tmp_path, generator):
    old = tmp_path / "webui.json"
    old.write_text("existing", encoding="utf-8")
    with pytest.raises(FileExistsError):
        generator.write_configs(tmp_path, {}, {})
    assert old.read_text(encoding="utf-8") == "existing"
    assert not (tmp_path / "server.json").exists()


@pytest.mark.parametrize("name", ["install.sh", "install-apache.sh"])
def test_deployment_scripts_parse_and_show_help(name):
    bash = shutil.which("bash")
    if bash is None:
        pytest.skip("Bash is not available.")
    script = str(DEPLOY / name)
    subprocess.run([bash, "-n", script], check=True, timeout=10)
    result = subprocess.run(
        [bash, script, "--help"], check=True, timeout=10,
        capture_output=True, text=True,
    )
    assert "Usage:" in result.stdout


def test_units_and_proxy_keep_consistent_boundaries():
    server = (DEPLOY / "shakescenario-server.service").read_text(
        encoding="utf-8",
    )
    web = (DEPLOY / "shakescenario-webui.service").read_text(
        encoding="utf-8",
    )
    proxy = (DEPLOY / "apache-vhost.conf.in").read_text(encoding="utf-8")
    assert "User=shakecalc" in server
    assert "User=shakeweb" in web
    assert "ReadWritePaths=/var/lib/shakescenario" in server
    assert "ReadOnlyPaths=/var/lib/shakescenario" in web
    assert "ProtectSystem=strict" in server and "ProtectSystem=strict" in web
    assert "--bind 127.0.0.1:8000" in web
    assert "SHAKESCENARIO_WEB_DEBUG=0" in web
    assert "http://127.0.0.1:8000/" in proxy
    assert "Require valid-user" in proxy
    assert 'RequestHeader set X-Forwarded-Proto "https"' in proxy
    assert f"LimitRequestBody {MAX_ATTACHMENT_BYTES + 1024 * 1024}" in proxy
