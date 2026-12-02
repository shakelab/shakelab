#!/usr/bin/env bash
# Fresh, explicitly authorized Linux installation; never upgrade in place.
set -euo pipefail

usage() {
    cat <<'EOF'
Usage: sudo bash deploy/shakescenario/install.sh \
    --models-dir DIR --default-model ID [--python /path/to/python3] \
    [--workers N] [--start]

Requires Linux/systemd, a trusted clean Git checkout, Python >= 3.10
with venv/pip, and an existing directory of model bundles.
Creates /opt/shakescenario, /etc/shakescenario, /var/lib/shakescenario
and dedicated service accounts. Refuses existing installations.
Without --start, services are installed but not enabled or started.
EOF
}

models=""
model=""
python=python3
workers=2
start=false
while (($#)); do
    case "$1" in
        -h|--help) usage; exit 0 ;;
        --models-dir|--default-model|--python|--workers)
            (($# >= 2)) || { usage >&2; exit 2; }
            case "$1" in
                --models-dir) models=$2 ;;
                --default-model) model=$2 ;;
                --python) python=$2 ;;
                --workers) workers=$2 ;;
            esac
            shift 2 ;;
        --start) start=true; shift ;;
        *) usage >&2; exit 2 ;;
    esac
done

die() { printf '%s\n' "$*" >&2; exit 1; }
[[ -n "$models" && -n "$model" ]] || { usage >&2; exit 2; }
[[ "$model" =~ ^[A-Za-z0-9][A-Za-z0-9._-]{0,63}$ ]] ||
    die "Invalid model ID."
[[ "$workers" =~ ^([1-9]|[1-5][0-9]|6[0-4])$ ]] ||
    die "Workers must be between 1 and 64."
[[ $(id -u) == 0 ]] || die "Run as root."
[[ -d /run/systemd/system ]] || die "A running systemd is required."
for command in git tar install getent groupadd useradd systemctl \
    systemd-analyze find realpath runuser; do
    command -v "$command" >/dev/null || die "Missing command: $command"
done
"$python" -c 'import sys, venv, ensurepip; assert sys.version_info >= (3, 10)' ||
    die "Python >= 3.10 with venv and ensurepip is required."
models=$(realpath -- "$models")
[[ -d "$models/$model" ]] || die "Default model directory is missing."
[[ ! -e "$models/.archived/$model" ]] || die "Default model is archived."
unsafe=$(find "$models" ! -type d ! -type f -print -quit)
[[ -z "$unsafe" ]] || die "Model directory contains symlinks or special files."

repo=$(cd -- "$(dirname -- "$0")/../.." && pwd -P)
git_cmd=(git -c "safe.directory=$repo" -C "$repo")
revision=$("${git_cmd[@]}" rev-parse HEAD)
dirty=$("${git_cmd[@]}" status --porcelain)
[[ -z "$dirty" ]] ||
    die "Install from a clean, trusted Git checkout."
[[ -f "$repo/pyproject.toml" ]] || die "ShakeLab checkout is missing."

app=/opt/shakescenario
etc=/etc/shakescenario
data=/var/lib/shakescenario
units=/etc/systemd/system
# Do not create the destination inside the input model tree.
for target in "$app" "$etc" "$data"; do
    case "$target/" in
        "$models/"*) die "Installation path is inside the source models directory." ;;
    esac
done
[[ "$models" != / ]] || die "Cannot use the filesystem root as model source."
for target in "$app" "$etc" "$data" \
    "$units/shakescenario-server.service" \
    "$units/shakescenario-webui.service"; do
    [[ ! -e "$target" && ! -L "$target" ]] ||
        die "Refusing to overwrite existing path: $target"
done
for account in shakecalc shakeweb; do
    if getent passwd "$account" >/dev/null; then
        die "Service account already exists: $account"
    fi
done
if getent group shakescenario >/dev/null; then
    die "Service group already exists: shakescenario"
fi

# Python environment must be readable by both unprivileged services.
umask 0022
stage=$(mktemp -d)
trap 'rm -rf -- "$stage"' EXIT
# Build the exact tracked revision instead of altering the checkout.
"${git_cmd[@]}" archive "$revision" | tar -xf - -C "$stage"

# Build/install before publishing service units. A failed install may
# leave a partial fresh installation; never delete existing state.
install -d -m 0755 "$app"
"$python" -m venv "$app/venv"
"$app/venv/bin/python" -m pip install --no-input "$stage[deployment]"

umask 0027
groupadd --system shakescenario
for account in shakecalc shakeweb; do
    useradd --system --gid shakescenario --home-dir "$data" \
        --no-create-home --shell /usr/sbin/nologin "$account"
done

install -d -o root -g shakescenario -m 0750 "$etc"
install -d -o shakecalc -g shakescenario -m 2750 "$data"
for directory in db runs models logs; do
    install -d -o shakecalc -g shakescenario -m 2750 "$data/$directory"
done

# Copy, never change the ownership/permissions of the source.
cp -R -- "$models/." "$data/models/"
chown -R shakecalc:shakescenario "$data/models"
find "$data/models" -type d -exec chmod 2750 {} +
find "$data/models" -type f -exec chmod 0640 {} +

"$app/venv/bin/python" "$stage/deploy/shakescenario/configure.py" \
    --template "$stage/shakelab/engineering/shakescenario/config.json" \
    --output "$etc" --data-root "$data" --default-model "$model" \
    --workers "$workers"
chown root:shakescenario "$etc/server.json" "$etc/webui.json"
chmod 0640 "$etc/server.json" "$etc/webui.json"
# Empty, root-only environment file. Administration stays disabled.
install -o root -g root -m 0600 /dev/null "$etc/admin.env"
printf '%s\n' "shakescenario-deployment-v1" > "$etc/managed-installation"
chmod 0600 "$etc/managed-installation"
printf '%s\n' "$revision" > "$etc/source-revision"
"$app/venv/bin/python" -m pip freeze > "$etc/installed-packages.txt"
install -m 0755 "$stage/deploy/shakescenario/check.py" "$app/check.py"
install -m 0755 "$stage/deploy/shakescenario/maintenance.py" "$app/maintenance.py"

# Validate as the actual service identity, not as root.
cd -- "$data"
runuser -u shakecalc -- "$app/venv/bin/python" -c '
from shakelab.engineering.shakescenario.models import (
    load_server_config, load_model, describe_model,
)
from shakelab.engineering.shakescenario.model_revision import read_model_revision
cfg = load_server_config("/etc/shakescenario/server.json")
root, model = cfg.paths.model_root, cfg.defaults.model_id
load_model(root, model)
describe_model(root, model)
read_model_revision(root, model)
print("Default model validated:", model)
'
runuser -u shakeweb -- env \
    SHAKESCENARIO_WEBUI_CONFIG="$etc/webui.json" \
    "$app/venv/bin/python" -c '
from shakelab.engineering.shakescenario.webui.app import create_app
app = create_app()
assert not app.config["WEBUI_CONFIG"].debug
print("WebUI application factory validated.")
'

for service in shakescenario-server.service shakescenario-webui.service; do
    install -m 0644 "$stage/deploy/shakescenario/$service" "$units/$service"
done
systemd-analyze verify "$units/shakescenario-server.service" \
    "$units/shakescenario-webui.service"
systemctl daemon-reload
if "$start"; then
    systemctl enable --now shakescenario-server.service \
        shakescenario-webui.service
fi
printf '\nInstalled revision %s\n' "$revision"
printf '%s\n' "To enable/start: systemctl enable --now shakescenario-server shakescenario-webui"
printf '%s\n' "After startup: sudo /opt/shakescenario/venv/bin/python /opt/shakescenario/check.py"
