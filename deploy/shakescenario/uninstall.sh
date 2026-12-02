#!/usr/bin/env bash
# Remove only the managed application and service units; preserve state.
set -euo pipefail

usage() {
    cat <<'EOF'
Usage: sudo bash deploy/shakescenario/uninstall.sh [--dry-run | --yes]

Removes the managed virtualenv, service units and (if managed) Apache
site. Retains /etc/shakescenario, /var/lib/shakescenario, service
accounts, certificates, password files and OS packages.
Drain all jobs and prevent new submissions first.
--dry-run shows the plan without changing anything.
--yes confirms the removal without an interactive prompt.
EOF
}

dry=false
yes=false
while (($#)); do
    case "$1" in
        -h|--help) usage; exit 0 ;;
        --dry-run) dry=true ;;
        --yes) yes=true ;;
        *) usage >&2; exit 2 ;;
    esac
    shift
done
die() { printf '%s\n' "$*" >&2; exit 1; }
[[ $(id -u) == 0 ]] || die "Run as root."
[[ -d /run/systemd/system ]] || die "A running systemd is required."

app=/opt/shakescenario
etc=/etc/shakescenario
data=/var/lib/shakescenario
units=/etc/systemd/system
site=/etc/apache2/sites-available/shakescenario.conf
enabled=/etc/apache2/sites-enabled/shakescenario.conf
here=$(cd -- "$(dirname -- "$0")" && pwd -P)
marker="$etc/managed-installation"
for dir in "$app" "$etc" "$data"; do
    [[ ! -L "$dir" ]] || die "Refusing symbolic-link directory: $dir"
done
[[ -f "$marker" && ! -L "$marker" && $(stat -c '%u' "$marker") == 0 &&
   $(cat "$marker") == "shakescenario-deployment-v1" ]] ||
    die "No recognized managed installation; refusing removal."

# Only remove installed units that match this recipe. Do not remove
# customized or unrelated files silently.
services=(shakescenario-webui.service shakescenario-server.service)
for service in "${services[@]}"; do
    path="$units/$service"
    if [[ -e "$path" || -L "$path" ]]; then
        [[ -f "$path" && ! -L "$path" ]] &&
            cmp -s "$path" "$here/$service" ||
            die "Modified service unit: $path; review manually."
    fi
    # Inspect effective systemd configuration, including runtime drop-ins.
    state=$(systemctl show --property=LoadState --value "$service")
    if [[ "$state" != not-found ]]; then
        fragment=$(systemctl show --property=FragmentPath --value "$service")
        dropins=$(systemctl show --property=DropInPaths --value "$service")
        [[ "$fragment" == "$path" && -z "$dropins" ]] ||
            die "Unexpected unit or overrides for $service; review manually."
    fi
done

remove_site=false
if [[ -e "$site" || -L "$site" ]]; then
    if [[ -f "$site" && ! -L "$site" ]] &&
            grep -Fxq '# Managed by ShakeScenario deployment v1.' "$site"; then
        [[ ! -e "$enabled" && ! -L "$enabled" ]] ||
            [[ -L "$enabled" && $(realpath -- "$enabled") == "$site" ]] ||
            die "Unexpected enabled Apache site path."
        remove_site=true
    else
        printf '%s\n' "Existing unmanaged Apache site will be retained."
    fi
fi

if [[ -e "$app" ]]; then
    [[ -d "$app" && $(stat -c '%u' "$app") == 0 ]] ||
        die "Unexpected application directory ownership."
    # Refuse nested mounts, so recursive removal cannot cross into data.
    mounts=$(findmnt -rn -o TARGET) ||
        die "Cannot verify mounted filesystems."
    if printf '%s\n' "$mounts" | awk -v root="$app" \
        '$0 == root || index($0, root "/") == 1 {found=1}
         END {exit !found}'; then
        die "Mounted filesystem at or below $app; unmount first."
    fi
fi

printf '%s\n' "Remove managed service units and $app."
if "$remove_site"; then printf '%s\n' "Remove managed Apache site."; fi
printf '%s\n' "Preserve $etc, $data, service accounts and shared packages."
if "$dry"; then exit 0; fi
if ! "$yes"; then
    read -r -p "Type uninstall to continue: " reply
    [[ "$reply" == uninstall ]] || die "Canceled."
fi

# Check before stopping services, then check again after they stop.
# The operator must prevent concurrent submissions during maintenance.
python=python3
if [[ -x "$app/venv/bin/python" ]]; then
    python="$app/venv/bin/python"
fi
"$python" "$here/maintenance.py" check-idle
for service in "${services[@]}"; do
    path="$units/$service"
    if [[ -f "$path" ]]; then
        systemctl stop "$service"
        systemctl disable "$service"
        state=$(systemctl show --property=ActiveState --value "$service")
        [[ "$state" == inactive || "$state" == failed ]] ||
            die "Service did not stop: $service"
    fi
done
"$python" "$here/maintenance.py" check-idle

if "$remove_site"; then
    a2dissite shakescenario.conf
    apache2ctl configtest
    if systemctl is-active --quiet apache2; then
        systemctl reload apache2
    fi
    rm -f -- "$site"
fi
for service in "${services[@]}"; do
    rm -f -- "$units/$service"
done
systemctl daemon-reload
# Only this fixed, installer-owned application directory is deleted.
rm -rf -- "$app"
printf '%s\n' "ShakeScenario software removed; persistent state retained."
