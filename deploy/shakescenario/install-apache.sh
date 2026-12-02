#!/usr/bin/env bash
# Optional Debian/Ubuntu HTTPS reverse proxy. Existing sites are untouched.
set -euo pipefail

usage() {
    echo "Usage: sudo bash deploy/shakescenario/install-apache.sh DOMAIN CERT KEY HTPASSWD"
}

if [[ $# == 1 && ( "$1" == --help || "$1" == -h ) ]]; then
    usage; exit 0
fi
[[ $# == 4 ]] || { usage >&2; exit 2; }
[[ $(id -u) == 0 ]] || { echo "Run as root." >&2; exit 1; }
domain=$1
cert=$2
key=$3
auth=$4
[[ "$domain" =~ ^[A-Za-z0-9]([A-Za-z0-9.-]*[A-Za-z0-9])?$ ]] ||
    { echo "Invalid domain." >&2; exit 2; }
for file in "$cert" "$key" "$auth"; do
    [[ "$file" =~ ^/[A-Za-z0-9_./-]+$ && -f "$file" ]] ||
        { echo "Expected existing absolute file path." >&2; exit 2; }
done
for command in a2enmod a2ensite a2dissite apache2ctl systemctl install; do
    command -v "$command" >/dev/null ||
        { echo "Missing command: $command" >&2; exit 1; }
done

target=/etc/apache2/sites-available/shakescenario.conf
enabled=/etc/apache2/sites-enabled/shakescenario.conf
[[ ! -e "$target" && ! -L "$target" &&
   ! -e "$enabled" && ! -L "$enabled" ]] ||
    { echo "Refusing to replace an existing site." >&2; exit 1; }
here=$(cd -- "$(dirname -- "$0")" && pwd -P)
stage=$(mktemp)
published=false
cleanup() {
    local rc=$?
    rm -f -- "$stage"
    if ((rc != 0)) && "$published"; then
        a2dissite shakescenario.conf >/dev/null 2>&1 || true
        rm -f -- "$target"
    fi
}
trap cleanup EXIT
# Values are restricted to safe characters above.
sed -e "s|@DOMAIN@|$domain|g" \
    -e "s|@CERT@|$cert|g" -e "s|@KEY@|$key|g" \
    -e "s|@AUTH@|$auth|g" "$here/apache-vhost.conf.in" > "$stage"
apache2ctl configtest
a2enmod ssl proxy proxy_http headers auth_basic authn_file
install -m 0644 "$stage" "$target"
published=true
a2ensite shakescenario.conf
apache2ctl configtest
systemctl reload apache2
printf 'HTTPS virtual host enabled: https://%s/\n' "$domain"
