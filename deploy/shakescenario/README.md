# ShakeScenario Linux deployment

This recipe installs a **fresh** instance on Debian/Ubuntu or another
Linux system with systemd. The optional Apache helper targets
Debian/Ubuntu. The calculation server, WebUI and client use the same
installed ShakeLab revision. Existing installations are not migrated,
overwritten or removed by the installer. Use a disposable VM first.

## Layout

| Path | Purpose |
| --- | --- |
| /opt/shakescenario/venv | Root-owned installed Python environment |
| /etc/shakescenario/server.json | Calculation configuration |
| /etc/shakescenario/webui.json | WebUI configuration |
| /etc/shakescenario/admin.env | Optional root-only secret |
| /etc/shakescenario/source-revision | Installed Git commit |
| /etc/shakescenario/managed-installation | Root-owned uninstall marker |
| /etc/shakescenario/installed-packages.txt | Installed package versions |
| /var/lib/shakescenario/db | SQLite registry |
| /var/lib/shakescenario/models | Model bundles |
| /var/lib/shakescenario/runs | Scenario requests and results |

The calculation service runs as shakecalc and owns the shared data
root. The WebUI runs as shakeweb with group read access, additionally
enforced by a read-only systemd filesystem view. The TCP calculation
service binds only to 127.0.0.1:6000; Gunicorn binds to 127.0.0.1:8000.
Only a protected reverse proxy should be exposed.

## Fresh installation

Prepare a trusted, clean checkout of the intended ShakeLab commit and
a directory containing installed model bundles. The selected default
model must already exist and pass scientific loading. The installer
copies the model directory; it does not change the original. Symlinks
and special files are rejected. Absolute provider resources outside
the data root are not made portable or copied by the installer.
In particular, systemd ProtectHome restricts paths in user homes.

Install OS prerequisites (example on Debian/Ubuntu with Python >= 3.10):

```sh
sudo apt install python3 python3-venv python3-pip git
```

Ubuntu 20.04's default Python 3.8 is insufficient. Supply an already
installed supported interpreter with --python /absolute/path/python3.12
or use a newer distribution. A package index or prepared pip cache
with all dependencies is required. Only run this script on a trusted
checkout: installation builds and installs Python packages as root.

```sh
sudo bash deploy/shakescenario/install.sh \
    --models-dir /path/to/models --default-model nei
```

Add --start to enable and start both units immediately after install,
or inspect the generated configurations and start manually:

```sh
sudo systemctl enable --now shakescenario-server shakescenario-webui
sudo systemctl status shakescenario-server shakescenario-webui
sudo /opt/shakescenario/venv/bin/python /opt/shakescenario/check.py
```

The smoke check is read-only. It verifies TCP, default model inspection,
HTTP service status, matching data roots, registry access and model
listing. It is not a scientific scenario execution. If startup is
still in progress, retry after both services are active.

The installer refuses existing fixed paths or service accounts. A failed
installation can leave partial new files/accounts; inspect the error and
clean up only the resources created by that attempt before retrying.
No automatic destructive rollback is attempted.

## Apache HTTPS (optional)

Gunicorn serves the application at the URL root; subpath deployment
is not supported. Use a dedicated hostname with an existing valid TLS
certificate/key and a password file accessible to Apache, but not
publicly served. Obtain and renew certificates using your site's
normal procedures. Do not expose port 6000 or 8000 externally.

```sh
sudo apt install apache2 apache2-utils
sudo htpasswd -c /etc/apache2/shakescenario.htpasswd operator
sudo chown root:www-data /etc/apache2/shakescenario.htpasswd
sudo chmod 640 /etc/apache2/shakescenario.htpasswd

sudo bash deploy/shakescenario/install-apache.sh \
    scenario.example.org /path/to/fullchain.pem /path/to/privkey.pem \
    /etc/apache2/shakescenario.htpasswd
```

Replace the example hostname and certificate paths. Use htpasswd
without -c when adding subsequent users. The helper enables needed
modules and a new site, checks configuration before reload, and
disables/removes only its own new site on failure. Review existing
virtual hosts first; it does not resolve overlapping hostnames.
No plain-HTTP site, firewall changes, certificate issuance or
certificate renewal is configured. The HTTPS site authenticates all
routes, including ordinary submission and deletion. It overwrites
forwarded scheme headers; Gunicorn trusts the loopback proxy only.
Restrict other local access to these ports to trusted users.

## Model administration

Disabled by default. To enable it, generate a random secret and edit
/etc/shakescenario/admin.env as root (mode 0600). The file contains
one assignment:

```text
SHAKESCENARIO_MODEL_ADMIN_TOKEN=<random-secret-at-least-32-characters>
```

Drain all active/queued jobs before restarting the calculation
service. Restart both services to load the same secret. Do not log
the credential header or put the token in command-line arguments.
The CLI prompts for the token if not provided through the environment.
The application-level token is separate from Apache authentication.
The model importer currently supports trusted GMPE-only ZIP bundles.

## Operational checks

```sh
sudo journalctl -u shakescenario-server -u shakescenario-webui -n 100
/opt/shakescenario/venv/bin/shakeclient ping &&
/opt/shakescenario/venv/bin/shakeclient models list &&
/opt/shakescenario/venv/bin/shakeclient models inspect nei
```

Check authenticated HTTPS access in a browser. Test the actual
configured model(s) using an appropriate event and source parameters,
including product-backed scenarios where configured. Confirm the
job reaches completed, the aggregate counts and damage map are
available, and JSON/CSV/GeoJSON downloads correspond to the same run.
Check the model revision and geometry snapshot. Verify an invalid
scenario is rejected without creating a job, and an unauthorized
administrative request is denied. Use only a disposable model ID for
import/archive/restore tests.

Before restarting/upgrading, drain jobs; the current server does not
automatically resume queued/running jobs after an interruption.
A forced stop or failure can leave stale active registry entries.
Do not start a second calculation process against the same registry.
Back up configuration, models, runs and the SQLite registry together
while the services are stopped (or use an appropriate consistent
SQLite backup). Preserve the recorded installed revision and package
versions; these records are not a fully locked dependency set.
Upgrades, rollback, migration of an existing instance and production
performance testing require a separate operational procedure.
No real-model scenario is submitted automatically.


## Development regression checks

Run from the repository root without root privileges:

```sh
python -m pytest -q tests/engineering/shakescenario/test_deployment.py &&
python -m pytest -q &&
node --test tests/engineering/shakescenario/webui/*.cjs
```

These tests check generated configuration with the existing parsers,
input validation, non-overwriting behavior, Bash syntax/help and
static agreement between unit and reverse-proxy settings. They do
not install services, modify the host or validate actual systemd
sandboxing and Apache behavior.


## Offline recovery of interrupted jobs

The server does not automatically resume calculations. Stop both
services and prevent all local/manual server processes or concurrent
starts during maintenance. Back up the database and run directory.
Preview the interrupted jobs, then explicitly mark them failed:

```sh
sudo systemctl stop shakescenario-webui shakescenario-server &&
sudo -u shakecalc /opt/shakescenario/venv/bin/python \
    /opt/shakescenario/maintenance.py recover
```

```sh
sudo -u shakecalc /opt/shakescenario/venv/bin/python \
    /opt/shakescenario/maintenance.py recover --apply
```

Recovery updates only queued/running registry records in one SQLite
transaction, with a diagnostic and end timestamp. It is idempotent.
It never deletes or overwrites run artifacts, reruns calculations or
changes terminal jobs. The registry remains authoritative when online;
the filesystem-only view may still show the last manifest status.
Maintenance refuses a registry path that differs from the managed
server configuration. The systemd checks do not detect a manually launched calculation
process; exclusive maintenance is the administrator's responsibility.

## Uninstallation

Drain jobs and prevent new submissions. From a matching trusted checkout:

```sh
sudo bash deploy/shakescenario/uninstall.sh --dry-run
sudo bash deploy/shakescenario/uninstall.sh
```

Use --yes only for an explicitly authorized unattended removal.
The uninstaller refuses active jobs, unrecognized installations,
modified units, unit overrides and nested application mounts.
It stops/disables the two managed services, removes their units and
the application virtualenv, and disables/removes the Apache site
only if it carries the deployment marker. It retains all persistent
data, configuration, credentials and service accounts, as well as
certificates, password files, OS packages and Apache modules.
No recursive deletion of the data root is offered.

Installations created before the managed-installation marker was
introduced require manual review; the script will refuse them.
The current installer is fresh-only and will not reinstall over
retained state. For a fresh reinstall, back up/move the retained
state and have an administrator remove the dedicated accounts and
group after verifying ownership and absence of other uses.
Reinstallation using existing state is not automated.

```sh
python -m pytest -q &&
node --test tests/engineering/shakescenario/webui/*.cjs &&
echo "ALL CHECKS PASSED"
```
