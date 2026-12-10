# Local development environment

This is an independent test environment for the website migration. The existing deployed settings.py, the old venv, the research results and the official database were not modified.

## Components

- Python 3.12.3, virtual environment in `.venv/`; dependencies installed from the original project `requirements.txt`, with actual versions in `requirements-installed.txt`.
- MySQL Community Server 8.4.11, from the official ZIP extracted to `runtime/mysql-8.4.11-winx64/`, not registered as a system service.
- Database address `127.0.0.1:3307`, database name `ncrna_local`, application user `ncrna_app`.
- Website address: <http://127.0.0.1:8000/agencrna/homepage/>.
- The MySQL data directory is `runtime/mysql-data/`. The random password and the local Django secret key are in `runtime/credentials.json`; do not upload or publish it.

The local database has imported 607,079 cells, plus 19 candidate associations, 3,800 partners and 53,006 enrichment records. The candidate list, details and 38 original images are integrated, and the page statistics come from the current database. For current usage and verification commands see [CURRENT_RELEASE.md](CURRENT_RELEASE.md); IMPORT_PREVIEW.md is kept as a historical record of the early preview stage. Page dependencies were changed to same-origin resources; cross-region access of the official domain still needs to be tested after deployment.

## Start and stop

Open PowerShell in `<AGENCRNA_ROOT>`:

```powershell
# Start MySQL and Django (runs in the background, listens only on this machine)
powershell -NoProfile -ExecutionPolicy Bypass -File .\local_env\start.ps1

# Check status
.\local_env\.venv\Scripts\python.exe .\local_env\environment.py status

# Stop Django and MySQL of this environment; database files are not deleted
powershell -NoProfile -ExecutionPolicy Bypass -File .\local_env\stop.ps1
```

After the computer restarts, run the start command again. The start script does not open a browser automatically. If a port is occupied by another program, the script reports an error and does not stop other services. The credentials file, the database directory and my.ini must be kept as one set of environment.

## Django commands and verification

Always use the `manage.py` in this directory; it fixes the selection of `local_settings`, ensuring that the local test database is the one operated on.
This entry point also sets the console log to UTF-8 and disables bytecode cache writing, to avoid Chinese diagnostics causing interface errors or rewriting the `.pyc` files tracked by the original repository.

```powershell
.\local_env\.venv\Scripts\python.exe .\local_env\manage.py check
.\local_env\.venv\Scripts\python.exe .\local_env\manage.py migrate
.\local_env\.venv\Scripts\python.exe .\local_env\verify.py
```

`verify.py` checks dependencies, migration state, database identity, Chinese read/write in a temporary table, and the HTTP status of pages/APIs/local static files; it does not write research data.

## Logs

- All setup and start/stop operations are appended to `change.log` in the workspace root, without recording passwords.
- MySQL: `logs/mysql-error.log`.
- Django: `logs/django-server.log`.
- Latest acceptance report: `logs/verification.json`.
- The runtime directory, credentials, installation packages, virtual environment and logs are listed in `.gitignore` in this directory.

## Download sources

- Official download page: <https://dev.mysql.com/downloads/mysql/8.4.html>
- Installation package: <https://cdn.mysql.com/Downloads/MySQL-8.4/mysql-8.4.11-winx64.zip>
- Officially listed MD5: `2e833921898a9a030ea6bfe81bd811bc`, checked after download.
- Python packages were downloaded from <https://pypi.org/simple>.

This environment is used to reproduce the existing website and for migration testing. Before official deployment, the supported framework versions and the deployment configuration should be checked separately.
