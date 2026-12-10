# AgeNcRNA SQLite standalone release 1.0.0

This directory contains the website code, the prebuilt read-only SQLite database, web static assets and offline Python dependencies. After extraction it runs independently, with no need for MySQL, the original project directory or network downloads.

## System requirements

- Windows or Linux, 64-bit Python 3.12 (the environment verified in this release); the launcher also accepts Python 3.13, and other versions are explicitly rejected.
- Python itself is not bundled. Before first use, install a Python that includes `venv` / `ensurepip`; some Linux distributions may need the corresponding `python3.12-venv` system package.
- The extraction directory must be writable; keep enough space for `.runtime/environments/` and logs. Directories containing spaces or Chinese characters are supported.

## Windows

Extract the complete ZIP and open PowerShell in the release directory:

```powershell
python launch.py check
python launch.py start
python launch.py status
python launch.py stop
```

You can also double-click `start.bat`: it first checks the Python on PATH, then the Python 3.12/3.13 registered with the Windows launcher. If Python is registered only with the launcher, use `py -3.12 launch.py start` or `py -3.13 launch.py start`.

## Linux

```sh
python3.12 launch.py check
sh start.sh
python3.12 launch.py status
python3.12 launch.py stop
```

`start.sh` uses `python3` by default; specify the interpreter with `PYTHON=python3.12 sh start.sh`.

After a successful start, visit <http://127.0.0.1:8001/agencrna/homepage/>. It runs in the background by default and does not open a browser automatically; add `--browser` if needed. Closing the terminal does not stop the service; use `launch.py stop` to stop it. Windows child processes do not open extra console windows.

To change the port: `python launch.py start --port 8002`. If the port is occupied, the launcher reports an error and does not stop the program occupying it. Only one instance runs per directory; if already running, `start` returns the existing address. Stop first, then change the port.

## Offline operation and integrity

On first start a private environment is created automatically under `.runtime/environments/<environment-id>/`, installed with hash-checked `pip --no-index` from `wheels/` and `requirements.lock`. The environment ID is determined jointly by the release directory, the Python interpreter and the dependency lock file, and later starts reuse that environment. There is no need to activate the virtual environment, and the packages of the system Python are not modified.

Both `check` and start verify `checksums.sha256`, detecting missing files, modified files and extra files not listed in the release manifest; `check` also checks SQLite integrity, foreign keys and read-only connections. Checksums are for detecting transfer or file changes and cannot replace a trusted source or a digital signature.

`.runtime/config.json` generates a random secret key on first start; `.runtime/server.json` stores the private control credentials and process identity; logs are in `.runtime/logs/server.log`. These files are not included in the release ZIP. Do not publish or share a running `.runtime`. `status` / `stop` verify the directory, the operating-system process birth identifier and the local control credentials; the stop operation is carried out only by the authenticated service process itself, and no forced-kill signal is sent to the recorded PID.

## Moving or copying

Stop the service first, then copy the complete release directory to the new location; re-extracting the ZIP is recommended. Do not copy only the database or the entry scripts. When started at the new location, the launcher detects the change of original path/interpreter and reinstalls offline into a new environment-ID directory; the old environment is left as it was and does not need to be renamed or deleted, so this also works on file systems that restrict directory renaming. [Python virtual environments themselves do not support being moved directly](https://docs.python.org/3.12/library/venv.html). Once the old location is no longer used, you can clean up the corresponding old environment directory yourself; the transfer ZIP itself does not carry these runtime directories.

The release payload is in directories such as `app/`, `data/`, `static/` and `wheels/`; at run time files are written only to `.runtime/`. The database is opened through the SQLite `mode=ro` URI, and startup performs no migration or import. Ordinary pages, APIs, CSV downloads and the original images all come from the release package; when the expression matrix is not provided, the original unavailable notice is retained.

## LAN and public-internet boundaries

By default it listens only on `127.0.0.1:8001`, independent of port 8000 of the original MySQL website. To provide access on a trusted LAN, explicitly set both the allowed hosts and the listen address, for example in PowerShell:

```powershell
$env:AGENCRNA_ALLOWED_HOSTS = '127.0.0.1 localhost 192.168.1.20'
python launch.py start --host 0.0.0.0 --port 8001
```

On Linux you can use `AGENCRNA_ALLOWED_HOSTS='127.0.0.1 localhost 192.168.1.20' python3.12 launch.py start --host 0.0.0.0`. Replace with the actual IP or domain name; wildcard hosts are not supported. The control interface is always bound only to the local loopback address.

This package keeps the pinned environment of Django 5.1.7 / Waitress 3.0.2 / WhiteNoise 6.12.0 for offline browsing and comparison with the original site. It has not been hardened or version-upgrade verified for public internet deployment. Public release requires a separate assessment of supported dependency versions, an HTTPS reverse proxy and access restrictions; this launcher does not configure such infrastructure automatically.

## Troubleshooting

- `Checksum mismatch` / `Missing`: re-extract the complete trusted ZIP; do not skip verification.
- Installation failure: confirm the Python version, that `venv`/`ensurepip` are available, that `wheels/` is complete and that the directory is writable; packages are not fetched from the network automatically.
- Startup failure: check `.runtime/logs/server.log`. The exit codes of `status` are 0 when running, 3 when stopped, 1 for error.
- When the process or the local control interface cannot be verified, the launcher refuses to forcibly stop other processes; check the logs and process identity first.
