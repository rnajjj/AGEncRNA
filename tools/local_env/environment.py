"""Manage the workspace-local MySQL and Django development processes."""
import argparse
import ctypes
from ctypes import wintypes
from datetime import datetime
import json
import os
from pathlib import Path
import secrets
import socket
import subprocess
import sys
import time
import urllib.request

ENV_DIR = Path(__file__).resolve().parent
WORKSPACE = Path(os.environ["AGENCRNA_ROOT"]).resolve()  # original workspace
RUNTIME = ENV_DIR / "runtime"
LOGS = ENV_DIR / "logs"
MYSQL_HOME = RUNTIME / "mysql-8.4.11-winx64"
MYSQLD = MYSQL_HOME / "bin" / "mysqld.exe"
DATADIR = RUNTIME / "mysql-data"
CONFIG = RUNTIME / "credentials.json"
INI = RUNTIME / "my.ini"
WEB_STATE = RUNTIME / "django-process.json"
PYTHON = ENV_DIR / ".venv" / "Scripts" / "python.exe"


def audit(message):
    stamp = datetime.now().astimezone().isoformat(timespec="seconds")
    with (WORKSPACE / "change.log").open("a", encoding="utf-8") as stream:
        stream.write(f"\n[{stamp}] local_env: {message}\n")


def config():
    return json.loads(CONFIG.read_text(encoding="utf-8"))


def port_open(port):
    with socket.socket() as sock:
        sock.settimeout(0.5)
        return sock.connect_ex(("127.0.0.1", port)) == 0


def connect(admin=False):
    import MySQLdb

    cfg = config()
    return MySQLdb.connect(
        host="127.0.0.1", port=cfg["mysql_port"],
        user="root" if admin else cfg["user"],
        passwd=cfg["root_password"] if admin else cfg["password"],
        db=cfg["database"], charset="utf8mb4", connect_timeout=3,
    )


def database_info():
    connection = connect()
    try:
        with connection.cursor() as cursor:
            cursor.execute("SELECT VERSION(), DATABASE(), @@port, @@datadir")
            version, name, port, directory = cursor.fetchone()
        if Path(directory).resolve() != DATADIR.resolve():
            raise RuntimeError("Refusing to operate on an unexpected MySQL data directory.")
        if name != config()["database"] or port != config()["mysql_port"]:
            raise RuntimeError("Unexpected database identity.")
        return {"version": version, "database": name, "port": port, "datadir": directory}
    finally:
        connection.close()


def process_birth(pid):
    """Identify a Windows process by creation time, guarding against PID reuse."""
    kernel = ctypes.WinDLL("kernel32", use_last_error=True)
    kernel.OpenProcess.argtypes = [wintypes.DWORD, wintypes.BOOL, wintypes.DWORD]
    kernel.OpenProcess.restype = wintypes.HANDLE
    kernel.CloseHandle.argtypes = [wintypes.HANDLE]
    kernel.GetProcessTimes.argtypes = [wintypes.HANDLE] + [ctypes.POINTER(ctypes.c_ulonglong)] * 4
    handle = kernel.OpenProcess(0x1000, False, pid)
    if not handle:
        return None
    try:
        values = [ctypes.c_ulonglong() for _ in range(4)]
        if not kernel.GetProcessTimes(handle, *(ctypes.byref(v) for v in values)):
            return None
        return values[0].value
    finally:
        kernel.CloseHandle(handle)


def background(command, log_name):
    with (LOGS / log_name).open("ab") as output:
        return subprocess.Popen(
            [str(item) for item in command], cwd=WORKSPACE,
            stdin=subprocess.DEVNULL, stdout=output, stderr=subprocess.STDOUT,
            creationflags=subprocess.CREATE_NO_WINDOW,
        )


def prepare():
    if not MYSQLD.is_file():
        raise RuntimeError("Download and extract the verified MySQL archive first.")
    for directory in [RUNTIME, LOGS, RUNTIME / "staticfiles", RUNTIME / "mysql-import"]:
        directory.mkdir(parents=True, exist_ok=True)
    if not CONFIG.exists():
        if DATADIR.exists() and any(DATADIR.iterdir()):
            raise RuntimeError("Existing MySQL data has no credentials file; refusing to reinitialize.")
        cfg = {
            "database": "ncrna_local", "user": "ncrna_app", "mysql_port": 3307,
            "web_port": 8000, "password": secrets.token_hex(32),
            "root_password": secrets.token_hex(32), "django_secret_key": secrets.token_urlsafe(60),
        }
        if port_open(cfg["mysql_port"]) or port_open(cfg["web_port"]):
            raise RuntimeError("Port 3307 or 8000 is occupied; choose unused local ports first.")
        with CONFIG.open("x", encoding="utf-8") as stream:
            json.dump(cfg, stream, indent=2)
        audit("Created independent random database credentials and Django secret in runtime/credentials.json (values omitted).")
    cfg = config()
    if not INI.exists():
        INI.write_text(
            "[mysqld]\n"
            f"basedir={MYSQL_HOME.as_posix()}\n"
            f"datadir={DATADIR.as_posix()}\n"
            f"port={cfg['mysql_port']}\n"
            "bind-address=127.0.0.1\nmysqlx=0\n"
            "character-set-server=utf8mb4\ncollation-server=utf8mb4_0900_ai_ci\n"
            "innodb-buffer-pool-size=256M\n"
            f"secure-file-priv={(RUNTIME / 'mysql-import').as_posix()}\n"
            f"log-error={(LOGS / 'mysql-error.log').as_posix()}\n"
            f"pid-file={(RUNTIME / 'mysql.pid').as_posix()}\n",
            encoding="utf-8",
        )
        audit("Created MySQL my.ini: loopback-only port 3307, mysqlx disabled, utf8mb4, independent data/log/import directories; no Windows service registration.")
    if not (DATADIR / "mysql").exists():
        if DATADIR.exists() and any(DATADIR.iterdir()):
            raise RuntimeError("Nonempty incomplete data directory; refusing to delete or overwrite it.")
        audit("Initializing a new empty MySQL data directory (--initialize-insecure; initialization does not start a listener).")
        with (LOGS / "mysql-initialize.log").open("ab") as output:
            subprocess.run(
                [str(MYSQLD), f"--defaults-file={INI}", "--initialize-insecure"],
                stdout=output, stderr=subprocess.STDOUT, check=True,
            )
        audit("MySQL data directory initialization completed.")


def start_mysql(bootstrap=False):
    cfg = config()
    if port_open(cfg["mysql_port"]):
        database_info()
        return
    args = [MYSQLD, f"--defaults-file={INI}"]
    bootstrap_file = RUNTIME / "bootstrap-private.sql"
    if bootstrap:
        bootstrap_file.write_text(
            f"ALTER USER 'root'@'localhost' IDENTIFIED BY '{cfg['root_password']}';\n"
            f"CREATE DATABASE IF NOT EXISTS `{cfg['database']}` CHARACTER SET utf8mb4 COLLATE utf8mb4_0900_ai_ci;\n"
            f"CREATE USER IF NOT EXISTS '{cfg['user']}'@'127.0.0.1' IDENTIFIED BY '{cfg['password']}';\n"
            f"GRANT ALL PRIVILEGES ON `{cfg['database']}`.* TO '{cfg['user']}'@'127.0.0.1';\n",
            encoding="utf-8",
        )
        args.append(f"--init-file={bootstrap_file}")
    process = background(args, "mysql-process.log")
    audit(f"Started hidden MySQL process PID {process.pid}; bootstrap={bootstrap}; waiting for authenticated readiness.")
    deadline = time.monotonic() + 60
    while time.monotonic() < deadline:
        if process.poll() is not None:
            raise RuntimeError("MySQL exited. Inspect local_env/logs/mysql-error.log.")
        try:
            info = database_info()
            if bootstrap:
                root_connection = connect(admin=True)
                root_connection.close()
                bootstrap_file.unlink()
                (RUNTIME / "mysql-configured.txt").write_text(info["version"], encoding="utf-8")
            audit(f"MySQL authenticated readiness passed: {info['version']}, database={info['database']}, port={info['port']}.")
            if bootstrap:
                audit("Verified root password and removed temporary bootstrap SQL.")
            return
        except Exception:
            time.sleep(0.5)
    raise RuntimeError("MySQL readiness timed out; inspect local logs before retrying.")


def manage(*args):
    audit("Running local-only Django command: " + " ".join(args))
    result = subprocess.run([str(PYTHON), str(ENV_DIR / "manage.py"), *args], cwd=WORKSPACE)
    audit(f"Django {' '.join(args)} exited {result.returncode}.")
    result.check_returncode()


def start_web():
    cfg = config()
    if port_open(cfg["web_port"]):
        if WEB_STATE.exists():
            state = json.loads(WEB_STATE.read_text(encoding="utf-8"))
            if process_birth(state["pid"]) == state["birth"]:
                return
        raise RuntimeError("Web port is occupied by an unrecognized process.")
    process = background(
        [PYTHON, "-u", ENV_DIR / "manage.py", "runserver", f"127.0.0.1:{cfg['web_port']}", "--noreload"],
        "django-server.log",
    )
    audit(f"Started hidden Django development process PID {process.pid}, loopback port {cfg['web_port']}.")
    birth = process_birth(process.pid)
    if birth is None:
        raise RuntimeError(f"Could not record creation time for the new Django process PID {process.pid}.")
    WEB_STATE.write_text(json.dumps({"pid": process.pid, "birth": birth}), encoding="utf-8")
    opener = urllib.request.build_opener(urllib.request.ProxyHandler({}))
    deadline = time.monotonic() + 30
    url = f"http://127.0.0.1:{cfg['web_port']}/agencrna/homepage/"
    while time.monotonic() < deadline:
        if process.poll() is not None:
            raise RuntimeError("Django exited; inspect local_env/logs/django-server.log.")
        try:
            with opener.open(url, timeout=2) as response:
                if response.status == 200:
                    audit("Django homepage HTTP readiness passed (200).")
                    print(url)
                    return
        except OSError:
            time.sleep(0.5)
    raise RuntimeError("Django HTTP readiness timed out.")


def stop():
    if WEB_STATE.exists():
        state = json.loads(WEB_STATE.read_text(encoding="utf-8"))
        if state["birth"] is not None and process_birth(state["pid"]) == state["birth"]:
            subprocess.run(["taskkill", "/PID", str(state["pid"]), "/T", "/F"], check=True)
            audit(f"Stopped owned Django process tree PID {state['pid']} after creation-time identity check.")
        WEB_STATE.unlink()
    cfg = config()
    if port_open(cfg["mysql_port"]):
        database_info()
        connection = connect(admin=True)
        try:
            with connection.cursor() as cursor:
                cursor.execute("SHUTDOWN")
        finally:
            connection.close()
        for _ in range(40):
            if not port_open(cfg["mysql_port"]):
                break
            time.sleep(0.5)
        if port_open(cfg["mysql_port"]):
            raise RuntimeError("MySQL shutdown is still pending.")
        audit("Gracefully stopped the verified workspace-local MySQL instance.")
    print("Local services stopped.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=["setup", "start", "stop", "status"])
    action = parser.parse_args().action
    audit(f"Environment action requested: {action}.")
    if action == "setup":
        prepare()
        start_mysql(bootstrap=not (RUNTIME / "mysql-configured.txt").exists())
        manage("check")
        manage("migrate", "--noinput")
        manage("migrate", "--check")
        start_web()
    elif action == "start":
        start_mysql()
        manage("check")
        start_web()
    elif action == "stop":
        stop()
    else:
        result = database_info()
        result["web_port_open"] = port_open(config()["web_port"])
        print(json.dumps(result, indent=2))
        audit("Status verified: " + json.dumps(result))


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        audit(f"Environment command failed ({type(exc).__name__}); see command output and local_env/logs. Credentials omitted.")
        raise
