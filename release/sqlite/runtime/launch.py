#!/usr/bin/env python3
"""Offline, relocatable AgeNcRNA launcher. Only .runtime is mutable."""
from __future__ import annotations

import argparse
from contextlib import closing, contextmanager
import hashlib
import hmac
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
import json
import os
from pathlib import Path, PurePosixPath
import secrets
import socket
import sqlite3
import subprocess
import sys
import threading
import time
from urllib.request import ProxyHandler, Request, build_opener
import uuid
import venv

sys.dont_write_bytecode = True
ROOT = Path(__file__).resolve().parent
# Private control traffic must never be sent through inherited HTTP proxies.
urlopen = build_opener(ProxyHandler({})).open
REQUIRED_PAYLOAD = frozenset({
    'launch.py', 'manage.py', 'app/config/settings.py', 'app/config/urls.py',
    'app/config/wsgi.py', 'data/atlas.sqlite3', 'data/sample_sources.csv',
    'requirements.lock', 'manifest.json',
})


class ReleaseError(RuntimeError):
    pass


def database_uri(path):
    return Path(path).resolve().as_uri() + '?mode=ro'


def digest(path):
    with Path(path).open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def mutable_path(path):
    return '.runtime' in path.parts or '__pycache__' in path.parts or path.suffix == '.pyc'


def verify_payload(root):
    root = Path(root).resolve()
    index = root / 'checksums.sha256'
    if not index.is_file():
        raise ReleaseError('Missing checksums.sha256; use the complete release archive.')
    expected = {}
    for line in index.read_text(encoding='utf-8-sig').splitlines():
        if not line.strip():
            continue
        try:
            sha, name = line.split('  ', 1)
        except ValueError as exc:
            raise ReleaseError('Malformed checksum entry.') from exc
        relative = PurePosixPath(name)
        if (len(sha) != 64 or any(c not in '0123456789abcdef' for c in sha)
                or '\\' in name or ':' in name or relative.is_absolute()
                or '..' in relative.parts or mutable_path(relative)
                or name == 'checksums.sha256' or name in expected):
            raise ReleaseError(f'Unsafe or duplicate checksum entry: {name}')
        target = root / Path(relative)
        if not target.resolve().is_relative_to(root) or not target.is_file():
            raise ReleaseError(f'Missing or unsafe payload file: {name}')
        if digest(target) != sha:
            raise ReleaseError(f'Checksum mismatch: {name}')
        expected[name] = sha
    missing = REQUIRED_PAYLOAD - expected.keys()
    if missing:
        raise ReleaseError('Missing required payload checksums: ' + ', '.join(sorted(missing)))
    actual = {p.relative_to(root).as_posix() for p in root.rglob('*')
              if p.is_file() and not mutable_path(p.relative_to(root)) and p != index}
    if actual - expected.keys():
        raise ReleaseError('Unlisted payload files: ' + ', '.join(sorted(actual - expected.keys())))
    return len(expected)


def write_json(path, value):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + '.' + uuid.uuid4().hex + '.tmp')
    with temporary.open('x', encoding='utf-8') as stream:
        if os.name != 'nt':
            os.chmod(temporary, 0o600)
        json.dump(value, stream, ensure_ascii=False, indent=2)
        stream.write('\n')
    os.replace(temporary, path)


def read_json(path):
    try:
        return json.loads(Path(path).read_text(encoding='utf-8'))
    except (OSError, ValueError):
        return None


def ensure_config(root):
    runtime = Path(root) / '.runtime'
    runtime.mkdir(parents=True, exist_ok=True)
    if runtime.is_symlink() or runtime.resolve().parent != Path(root).resolve():
        raise ReleaseError('.runtime must be a real directory inside this release.')
    if os.name != 'nt':
        os.chmod(runtime, 0o700)
    path = runtime / 'config.json'
    if path.exists():
        config = read_json(path)
        if not config or not isinstance(config.get('secret_key'), str) or len(config['secret_key']) < 50:
            raise ReleaseError('Invalid .runtime/config.json; restore or regenerate it while stopped.')
        return config
    config = {'secret_key': secrets.token_urlsafe(64), 'allowed_hosts': ['localhost', '127.0.0.1', '[::1]']}
    write_json(path, config)
    return config


def process_identity(pid):
    """Return OS birth identity; no signal is ever sent to a recorded PID."""
    try:
        pid = int(pid)
        if pid <= 0:
            return None
        if os.name == 'nt':
            import ctypes
            from ctypes import wintypes
            kernel = ctypes.WinDLL('kernel32', use_last_error=True)
            kernel.OpenProcess.argtypes = [wintypes.DWORD, wintypes.BOOL, wintypes.DWORD]
            kernel.OpenProcess.restype = wintypes.HANDLE
            kernel.GetProcessTimes.argtypes = [wintypes.HANDLE] + [ctypes.POINTER(wintypes.FILETIME)] * 4
            kernel.GetProcessTimes.restype = wintypes.BOOL
            kernel.GetExitCodeProcess.argtypes = [wintypes.HANDLE, ctypes.POINTER(wintypes.DWORD)]
            kernel.CloseHandle.argtypes = [wintypes.HANDLE]
            handle = kernel.OpenProcess(0x1000, False, pid)
            if not handle:
                return None
            try:
                code = wintypes.DWORD()
                if not kernel.GetExitCodeProcess(handle, ctypes.byref(code)) or code.value != 259:
                    return None
                times = [wintypes.FILETIME() for _ in range(4)]
                if not kernel.GetProcessTimes(handle, *(ctypes.byref(item) for item in times)):
                    return None
                return str((times[0].dwHighDateTime << 32) | times[0].dwLowDateTime)
            finally:
                kernel.CloseHandle(handle)
        stat = Path(f'/proc/{pid}/stat').read_text()
        fields = stat[stat.rfind(')') + 2:].split()
        if fields[0] == 'Z':
            return None
        boot = Path('/proc/sys/kernel/random/boot_id').read_text().strip()
        return boot + ':' + fields[19]
    except (OSError, ValueError, IndexError, TypeError):
        return None


def state_is_owned(root, state):
    return bool(isinstance(state, dict) and state.get('root') == str(Path(root).resolve())
                and state.get('birth') and process_identity(state.get('pid')) == state['birth'])


def control_request(root, state, action):
    if not state_is_owned(root, state):
        raise ReleaseError('State does not identify this release process; no process was stopped.')
    try:
        port = int(state['control_port'])
        if not 1 <= port <= 65535:
            raise ValueError('invalid port')
        request = Request(f'http://127.0.0.1:{port}/{action}', data=b'' if action == 'stop' else None,
                          headers={'Authorization': 'Bearer ' + state['token']})
        with urlopen(request, timeout=3) as response:
            reply = json.load(response)
        if reply.get('pid') != state['pid'] or reply.get('root') != state['root'] or reply.get('birth') != state['birth']:
            raise ValueError('control identity mismatch')
        return reply
    except (OSError, ValueError, KeyError) as exc:
        raise ReleaseError(f'Unable to verify local control endpoint: {exc}') from exc


@contextmanager
def operation_lock(root):
    path = Path(root) / '.runtime' / 'operation.lock'
    identity = {'pid': os.getpid(), 'birth': process_identity(os.getpid()), 'root': str(Path(root).resolve())}
    try:
        descriptor = os.open(path, os.O_CREAT | os.O_EXCL | os.O_WRONLY, 0o600)
    except FileExistsError:
        previous = read_json(path)
        if previous is None or state_is_owned(root, previous):
            raise ReleaseError('Another launcher operation is active (or lock is invalid).')
        path.unlink()
        descriptor = os.open(path, os.O_CREAT | os.O_EXCL | os.O_WRONLY, 0o600)
    with os.fdopen(descriptor, 'w', encoding='utf-8') as stream:
        json.dump(identity, stream)
    try:
        yield
    finally:
        if read_json(path) == identity:
            path.unlink(missing_ok=True)


def environment_marker(root):
    return {'root': str(Path(root).resolve()), 'python': str(Path(sys.executable).resolve()),
            'version': list(sys.version_info[:2]),
            'lock_sha256': digest(Path(root) / 'requirements.lock') if (Path(root) / 'requirements.lock').exists() else None}


def environment_directory(root):
    root = Path(root).resolve()
    base = root / '.runtime' / 'environments'
    fingerprint = hashlib.sha256(json.dumps(environment_marker(root), sort_keys=True).encode('utf-8')).hexdigest()[:16]
    env = base / fingerprint
    if base.is_symlink() or not base.resolve().is_relative_to(root) or env.is_symlink() or env.resolve().parent != base.resolve():
        raise ReleaseError('Environment path must stay inside this release .runtime/environments.')
    return env


def environment_python(root):
    env = environment_directory(root)
    return env / ('Scripts/python.exe' if os.name == 'nt' else 'bin/python')


def environment_matches(root):
    marker = environment_directory(root) / '.agencrna-environment.json'
    return environment_python(root).is_file() and read_json(marker) == environment_marker(root)


def install_command(python, root):
    return [str(python), '-I', '-X', 'utf8', '-m', 'pip', '--isolated', '--disable-pip-version-check',
            'install', '--no-index', '--no-cache-dir', '--require-hashes',
            '--find-links', str(Path(root) / 'wheels'), '-r', str(Path(root) / 'requirements.lock')]


def ensure_environment(root):
    if environment_matches(root):
        return environment_python(root)
    env = environment_directory(root)
    # A changed location/interpreter/lock gets its own directory. Existing
    # environments remain untouched, including on filesystems denying rename.
    env.parent.mkdir(parents=True, exist_ok=True)
    print('Creating private environment and installing bundled wheels offline ...', flush=True)
    venv.EnvBuilder(with_pip=True).create(env)
    subprocess.run(install_command(environment_python(root), root), check=True, cwd=root)
    write_json(env / '.agencrna-environment.json', environment_marker(root))
    return environment_python(root)


def require_free_port(host, port):
    try:
        addresses = socket.getaddrinfo(host, port, type=socket.SOCK_STREAM)
        family, kind, protocol, _, address = addresses[0]
        with socket.socket(family, kind, protocol) as probe:
            if os.name == 'nt':
                probe.setsockopt(socket.SOL_SOCKET, socket.SO_EXCLUSIVEADDRUSE, 1)
            else:
                # Match Waitress on POSIX: closed connections in TIME_WAIT
                # must not prevent restarting, but active listeners still do.
                probe.setsockopt(socket.SOL_SOCKET, socket.SO_REUSEADDR, 1)
            probe.bind(address)
    except OSError as exc:
        raise ReleaseError(f'Cannot bind {host}:{port}: {exc}. Choose another --port.') from exc


def clean_environment():
    env = dict(os.environ)
    for key in ('PYTHONPATH', 'PYTHONHOME', 'DJANGO_SETTINGS_MODULE'):
        env.pop(key, None)
    env['PYTHONDONTWRITEBYTECODE'] = '1'
    env['PYTHONUTF8'] = '1'
    return env


def check_database(root):
    with closing(sqlite3.connect(database_uri(Path(root) / 'data' / 'atlas.sqlite3'), uri=True)) as connection:
        if connection.execute('PRAGMA quick_check').fetchone() != ('ok',):
            raise ReleaseError('SQLite quick_check failed.')
        if connection.execute('PRAGMA foreign_key_check').fetchone() is not None:
            raise ReleaseError('SQLite foreign key check failed.')
        try:
            connection.execute('CREATE TABLE __agencrna_readonly_probe (id INTEGER)')
        except sqlite3.OperationalError as exc:
            if 'readonly' not in str(exc).lower():
                raise ReleaseError(f'Unexpected read-only probe result: {exc}') from exc
        else:
            raise ReleaseError('Database did not enforce read-only mode.')


def start(root, args):
    ensure_config(root)
    with operation_lock(root):
        state = read_json(root / '.runtime' / 'server.json')
        if state_is_owned(root, state):
            control_request(root, state, 'status')
            print(json.dumps(state_summary(state), indent=2))
            return
        require_free_port(args.host, args.port)
        count = verify_payload(root)
        check_database(root)
        python = ensure_environment(root)
        logdir = root / '.runtime' / 'logs'
        logdir.mkdir(parents=True, exist_ok=True)
        command = [str(python), '-I', '-B', str(root / 'launch.py'), 'serve', '--host', args.host, '--port', str(args.port)]
        options = {'cwd': root, 'env': clean_environment(), 'stdin': subprocess.DEVNULL}
        if os.name == 'nt':
            options['creationflags'] = subprocess.CREATE_NO_WINDOW | subprocess.CREATE_NEW_PROCESS_GROUP
        else:
            options['start_new_session'] = True
        with (logdir / 'server.log').open('ab') as log:
            child = subprocess.Popen(command, stdout=log, stderr=subprocess.STDOUT, **options)
        deadline = time.monotonic() + 90
        while time.monotonic() < deadline:
            state = read_json(root / '.runtime' / 'server.json')
            if state_is_owned(root, state):
                try:
                    control_request(root, state, 'status')
                    print(f'Verified {count} payload files. Running: {state["url"]}')
                    if args.browser:
                        import webbrowser
                        webbrowser.open(state['url'])
                    return
                except ReleaseError:
                    pass
            if child.poll() is not None:
                raise ReleaseError(f'Server exited ({child.returncode}); see {logdir / "server.log"}')
            time.sleep(0.25)
        raise ReleaseError(f'Startup timed out; inspect {logdir / "server.log"} and run status.')


def state_summary(state):
    return {key: state[key] for key in ('pid', 'root', 'host', 'port', 'url')}


def status(root):
    state = read_json(root / '.runtime' / 'server.json')
    if not state_is_owned(root, state):
        print('Stopped (no verified process for this release).')
        return 3
    control_request(root, state, 'status')
    print(json.dumps({'status': 'running', **state_summary(state)}, ensure_ascii=False, indent=2))
    return 0


def stop(root):
    if not (root / '.runtime').exists():
        print('Already stopped.')
        return
    with operation_lock(root):
        state = read_json(root / '.runtime' / 'server.json')
        if not state_is_owned(root, state):
            print('Already stopped; no process was signalled.')
            return
        control_request(root, state, 'stop')
        deadline = time.monotonic() + 20
        while state_is_owned(root, state) and time.monotonic() < deadline:
            time.sleep(0.2)
        if state_is_owned(root, state):
            raise ReleaseError('Service has not finished shutdown; no forced PID termination was attempted.')
        if read_json(root / '.runtime' / 'server.json') == state:
            (root / '.runtime' / 'server.json').unlink(missing_ok=True)
        print('Stopped.')


def serve(root, args):
    verify_payload(root)
    ensure_config(root)
    sys.path.insert(0, str(root / 'app'))
    os.environ['DJANGO_SETTINGS_MODULE'] = 'config.settings'
    from config.wsgi import application
    from waitress import create_server
    server = create_server(application, host=args.host, port=args.port, threads=8, clear_untrusted_proxy_headers=True)
    token = secrets.token_urlsafe(48)
    birth = process_identity(os.getpid())
    if not birth:
        raise ReleaseError('Process identity is supported on Windows and Linux only.')
    state = {'pid': os.getpid(), 'birth': birth, 'root': str(root.resolve()),
             'host': args.host, 'port': args.port, 'token': token}
    host = '127.0.0.1' if args.host == '0.0.0.0' else ('[::1]' if args.host == '::' else args.host)
    if ':' in host and not host.startswith('['):
        host = '[' + host + ']'
    state['url'] = f'http://{host}:{args.port}/agencrna/homepage/'

    def shutdown():
        time.sleep(0.2)  # Send the authenticated response before closing sockets.
        server.close()
        server.task_dispatcher.shutdown(timeout=10)
        os._exit(0)  # Exit only this authenticated child, never a recorded PID.

    class ControlHandler(BaseHTTPRequestHandler):
        def log_message(self, *unused):
            pass

        def respond(self, stopping=False):
            supplied = self.headers.get('Authorization', '')
            if not hmac.compare_digest(supplied, 'Bearer ' + token):
                self.send_error(403)
                return
            expected = '/stop' if stopping else '/status'
            if self.path != expected:
                self.send_error(404)
                return
            payload = json.dumps({'pid': state['pid'], 'birth': birth, 'root': state['root'], 'status': 'stopping' if stopping else 'running'}).encode()
            self.send_response(200)
            self.send_header('Content-Type', 'application/json')
            self.send_header('Content-Length', str(len(payload)))
            self.end_headers()
            self.wfile.write(payload)
            if stopping:
                threading.Thread(target=shutdown, daemon=True).start()

        def do_GET(self):
            self.respond()

        def do_POST(self):
            self.respond(stopping=True)

    control = ThreadingHTTPServer(('127.0.0.1', 0), ControlHandler)
    state['control_port'] = control.server_port
    threading.Thread(target=control.serve_forever, daemon=True).start()
    write_json(root / '.runtime' / 'server.json', state)
    print(f'Serving {state["url"]}', flush=True)
    try:
        server.run()
    finally:
        control.shutdown()
        server.close()


def parser():
    result = argparse.ArgumentParser(description=__doc__)
    result.add_argument('command', choices=('start', 'status', 'stop', 'check', 'serve'))
    result.add_argument('--host', default='127.0.0.1', help='Bind address; default loopback only')
    result.add_argument('--port', type=int, default=8001)
    result.add_argument('--browser', action='store_true', help='Open the local site after start')
    result.add_argument('--no-browser', dest='browser', action='store_false')
    return result


def main():
    # Windows redirected streams otherwise commonly use an ANSI code page.
    for stream in (sys.stdout, sys.stderr):
        if hasattr(stream, 'reconfigure'):
            stream.reconfigure(encoding='utf-8', errors='backslashreplace')
    args = parser().parse_args()
    if not (sys.version_info[:2] in ((3, 12), (3, 13))):
        raise ReleaseError('Use Python 3.12 or 3.13 (64 bit); Python is not bundled.')
    if not 1 <= args.port <= 65535:
        raise ReleaseError('--port must be between 1 and 65535.')
    if args.command == 'start':
        start(ROOT, args)
    elif args.command == 'status':
        return status(ROOT)
    elif args.command == 'stop':
        stop(ROOT)
    elif args.command == 'serve':
        serve(ROOT, args)
    else:
        count = verify_payload(ROOT)
        check_database(ROOT)
        print(f'OK: {count} payload checksums; SQLite integrity, foreign keys and read-only mode.')
    return 0


if __name__ == '__main__':
    try:
        raise SystemExit(main())
    except (ReleaseError, OSError, subprocess.CalledProcessError) as exc:
        print(f'ERROR: {exc}', file=sys.stderr)
        raise SystemExit(1)
