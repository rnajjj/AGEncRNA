"""Portable launcher tests; never start the actual release server."""
import hashlib
from contextlib import closing
import importlib.util
import json
import os
from pathlib import Path
import shutil
import socket
import sqlite3
import subprocess
import sys
import tempfile
import unittest
from urllib.request import build_opener, ProxyHandler
from unittest.mock import patch

SOURCE = Path(__file__).parent / 'runtime' / 'launch.py'


class RuntimeTestCase(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        if SOURCE.exists():
            spec = importlib.util.spec_from_file_location('portable_launch', SOURCE)
            cls.launch = importlib.util.module_from_spec(spec)
            spec.loader.exec_module(cls.launch)
        else:
            cls.launch = None

    def setUp(self):
        self.assertIsNotNone(self.launch, 'Portable launcher must exist')
        self.temp = tempfile.TemporaryDirectory(prefix='sqlite runtime \u4e2d\u6587 ')
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)

    def payload(self):
        for name in self.launch.REQUIRED_PAYLOAD:
            path = self.root / name
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text('fixture', encoding='utf-8')
        self.seal()

    def seal(self):
        rows = [hashlib.sha256(p.read_bytes()).hexdigest() + '  ' + p.relative_to(self.root).as_posix()
                for p in sorted(self.root.rglob('*')) if p.is_file() and p.name != 'checksums.sha256']
        (self.root / 'checksums.sha256').write_text('\n'.join(rows) + '\n', encoding='utf-8')


class RuntimeTests(RuntimeTestCase):
    def test_defaults_are_loopback_and_independent_port(self):
        args = self.launch.parser().parse_args(['start'])
        self.assertEqual((args.host, args.port, args.browser), ('127.0.0.1', 8001, False))

    def test_readonly_uri_supports_spaces_unicode_and_special_characters(self):
        db = self.root / '\u6570\u636e\u5e93 #a?.sqlite3' if os.name != 'nt' else self.root / '\u6570\u636e\u5e93 #a.sqlite3'
        with closing(sqlite3.connect(db)) as conn:
            conn.execute('create table example (id integer)')
        with closing(sqlite3.connect(self.launch.database_uri(db), uri=True)) as conn:
            self.assertEqual(conn.execute('select count(*) from example').fetchone(), (0,))
            with self.assertRaises(sqlite3.OperationalError):
                conn.execute('insert into example values (1)')

    def test_integrity_detects_changed_missing_and_unlisted_payload(self):
        self.payload()
        self.assertGreater(self.launch.verify_payload(self.root), 0)
        (self.root / 'launch.py').write_text('changed')
        with self.assertRaisesRegex(self.launch.ReleaseError, 'Checksum'):
            self.launch.verify_payload(self.root)
        self.payload()
        (self.root / 'launch.py').unlink()
        with self.assertRaises(self.launch.ReleaseError):
            self.launch.verify_payload(self.root)
        self.payload()
        (self.root / 'unexpected.py').write_text('surprise')
        with self.assertRaisesRegex(self.launch.ReleaseError, 'Unlisted'):
            self.launch.verify_payload(self.root)

    def test_integrity_rejects_traversal_and_mutable_paths(self):
        for name in ('../outside', '/absolute', '.runtime/secret', 'app/../../outside'):
            (self.root / 'checksums.sha256').write_text('0' * 64 + '  ' + name + '\n')
            with self.subTest(name=name), self.assertRaises(self.launch.ReleaseError):
                self.launch.verify_payload(self.root)

    def test_offline_installer_requires_hashes_and_bundled_wheels(self):
        command = self.launch.install_command(self.root / 'python', self.root)
        self.assertIn('--no-index', command)
        self.assertIn('--require-hashes', command)
        self.assertIn('-X', command)
        self.assertEqual(command[command.index('-X') + 1], 'utf8')
        self.assertEqual(command[command.index('--find-links') + 1], str(self.root / 'wheels'))

    def test_config_secret_is_generated_once(self):
        first = self.launch.ensure_config(self.root)
        second = self.launch.ensure_config(self.root)
        self.assertEqual(first, second)
        self.assertGreaterEqual(len(first['secret_key']), 50)
        self.assertNotIn('*', first['allowed_hosts'])

    def test_process_identity_distinguishes_live_and_missing_pid(self):
        self.assertTrue(self.launch.process_identity(os.getpid()))
        self.assertIsNone(self.launch.process_identity(2147483647))
        self.assertFalse(self.launch.state_is_owned(self.root, {'pid': os.getpid(), 'birth': 'wrong', 'root': str(self.root)}))

    def test_unrelated_state_cannot_trigger_control_request(self):
        state = {'pid': os.getpid(), 'birth': 'wrong', 'root': str(self.root), 'control_port': 1, 'token': 'secret'}
        with patch.object(self.launch, 'urlopen') as request:
            with self.assertRaises(self.launch.ReleaseError):
                self.launch.control_request(self.root, state, 'stop')
            request.assert_not_called()

    def test_port_conflict_fails_without_touching_listener(self):
        with socket.socket() as listener:
            listener.bind(('127.0.0.1', 0))
            listener.listen()
            with self.assertRaises(self.launch.ReleaseError):
                self.launch.require_free_port('127.0.0.1', listener.getsockname()[1])
            self.assertNotEqual(listener.fileno(), -1)

    def test_relocated_environment_is_not_reused(self):
        env = self.root / '.runtime' / 'venv'
        env.mkdir(parents=True)
        marker = self.launch.environment_marker(self.root)
        (env / '.agencrna-environment.json').write_text(json.dumps({**marker, 'root': 'other release'}))
        self.assertFalse(self.launch.environment_matches(self.root))

    @unittest.skipIf(os.name == 'nt', 'POSIX TCP TIME_WAIT behavior')
    def test_stopped_listener_time_wait_can_be_reused(self):
        listener = socket.socket()
        listener.setsockopt(socket.SOL_SOCKET, socket.SO_REUSEADDR, 1)
        listener.bind(('127.0.0.1', 0))
        listener.listen()
        port = listener.getsockname()[1]
        client = socket.create_connection(('127.0.0.1', port))
        accepted, _ = listener.accept()
        accepted.shutdown(socket.SHUT_WR)
        accepted.close()
        client.recv(1)
        client.close()
        listener.close()
        self.launch.require_free_port('127.0.0.1', port)

    def test_dependency_update_selects_new_environment_without_renaming_old_one(self):
        lock = self.root / 'requirements.lock'
        lock.write_text('first pinned release')
        first = self.launch.environment_python(self.root)
        first.parent.mkdir(parents=True)
        first.write_text('preserve this existing environment')
        lock.write_text('second pinned release')
        second = self.launch.environment_python(self.root)
        self.assertNotEqual(first, second)
        self.assertEqual(first.read_text(), 'preserve this existing environment')


class RuntimeLifecycleTests(RuntimeTestCase):
    """A tiny synthetic WSGI payload, never the actual release or MySQL site."""

    def test_offline_bootstrap_background_status_stop_and_relocation(self):
        wheelhouse = SOURCE.parents[1] / 'wheelhouse'
        wheels = list(wheelhouse.glob('*.whl'))
        if len(wheels) != 6:
            self.skipTest('Six bundled wheels are required for the offline integration test')
        release = self.root / 'first release \u4e2d\u6587'
        release.mkdir()
        shutil.copy2(SOURCE, release / 'launch.py')
        for name in self.launch.REQUIRED_PAYLOAD - {'launch.py', 'data/atlas.sqlite3', 'requirements.lock'}:
            path = release / name
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text('# synthetic fixture\n', encoding='utf-8')
        (release / 'app' / 'config' / '__init__.py').write_text('')
        (release / 'app' / 'config' / 'wsgi.py').write_text(
            "def application(environ, start_response):\n"
            "    start_response('200 OK', [('Content-Type', 'text/plain')])\n"
            "    return [b'portable fixture']\n", encoding='utf-8')
        with closing(sqlite3.connect(release / 'data' / 'atlas.sqlite3')) as db:
            db.execute('CREATE TABLE fixture(id INTEGER)')
        (release / 'wheels').mkdir()
        requirements = []
        for wheel in wheels:
            shutil.copy2(wheel, release / 'wheels' / wheel.name)
            name, version = wheel.name.split('-')[:2]
            requirements.append(f'{name}=={version} --hash=sha256:{hashlib.sha256(wheel.read_bytes()).hexdigest()}')
        (release / 'requirements.lock').write_text('\n'.join(requirements) + '\n')
        rows = [hashlib.sha256(p.read_bytes()).hexdigest() + '  ' + p.relative_to(release).as_posix()
                for p in sorted(release.rglob('*')) if p.is_file()]
        (release / 'checksums.sha256').write_text('\n'.join(rows) + '\n', encoding='utf-8')

        def invoke(command, *extra):
            result = subprocess.run([sys.executable, '-B', str(release / 'launch.py'), command, *extra],
                                    capture_output=True, text=True, encoding='utf-8', timeout=120)
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
            return result.stdout

        for attempt in range(2):
            with socket.socket() as probe:
                probe.bind(('127.0.0.1', 0))
                port = probe.getsockname()[1]
            try:
                output = invoke('start', '--port', str(port))
                self.assertIn('Running:', output)
                self.assertIn('"status": "running"', invoke('status'))
                opener = build_opener(ProxyHandler({}))
                with opener.open(f'http://127.0.0.1:{port}/', timeout=5) as response:
                    self.assertEqual(response.read(), b'portable fixture')
            finally:
                invoke('stop')
            stopped = subprocess.run([sys.executable, str(release / 'launch.py'), 'status'], capture_output=True)
            self.assertEqual(stopped.returncode, 3)
            if attempt == 0:
                destination = self.root / 'second moved release \u4e2d\u6587'
                release.rename(destination)
                release = destination
        self.assertEqual(len(list((release / '.runtime' / 'environments').iterdir())), 2)


if __name__ == '__main__':
    unittest.main()
