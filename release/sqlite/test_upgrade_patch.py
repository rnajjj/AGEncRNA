import hashlib
import json
from pathlib import Path
import tempfile
import unittest
from apply_upgrade_patch import apply_patch

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

class PatchTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        self.base = self.root / 'old'
        self.patch = self.root / 'patch'
        self.dest = self.root / 'new'
        self.base.mkdir()
        (self.patch / 'payload').mkdir(parents=True)
        (self.base / 'data').mkdir()
        (self.base / 'data/db').write_bytes(b'unchanged scientific data')
        (self.base / 'code').write_text('old')
        (self.base / '.runtime').mkdir()
        (self.base / '.runtime/secret').write_text('private')
        (self.base / 'checksums.sha256').write_text(''.join(f'{sha(self.base / n)}  {n}\n' for n in ['code','data/db']))
        (self.patch / 'payload/code').write_text('new')
        target = {'code': sha(self.patch / 'payload/code'), 'data/db': sha(self.base / 'data/db')}
        self.spec = {'base_index_sha256': sha(self.base / 'checksums.sha256'), 'target_files': target, 'payload_files': ['code']}
        self.save()

    def save(self):
        (self.patch / 'patch.json').write_text(json.dumps(self.spec))

    def test_success_and_no_runtime_or_baseline_changes(self):
        apply_patch(self.base, self.dest, self.patch)
        self.assertEqual((self.dest / 'code').read_text(), 'new')
        self.assertEqual((self.base / 'code').read_text(), 'old')
        self.assertEqual((self.dest / 'data/db').read_bytes(), (self.base / 'data/db').read_bytes())
        self.assertFalse((self.dest / '.runtime').exists())

    def test_refuse_existing_target(self):
        self.dest.mkdir()
        with self.assertRaises(FileExistsError): apply_patch(self.base, self.dest, self.patch)

    def test_refuse_modified_base(self):
        (self.base / 'data/db').write_text('corrupt')
        with self.assertRaises(ValueError): apply_patch(self.base, self.dest, self.patch)
        self.assertFalse(self.dest.exists())

    def test_refuse_wrong_baseline(self):
        (self.base / 'checksums.sha256').write_text('different release')
        with self.assertRaises(ValueError): apply_patch(self.base, self.dest, self.patch)

    def test_refuse_corrupt_patch(self):
        (self.patch / 'payload/code').write_text('corrupt')
        with self.assertRaises(ValueError): apply_patch(self.base, self.dest, self.patch)

    def test_refuse_path_escape(self):
        self.spec['target_files']['../escape'] = '0' * 64
        self.save()
        with self.assertRaises(ValueError): apply_patch(self.base, self.dest, self.patch)

if __name__ == '__main__': unittest.main()
