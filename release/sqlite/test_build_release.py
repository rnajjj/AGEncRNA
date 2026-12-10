"""Fast builder tests; no connection to either running website."""
import hashlib
from pathlib import Path
import tempfile
import unittest

from build_release import safe_child, verify_package, typed_value, stream_csv, payload_allowed


class BuildTests(unittest.TestCase):
    def test_child_paths_cannot_escape(self):
        with tempfile.TemporaryDirectory() as tmp:
            for path in ('../secret', '/secret', 'C:/secret', '..\\secret', 'a/../../b'):
                with self.assertRaises(ValueError):
                    safe_child(Path(tmp), path)
            self.assertEqual(safe_child(Path(tmp), 'data/file.csv'), Path(tmp)/'data/file.csv')

    def test_secret_runtime_and_analysis_files_are_not_payload(self):
        for path in ('.env', 'app/config/credentials.json', '.runtime/venv/python.exe',
                     'app/__pycache__/models.pyc', '.git/config', 'data/object.rds',
                     'app/website_import.py', 'app/app02/management/commands/import_website_package.py'):
            self.assertFalse(payload_allowed(Path(path)), path)
        for path in ('app/app02/models.py', 'data/atlas.sqlite3', 'static/font/main.woff2', 'wheels/Django-5.1.7-py3-none-any.whl'):
            self.assertTrue(payload_allowed(Path(path)), path)

    def test_numeric_values_preserve_sign_and_reject_nonfinite(self):
        self.assertEqual(typed_value('-.000004', 'float'), -.000004)
        self.assertEqual(typed_value('', 'float', nullable=True), None)
        self.assertEqual(typed_value('0', 'bool'), False)
        self.assertEqual(typed_value('001', 'str'), '001')
        for value, kind in [('NaN','float'), ('inf','float'), ('1.5','int'), ('2','bool'), ('','float')]:
            with self.assertRaises(ValueError):
                typed_value(value, kind)

    def test_csv_header_and_shape_are_strict(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)/'table.csv'
            path.write_text('id,value\na,1\nb,2\n', encoding='utf-8')
            self.assertEqual(len(list(stream_csv(path, ['id','value']))), 2)
            path.write_text('id,value\na,1,unexpected\n', encoding='utf-8')
            with self.assertRaises(ValueError):
                list(stream_csv(path, ['id','value']))
            path.write_text('id,id\na,b\n', encoding='utf-8')
            with self.assertRaises(ValueError):
                list(stream_csv(path, ['id','value']))

    def test_sealed_hashes_reject_tamper_or_missing_coverage(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root/'table.csv').write_bytes(b'id\n1\n')
            digest = hashlib.sha256((root/'table.csv').read_bytes()).hexdigest()
            (root/'checksums.sha256').write_text(f'{digest}  table.csv\n',encoding='utf-8')
            self.assertEqual(verify_package(root, {'table.csv'})['table.csv'], digest)
            with self.assertRaises(ValueError):
                verify_package(root, {'missing.csv'})
            (root/'table.csv').write_bytes(b'id\n2\n')
            with self.assertRaises(ValueError):
                verify_package(root, {'table.csv'})


if __name__ == '__main__':
    unittest.main()
