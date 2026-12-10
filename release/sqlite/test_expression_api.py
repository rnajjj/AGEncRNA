import json
import os
from pathlib import Path
import secrets
import sqlite3
import sys
import tempfile
import unittest

ROOT = Path(os.environ["AGENCRNA_ROOT"]).resolve()
sys.dont_write_bytecode = True
sys.path.insert(0,str(ROOT/'releases/agencrna-sqlite-v1.1.0/app'))
os.environ['DJANGO_SETTINGS_MODULE'] = 'config.settings'
os.environ['AGENCRNA_SECRET_KEY'] = secrets.token_urlsafe(48)
import django
django.setup()
from django.test import RequestFactory, override_settings
from app02.expression_views import get_gene_expression, expression_chunks
from app02.expression_store import create_schema, insert_gene


class ExpressionAPITests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        root = Path(self.tmp.name)
        (root/'data').mkdir()
        with sqlite3.connect(root/'data/atlas.sqlite3') as db:
            create_schema(db,['a','b'])
            insert_gene(db,'CD3D',[1],[2.25])
        db.close()
        self.settings = override_settings(RELEASE_ROOT=root)
        self.settings.enable()
        self.factory = RequestFactory()

    def tearDown(self):
        self.settings.disable(); self.tmp.cleanup()

    def post(self,data):
        return get_gene_expression(self.factory.post('/api/expression/',data=json.dumps(data),content_type='application/json'))

    def test_success_includes_zeros_and_precise_values(self):
        response = self.post({'geneName':'CD3D','cells':['a','b']})
        self.assertEqual(response.status_code,200)
        rows = [json.loads(line) for line in b''.join(response.streaming_content).splitlines()]
        self.assertEqual(rows,[{'cell_id':'a','value':0.0},{'cell_id':'b','value':2.25}])

    def test_missing_gene_and_cell_have_distinct_errors(self):
        self.assertEqual(self.post({'geneName':'absent','cells':['a']}).status_code,404)
        self.assertEqual(self.post({'geneName':'CD3D','cells':['unknown']}).status_code,400)

    def test_input_boundaries(self):
        for data in [None,[],{}, {'geneName':'','cells':['a']}, {'geneName':'CD3D','cells':[]},
                     {'geneName':'CD3D','cells':[None]}, {'geneName':'CD3D','cells':['a']*50001}]:
            self.assertEqual(self.post(data).status_code,400)

    def test_get_rejected(self):
        self.assertEqual(get_gene_expression(self.factory.get('/api/expression/')).status_code,405)

    def test_stream_boundaries_preserve_all_records(self):
        expected=[{'cell_id':str(i),'value':i/7} for i in range(1301)]
        chunks=list(expression_chunks([(r['cell_id'],r['value']) for r in expected]))
        actual=[json.loads(line) for line in ''.join(chunks).splitlines()]
        self.assertEqual(actual,expected)
        self.assertLess(len(chunks),10)


if __name__ == '__main__': unittest.main()
