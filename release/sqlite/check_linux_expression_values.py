"""Independent Linux float64/ordinal decoding check against every R witness."""
import os
import csv
import importlib.util
import json
import math
from pathlib import Path
import sqlite3
import sys

ROOT=Path(os.environ["AGENCRNA_ROOT"]).resolve()
release=ROOT/'releases/agencrna-sqlite-v1.1.0'
assert sys.platform=='linux'
sys.dont_write_bytecode=True
spec=importlib.util.spec_from_file_location('portable_expression',release/'app/app02/expression_store.py')
store=importlib.util.module_from_spec(spec)
spec.loader.exec_module(store)
with (ROOT/'data/website_exports/2026-09-25_expression_v1/witness.csv').open() as handle:
    witnesses=list(csv.DictReader(handle))
positive=zero=0
for gene in sorted({r['gene'] for r in witnesses}):
    rows=[r for r in witnesses if r['gene']==gene]
    actual=dict(store.query_gene(release/'data/atlas.sqlite3',gene,[r['cell_id'] for r in rows]))
    for row in rows:
        expected=float(row['value'])
        assert math.isclose(actual[row['cell_id']],expected,rel_tol=1e-13,abs_tol=1e-14)
        positive+=expected>0
        zero+=expected==0
assert positive>0 and zero>0
report={'status':'PASS','platform':sys.platform,'python':sys.version,'sqlite':sqlite3.sqlite_version,
        'r_witness_checks':len(witnesses),'positive_values':positive,'zero_values':zero}
(ROOT/'local_env/reports/expression-release/linux-values.json').write_text(json.dumps(report,indent=2),encoding='utf-8')
with (ROOT/'change.log').open('a',encoding='utf-8') as log:
    log.write(f'\nLinux expression float64/ordinal verification PASS: {positive} positive + {zero} zero R witnesses.\n')
print(json.dumps(report,indent=2))
