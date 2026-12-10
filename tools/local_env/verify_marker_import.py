"""Independent SQL/CSV marker comparison and deployed dotplot checks."""
import csv
import hashlib
import json
import math
import environment as env

root = env.WORKSPACE / 'data/website_exports/2026-09-24_markers_v1'
env.database_info()
expected = {}
with (root / 'findallmarkers_full.csv').open(encoding='utf-8-sig', newline='') as stream:
    for row in csv.DictReader(stream):
        key = (row['cluster'], row['gene'])
        assert key not in expected
        expected[key] = tuple(float(row[field]) for field in ['p_val','avg_log2FC','pct.1','pct.2','p_val_adj'])
connection = env.connect()
try:
    with connection.cursor() as cursor:
        cursor.execute('SELECT cluster,gene,p_val,avg_log2FC,`pct.1`,`pct.2`,p_val_adj FROM processed_cluster_markers')
        seen = set()
        for row in cursor:
            key = tuple(row[:2])
            assert key not in seen and key in expected
            assert tuple(row[2:]) == expected[key], key
            seen.add(key)
        assert seen == expected.keys()
        cursor.execute('SELECT DISTINCT cell_type FROM single_cell_data')
        assert {row[0] for row in cursor} == {key[0] for key in seen}
finally:
    connection.close()
for source, deployed in [('dotplot_average.tsv','avg_expression.tsv'),
                         ('dotplot_detection_fraction.tsv','percent_expression.tsv')]:
    assert (root / source).read_bytes() == (env.WORKSPACE / 'ncRNAdatabase/static/tsv/final_2026-09-24' / deployed).read_bytes()
report = {'status':'PASS', 'markers':len(expected), 'groups':len({key[0] for key in expected}),
          'numeric_comparisons':5*len(expected), 'deployed_dotplot_hashes_match':True,
          'source_sha256':hashlib.sha256((root/'findallmarkers_full.csv').read_bytes()).hexdigest()}
(env.ENV_DIR/'reports/marker-import-verification.json').write_text(json.dumps(report,indent=2),encoding='utf-8')
env.audit(f'Independent marker SQL/CSV comparison PASS: {len(expected)}rows,5numericfields,naturalkeys,25cellgroups and deployedTSVs.')
print(json.dumps(report,indent=2))
