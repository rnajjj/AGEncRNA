"""Independent persisted-data readback, R witnesses, and representative latency."""
import os
from contextlib import closing
import csv
import hashlib
import json
import math
from pathlib import Path
import sqlite3
import statistics
import time
import zlib
from expression_store import query_gene
import verify_release
from build_release import audit, sha256, source_fingerprints

ROOT=Path(os.environ["AGENCRNA_ROOT"]).resolve()
RELEASE=ROOT/'releases/agencrna-sqlite-v1.1.0'
EXPORT=ROOT/'data/website_exports/2026-09-25_expression_v1'
OUT=ROOT/'local_env/reports/expression-release'


def main():
    source_report=json.loads((EXPORT/'manifest.json').read_text())
    report={'status':'RUNNING'}
    start=time.perf_counter()
    with closing(sqlite3.connect((RELEASE/'data/atlas.sqlite3').as_uri()+'?mode=ro',uri=True)) as db:
        cells=[r[0] for r in db.execute('SELECT cell_id FROM expression_cell ORDER BY ordinal')]
        expected_cells=[r['cell_id'] for r in csv.DictReader((EXPORT/'cells.tsv').open(),delimiter='\t')]
        assert cells==expected_cells and len(cells)==607079
        assert set(cells)=={r[0] for r in db.execute('SELECT cell_id FROM single_cell_data')}
        digest=hashlib.sha256(); total=genes=0
        # Read back persisted blocks, not the compressor input or in-memory result.
        with (EXPORT/'values.bin').open('rb') as source:
            for r in csv.DictReader((EXPORT/'genes.tsv').open(),delimiter='\t'):
                n,payload=db.execute('SELECT nnz,payload FROM expression_gene WHERE name=?',(r['gene'],)).fetchone()
                assert n==int(r['nnz'])
                raw=zlib.decompress(payload)
                assert raw==source.read(n*12),r['gene']
                digest.update(raw); total+=n; genes+=1
            assert not source.read(1)
        assert genes==source_report['genes'] and total==source_report['nonzero']
        zero=db.execute('SELECT name FROM expression_gene WHERE nnz=0 LIMIT 1').fetchone()
        if zero: assert query_gene(RELEASE/'data/atlas.sqlite3',zero[0],cells[:20])==[(c,0.) for c in cells[:20]]
    witness=list(csv.DictReader((EXPORT/'witness.csv').open()))
    for gene in {r['gene'] for r in witness}:
        rows=[r for r in witness if r['gene']==gene]
        values=dict(query_gene(RELEASE/'data/atlas.sqlite3',gene,[r['cell_id'] for r in rows]))
        assert all(math.isclose(values[r['cell_id']],float(r['value']),rel_tol=1e-13,abs_tol=1e-14) for r in rows)
    timing={}
    for gene in ['CD3D','MALAT1','MS4A1','XIST']:
        samples=[]
        for _ in range(4):
            before=time.perf_counter()
            result=query_gene(RELEASE/'data/atlas.sqlite3',gene,cells[::20])
            samples.append(time.perf_counter()-before)
        timing[gene]={'cells':len(result),'warm_median_seconds':statistics.median(samples[1:])}
    before=time.perf_counter()
    result=query_gene(RELEASE/'data/atlas.sqlite3','CD3D',cells)
    timing['CD3D_full']={'cells':len(result),'seconds':time.perf_counter()-before}
    assert len(result)==607079
    report.update(status='PASS',cells=len(cells),genes=genes,nonzero=total,
                  all_persisted_values_byte_exact=True,source_binary_sha256=digest.hexdigest(),
                  r_witness_checks=len(witness),timings=timing,seconds=time.perf_counter()-start)
    (OUT/'expression-verification.json').write_text(json.dumps(report,indent=2),encoding='utf-8')
    # Reuse the independent baseline comparison without overwriting v1.0 evidence.
    baseline=ROOT/'local_env/reports/sqlite-release/mysql-source-baseline.json'
    (OUT/'mysql-source-baseline.json').write_bytes(baseline.read_bytes())
    verify_release.REPORTS=OUT
    verify_release.verify(RELEASE)
    audit(f'v1.1 persisted expression readback PASS: all {total} values byte-exact; {len(witness)} R witnesses; baseline tables unchanged.')
    print(json.dumps(report,indent=2))


if __name__=='__main__':main()
