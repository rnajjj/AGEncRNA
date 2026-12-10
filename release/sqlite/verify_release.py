"""Independent, read-only comparison of the complete SQLite release to sealed CSVs."""
import argparse
from contextlib import closing
import csv
import hashlib
import json
from pathlib import Path
import sqlite3
import time

from build_release import ROOT, TABLE_PACKAGE, MARKER_PACKAGE, DEFAULT_RELEASE, REPORTS, audit, source_fingerprints

TABLES = [
    ('single_cell_data', TABLE_PACKAGE/'tables/single_cell_data.csv', ['cell_id']),
    ('aging_ncrna_candidate', TABLE_PACKAGE/'tables/aging_ncrna_candidates.csv', ['id']),
    ('ncrna_partner_gene', TABLE_PACKAGE/'tables/ncrna_partner_genes.csv', ['id']),
    ('ncrna_enrichment_term', TABLE_PACKAGE/'tables/ncrna_enrichment_terms.csv', ['id']),
    ('processed_cluster_markers', MARKER_PACKAGE/'findallmarkers_full.csv', ['cluster','gene']),
]
FLOATS = {'ncount_rna', 'percent_mt', 'log10_genes_per_umi', 'umap_1', 'umap_2',
          'fdr_ncrna_subset', 'logfc_per_year', 'spearman_r', 'p_value', 'p_adjust',
          'q_value', 'rich_factor', 'fold_enrichment', 'z_score', 'p_val', 'avg_log2FC',
          'pct.1', 'pct.2', 'p_val_adj'}
INTS = {'id', 'candidate_id', 'rank', 'nfeature_rna', 'gene_count', 'significant_fdr025'}
IMAGE_MAPPING = {}


def expected_value(name, value):
    if name in ('age_trend_image','correlation_histogram_image'):
        value=IMAGE_MAPPING.get(value,value)
    if value == '' and name in {'q_value','rich_factor','fold_enrichment','z_score'}:
        return None
    return float(value) if name in FLOATS else int(value) if name in INTS else value


def verify(release):
    global IMAGE_MAPPING
    english_path=release/'data/english-figures.json'
    english=json.loads(english_path.read_text()) if english_path.exists() else None
    IMAGE_MAPPING=english['path_mapping'] if english else {}
    started = time.perf_counter()
    audit(f'Independent full SQLite read-back started: {release.name}.')
    result = {'status': 'RUNNING', 'tables': {}}
    with closing(sqlite3.connect((release/'data/atlas.sqlite3').as_uri()+'?mode=ro', uri=True)) as db:
        assert db.execute('PRAGMA integrity_check').fetchall() == [('ok',)]
        assert db.execute('PRAGMA foreign_key_check').fetchall() == []
        for table, source, keys in TABLES:
            with source.open(encoding='utf-8-sig', newline='') as handle:
                reader = csv.DictReader(handle)
                columns = reader.fieldnames
                query_columns = ','.join('"'+col+'"' for col in columns)
                if len(keys) == 1:
                    # The source IDs are checked against actual primary keys in bounded batches.
                    total = 0
                    source_ids = set()
                    while True:
                        batch = []
                        for _ in range(2000):
                            row = next(reader, None)
                            if row is None:
                                break
                            parsed = tuple(expected_value(col,row[col]) for col in columns)
                            key = parsed[columns.index(keys[0])]
                            assert key not in source_ids, (table, 'duplicate source key', key)
                            source_ids.add(key)
                            batch.append((key, parsed))
                        if not batch:
                            break
                        placeholders = ','.join('?' for _ in batch)
                        rows = db.execute(f'SELECT {query_columns} FROM "{table}" WHERE "{keys[0]}" IN ({placeholders})', [r[0] for r in batch]).fetchall()
                        actual = {row[columns.index(keys[0])]: row for row in rows}
                        assert len(actual) == len(batch)
                        for key, expected in batch:
                            assert actual[key] == expected, (table, key, 'field mismatch')
                        total += len(batch)
                    assert db.execute(f'SELECT COUNT(*) FROM "{table}"').fetchone()[0] == total
                else:
                    actual = {(row[columns.index('cluster')],row[columns.index('gene')]): row
                              for row in db.execute(f'SELECT {query_columns} FROM "{table}"')}
                    total = 0
                    for row in reader:
                        key = (row['cluster'],row['gene'])
                        assert actual.pop(key) == tuple(expected_value(col,row[col]) for col in columns)
                        total += 1
                    assert not actual
                result['tables'][table] = {'rows':total, 'source_fields':len(columns), 'field_comparisons':total*len(columns)}
                print(f'PASS {table}: {total} rows x {len(columns)} fields', flush=True)
        assert db.execute("SELECT DISTINCT source_release FROM aging_ncrna_candidate").fetchall() == [('2026-09-23_v1',)]
        result['cohort'] = db.execute('SELECT COUNT(*),COUNT(DISTINCT personid),COUNT(DISTINCT sample_source),COUNT(DISTINCT cell_type),MIN(CAST(age AS REAL)),MAX(CAST(age AS REAL)) FROM single_cell_data').fetchone()
        assert result['cohort'] == (607079,67,21,25,5.0,87.0)
        for table in ['gene','cellid','expression']:
            assert db.execute(f'SELECT COUNT(*) FROM {table}').fetchone()[0] == 0
        try:
            db.execute('CREATE TABLE forbidden_write (value INTEGER)')
        except sqlite3.OperationalError as exc:
            assert 'readonly' in str(exc).lower()
        else:
            raise AssertionError('Serving database allowed a write')
    images = list((ROOT/'ncRNAdatabase/static/aging_ncrna/2026-09-23_v1').glob('*.png'))
    assert len(images) == 38
    for image in images:
        if english:
            old='aging_ncrna/2026-09-23_v1/'+image.name
            new=IMAGE_MAPPING[old]
            target=release/'static'/new
            assert hashlib.sha256(target.read_bytes()).hexdigest()==english['image_sha256'][new]
            assert target.read_bytes()==(ROOT/english['source_directory']/image.name).read_bytes()
            assert not (release/'static'/old).exists()
        else:
            assert image.read_bytes() == (release/'static/aging_ncrna/2026-09-23_v1'/image.name).read_bytes()
    for source_name, dest in [('dotplot_average.tsv','avg_expression.tsv'), ('dotplot_detection_fraction.tsv','percent_expression.tsv')]:
        assert (MARKER_PACKAGE/source_name).read_bytes() == (release/'static/tsv/final_2026-09-24'/dest).read_bytes()
    baseline = json.loads((REPORTS/'mysql-source-baseline.json').read_text(encoding='utf-8'))
    assert source_fingerprints() == baseline, 'MySQL source changed'
    result.update(status='PASS', original_images=38, marker_tsvs=2, readonly=True,
                  mysql_source_unchanged=True, seconds=round(time.perf_counter()-started,3))
    if english:
        result['english_figures']=38
        result['intentional_field_changes']='Only candidate image paths point to English assets; all analysis values unchanged.'
    REPORTS.mkdir(parents=True, exist_ok=True)
    (REPORTS/'full-data-verification.json').write_text(json.dumps(result,indent=2), encoding='utf-8')
    audit('Independent full SQLite data/image/TSV read-back PASS; MySQL source fingerprint unchanged.')
    return result


if __name__ == '__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--release', type=Path, default=DEFAULT_RELEASE)
    args=parser.parse_args()
    print(json.dumps(verify(args.release.resolve()),indent=2))
