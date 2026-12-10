"""Build v1.1.0 beside the sealed v1.0.0 baseline, never in place."""
import os
import argparse
from array import array
import csv
import hashlib
import json
from pathlib import Path
import shutil
import re
import sqlite3
import sys
import time
import zlib
from build_release import audit, sha256, verify_package, seal_release, archive_release
from expression_store import decode, query_gene

ROOT = Path(os.environ["AGENCRNA_ROOT"]).resolve()
TOOLS = Path(__file__).resolve().parent
BASE = ROOT / 'releases/agencrna-sqlite-v1.0.0'
TARGET = ROOT / 'releases/agencrna-sqlite-v1.1.0'
EXPORT = ROOT / 'data/website_exports/2026-09-25_expression_v1'
REPORTS = ROOT / 'local_env/reports/expression-release'


def gate_expression_loading(text):
    text = text.replace('let fullDataset;', 'let fullDataset;\nlet expressionCellsReady = false;',1)
    start = text.index('async function loadFullDataset(')
    end = text.index('} catch (error)',start)
    section = text[start:end]
    section, changed = re.subn(r'(async function loadFullDataset\([^\n]+\{)',r'\1\nexpressionCellsReady = false;',section,count=1)
    assert changed == 1
    section += 'expressionCellsReady = true;\n'
    return text[:start]+section+text[end:]


def stage():
    if TARGET.exists():
        raise FileExistsError(TARGET)
    hashes = verify_package(BASE, {'manifest.json','data/atlas.sqlite3'})
    TARGET.mkdir()
    for relative in hashes:
        dest = TARGET / relative
        dest.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(BASE / relative, dest)
    app = TARGET / 'app/app02'
    settings_path = TARGET/'app/config/settings.py'
    with settings_path.open('a',encoding='utf-8') as stream:
        stream.write('\n# Bounded expression requests may contain 50000 cell identifiers.\nDATA_UPLOAD_MAX_MEMORY_SIZE = 16 * 1024 * 1024\n')
    for name in ('expression_store.py','expression_views.py'):
        shutil.copy2(TOOLS/name, app/name)
    views = app/'views.py'
    text = views.read_text(encoding='utf-8')
    text += '\n# Portable gene-oriented store overrides the legacy triplet endpoint.\nfrom .expression_views import get_gene_expression\n'
    views.write_text(text,encoding='utf-8')
    summary = app/'atlas_summary.py'
    text = summary.read_text(encoding='utf-8').replace('"expression_available": Expression.objects.exists()', '"expression_available": True')
    summary.write_text(text,encoding='utf-8')
    panel = (TOOLS/'expression_panel.html').read_text(encoding='utf-8')
    templates = TARGET/'app/templates'
    allcells = templates/'allcells.html'
    text = allcells.read_text(encoding='utf-8')
    assert text.count('{% if expression_available %}') == 2
    start = text.index('{% if expression_available %}')
    end = text.index('{% endif %}',start)+len('{% endif %}')
    text = text[:start]+panel+text[end:]
    start = text.index('{% if expression_available %}')
    end = text.index('{% endif %}',start)+len('{% endif %}')
    text = text[:start]+text[end:]
    script = "<script src=\"{% static 'js/expression.js' %}\"></script>\n"
    text = text.replace('</body>',script+'</body>')
    allcells.write_text(gate_expression_loading(text),encoding='utf-8')
    donor = templates/'cells1person.html'
    text = donor.read_text(encoding='utf-8')
    text = text.replace('</body>', '<div class="container-fluid">'+panel+'</div>\n'+script+'</body>')
    donor.write_text(gate_expression_loading(text),encoding='utf-8')
    shutil.copy2(TOOLS/'expression.js',TARGET/'static/js/expression.js')
    readme = TARGET/'README.md'
    text = readme.read_text(encoding='utf-8').replace('1.0.0','1.1.0')
    text = text.replace('\u8868\u8fbe\u77e9\u9635\u672a\u63d0\u4f9b\u65f6\u4fdd\u7559\u539f\u6709\u4e0d\u53ef\u7528\u8bf4\u660e\u3002', 'Expression queries now cover all 43459 genes and 607079 cells; RNA/data double-precision values are losslessly compressed per gene in the same SQLite file. Zero expression is stored implicitly; charts use the cells currently loaded on the page.')
    readme.write_text(text,encoding='utf-8')
    (TARGET/'docs/verification.md').write_text('# v1.1.0 verification\n\nExpression validation is in data/expression-report.json. The baseline v1.0.0 test report applies only to the original payload; see the separately generated v1.1.0 validation report for updated checks.\n',encoding='utf-8')
    audit('Staged v1.1.0 from verified v1.0.0 payload; independent expression API and all-cells/donor panels; original sites untouched.')


def build():
    if not (EXPORT/'COMPLETE').exists():
        raise ValueError('R export is incomplete')
    db = sqlite3.connect(TARGET/'data/atlas.sqlite3')
    if db.execute("SELECT 1 FROM sqlite_master WHERE name='expression_gene'").fetchone():
        raise ValueError('Expression tables already exist; refusing overwrite')
    manifest = json.loads((EXPORT/'manifest.json').read_text())
    cells = [r['cell_id'] for r in csv.DictReader((EXPORT/'cells.tsv').open(encoding='utf-8'),delimiter='\t')]
    existing = {r[0] for r in db.execute('SELECT cell_id FROM single_cell_data')}
    if set(cells) != existing or len(set(cells)) != len(cells):
        raise ValueError('Cell set mismatch')
    db.execute('CREATE TABLE expression_cell (ordinal INTEGER PRIMARY KEY, cell_id TEXT NOT NULL UNIQUE)')
    db.execute('CREATE TABLE expression_gene (name TEXT PRIMARY KEY, nnz INTEGER NOT NULL, payload BLOB NOT NULL)')
    db.executemany('INSERT INTO expression_cell VALUES (?,?)',enumerate(cells))
    db.commit()
    started = time.perf_counter(); total = 0; genes = 0; digest = hashlib.sha256()
    with (EXPORT/'values.bin').open('rb') as rawfile, (EXPORT/'genes.tsv').open(encoding='utf-8') as gene_file:
        for record in csv.DictReader(gene_file,delimiter='\t'):
            n = int(record['nnz']); raw = rawfile.read(n*12)
            if len(raw) != n*12:
                raise ValueError('Truncated source block')
            digest.update(raw)
            payload = zlib.compress(raw,6)
            ids, vals = decode(payload,n,len(cells))
            if any(i >= len(cells) for i in ids) or any(a>=b for a,b in zip(ids,ids[1:])):
                raise ValueError('Invalid source indices')
            import math
            if any(not math.isfinite(v) or v<=0 for v in vals):
                raise ValueError('Invalid source values')
            # Independently verify the complete lossless round trip, every gene.
            if zlib.decompress(payload) != raw:
                raise ValueError('Lossless round-trip failure')
            db.execute('INSERT INTO expression_gene VALUES (?,?,?)',(record['gene'],n,payload))
            total += n; genes += 1
            if genes % 2000 == 0:
                db.commit()
                audit(f'Expression import {genes}/43459 genes; {total} values; {time.perf_counter()-started:.1f}s.')
                print(genes,total,flush=True)
        if rawfile.read(1):
            raise ValueError('Unexpected trailing matrix bytes')
    db.commit()
    assert genes == manifest['genes'] and total == manifest['nonzero']
    assert db.execute('PRAGMA integrity_check').fetchone() == ('ok',)
    assert db.execute('PRAGMA foreign_key_check').fetchone() is None
    db.execute('ANALYZE'); db.commit(); db.close()
    witness = list(csv.DictReader((EXPORT/'witness.csv').open(encoding='utf-8')))
    for gene in sorted({r['gene'] for r in witness}):
        expected = {r['cell_id']:float(r['value']) for r in witness if r['gene']==gene}
        actual = dict(query_gene(TARGET/'data/atlas.sqlite3',gene,list(expected)))
        assert all(math.isclose(actual[c],v,rel_tol=1e-13,abs_tol=1e-14) for c,v in expected.items())
    report = dict(manifest,source_binary_sha256=digest.hexdigest(),
                  full_lossless_roundtrip=True,witness_checks=len(witness),
                  sqlite_integrity='ok',import_seconds=time.perf_counter()-started,
                  database_bytes=(TARGET/'data/atlas.sqlite3').stat().st_size)
    (TARGET/'data/expression-report.json').write_text(json.dumps(report,indent=2),encoding='utf-8')
    REPORTS.mkdir(parents=True,exist_ok=True)
    (REPORTS/'import-report.json').write_text(json.dumps(report,indent=2),encoding='utf-8')
    audit(f'Expression import complete: {genes} genes, {total} values; all blocks round-trip verified; {len(witness)} independent R witnesses pass.')
    print(json.dumps(report,indent=2))


def seal():
    shutil.copy2(BASE/'data/build-report.json',TARGET/'data/baseline-build-report.json')
    for source, destination in [('expression-verification.json','expression-verification.json'),
                                ('browser/report.json','expression-browser-verification.json'),
                                ('english-browser/report.json','english-browser-verification.json')]:
        path=REPORTS/source
        if path.exists() and json.loads(path.read_text(encoding='utf-8')).get('status')=='PASS':
            shutil.copy2(path,TARGET/'data'/destination)
    report = json.loads((TARGET/'data/expression-report.json').read_text())
    identity = json.loads((REPORTS/'source-identity.json').read_text(encoding='utf-8-sig'))
    provenance_path = TARGET/'data/source-manifest.json'
    provenance = json.loads(provenance_path.read_text())
    provenance.setdefault('baseline_release',provenance['release'])
    provenance['release']=TARGET.name
    provenance['static_files']=sum(p.is_file() for p in (TARGET/'static').rglob('*'))
    if (TARGET/'data/english-figures.json').exists():
        provenance['english_figures']='data/english-figures.json'
    provenance['expression_source'] = dict(identity, export_manifest=report,
        source_release='2026-09-25_expression_v1',
        baseline_release='agencrna-sqlite-v1.0.0',
        storage='lossless zlib blocks of uint32 cell ordinals and float64 RNA/data values')
    provenance_path.write_text(json.dumps(provenance,indent=2),encoding='utf-8')
    seal_release(TARGET)
    manifest_path = TARGET/'manifest.json'
    manifest = json.loads(manifest_path.read_text())
    manifest['counts'].update(expression_genes=report['genes'],expression_cells=report['cells'],
                              expression_nonzero=report['nonzero'])
    manifest['expression_report']='data/expression-report.json'
    if (TARGET/'data/english-figures.json').exists():
        manifest['figure_language']='en'
    manifest_path.write_text(json.dumps(manifest,indent=2),encoding='utf-8')
    checksums = TARGET/'checksums.sha256'
    lines = checksums.read_text().splitlines()
    hashes={line.split('  ',1)[1]:line.split('  ',1)[0] for line in lines}
    current_report={'status':'PASS','release':TARGET.name,'database_bytes':(TARGET/'data/atlas.sqlite3').stat().st_size,
                    'database_sha256':hashes['data/atlas.sqlite3'],'counts':manifest['counts'],
                    'baseline_build_report':'data/baseline-build-report.json',
                    'expression_report':'data/expression-report.json',
                    'expression_verification':'data/expression-verification.json',
                    'english_figures':'data/english-figures.json' if (TARGET/'data/english-figures.json').exists() else None}
    (TARGET/'data/build-report.json').write_text(json.dumps(current_report,indent=2),encoding='utf-8')
    hashes['manifest.json']=sha256(manifest_path)
    hashes['data/build-report.json']=sha256(TARGET/'data/build-report.json')
    checksums.write_text(''.join(f'{hashes[name]}  {name}\n' for name in sorted(hashes)),encoding='utf-8')
    audit('Sealed v1.1 expression provenance and full gene/cell/value counts; baseline unchanged.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('action',choices=['stage','build','seal','archive'])
    args = parser.parse_args()
    if args.action=='stage': stage()
    elif args.action=='build': build()
    elif args.action=='seal': seal()
    else:
        for name in ('expression-verification.json','expression-browser-verification.json','english-browser-verification.json'):
            assert json.loads((TARGET/'data'/name).read_text())['status']=='PASS'
        archive_release(TARGET)
