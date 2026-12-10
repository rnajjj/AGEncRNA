"""Extract, start offline, move and restart the actual versioned release."""
import argparse
import csv
import hashlib
import io
import json
import os
import shutil
import re
from pathlib import Path
import subprocess
import sys
import tempfile
from urllib.error import HTTPError
from urllib.request import ProxyHandler, Request, build_opener
import zipfile

ROOT = Path(os.environ["AGENCRNA_ROOT"]).resolve()
OPENER = build_opener(ProxyHandler({}))
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('--label', choices=['windows','linux'], required=True)
parser.add_argument('--port', type=int, required=True)
parser.add_argument('--resume-move', action='store_true', help='Resume a stopped, already verified extraction after a filesystem permission failure')
parser.add_argument('--round', default='', help='Optional distinct evidence directory suffix')
parser.add_argument('--wrapper', action='store_true', help='Start through start.bat/start.sh')
parser.add_argument('--native-tmp', action='store_true', help='Use a fresh native Linux /tmp directory instead of a Windows mount')
parser.add_argument('--release-name', default='agencrna-sqlite-v1.0.0')
parser.add_argument('--expression', action='store_true', help='Also exercise the gene-expression endpoint')
args = parser.parse_args()
if not re.fullmatch(r'agencrna-sqlite-v\d+\.\d+\.\d+',args.release_name):
    parser.error('Invalid release name')
report_dir = ROOT/'local_env/reports/sqlite-release'
archive = ROOT/'releases'/f'{args.release_name}.zip'
if args.round and not re.fullmatch('[a-z0-9_-]{1,30}', args.round):
    parser.error('Round suffix must use lowercase ASCII letters, digits, hyphens or underscores')
suffix = '-' + args.round if args.round else ''
if args.native_tmp and (args.label!='linux' or os.name=='nt' or args.resume_move):
    parser.error('--native-tmp requires a fresh Linux run')
test_root = Path(tempfile.mkdtemp(prefix='agencrna-sqlite-relocation-')) if args.native_tmp else ROOT/'local_env/runtime/sqlite-relocation'
container = test_root/f'{args.label} \u8fc1\u79fb\u6d4b\u8bd5{suffix}'
moved = container.with_name(container.name+' moved')
if not args.resume_move and (container.exists() or moved.exists()):
    raise SystemExit('Relocation test refuses existing output paths.')
if not args.resume_move:
    container.mkdir(parents=True)
    with zipfile.ZipFile(archive) as bundle:
        needed=sum(item.file_size for item in bundle.infolist()) * 3 + 512 * 1024 * 1024
        if shutil.disk_usage(container).free < needed:
            raise RuntimeError('Insufficient free space for extraction, relocation fallback and private environments')
        for item in bundle.infolist():
            path = (container/item.filename).resolve()
            assert path.is_relative_to(container.resolve())
            assert not ((item.external_attr >> 16) & 0o170000) == 0o120000
        bundle.extractall(container)
release = container/args.release_name
environment = dict(os.environ)
environment.update(PIP_NO_INDEX='1', PIP_CONFIG_FILE=os.devnull,
                   HTTP_PROXY='http://127.0.0.1:9', HTTPS_PROXY='http://127.0.0.1:9',
                   PYTHONPATH=str(container/'nonexistent-original-project'))
environment.pop('DJANGO_SETTINGS_MODULE', None)
environment.pop('AGENCRNA_BUILD_RELEASE', None)
environment.pop('AGENCRNA_SECRET_KEY', None)
report = {'platform': args.label, 'python':sys.version, 'offline_install':True,
          'original_project_not_on_pythonpath':True, 'checks':[], 'status':'RUNNING'}
if args.resume_move:
    report=json.loads((report_dir/f'relocation-{args.label}{suffix}.json').read_text(encoding='utf-8'))
    assert [row['phase'] for row in report['checks']]==['extracted']
    assert container.exists() and not moved.exists()
    report['resumed_after_filesystem_permission_failure']=True
    if 'error' in report:
        report['previous_failure']=report.pop('error')


def run(command):
    cmd = [sys.executable,'-X','utf8',str(release/'launch.py'),command,'--port',str(args.port)]
    if command=='start' and args.wrapper:
        cmd = (['cmd.exe','/d','/c',r'.\start.bat'] if os.name=='nt' else ['sh',str(release/'start.sh')]) + ['--port',str(args.port),'--no-browser']
    result = subprocess.run(cmd, cwd=release, env=environment,
                            capture_output=True, text=True, encoding='utf-8')
    with (report_dir/f'relocation-{args.label}{suffix}.log').open('a',encoding='utf-8') as log:
        log.write(f'\n{command} in {release}\n'+result.stdout+result.stderr)
    if result.returncode:
        raise RuntimeError(f'Launcher {command} returned {result.returncode}; inspect relocation log')
    return result.stdout


def check_http():
    origin=f'http://127.0.0.1:{args.port}'
    result={}
    for path in ['/', '/healthz/', '/agencrna/homepage/', '/agencrna/catalog/',
                 '/agencrna/aging-ncrna/', '/agencrna/static/image/logo.png']:
        with OPENER.open(origin+path,timeout=45) as response:
            body=response.read()
            assert response.status==200
            result[path]={'status':response.status,'bytes':len(body)}
    req=Request(origin+'/agencrna/api/markers/',data=b'length=10&search%5Bvalue%5D=CD14+monocyte',method='POST')
    with OPENER.open(req,timeout=45) as response:
        markers=json.load(response)
        assert markers['recordsTotal']==26634 and all(row['cluster']=='CD14 monocyte' for row in markers['data'])
    with OPENER.open(origin+'/agencrna/api/person-dataset/?person_id=60',timeout=45) as response:
        assert sum(1 for line in response if line.strip())==18364
    for path in ['/data/atlas.sqlite3','/.runtime/config.json','/app/config/settings.py']:
        try:
            OPENER.open(origin+path,timeout=10)
        except HTTPError as exc:
            assert exc.code==404
        else:
            raise AssertionError('Private payload is publicly served')
    result.update(marker_total=26634, donor_rows=18364, private_paths_404=True)
    if args.expression:
        witness_path=ROOT/'data/website_exports/2026-09-25_expression_v1/witness.csv'
        with witness_path.open() as handle:
            witness=next(row for row in csv.DictReader(handle) if float(row['value'])>0)
        req=Request(origin+'/agencrna/api/expression/',data=json.dumps({'geneName':witness['gene'],'cells':[witness['cell_id']]}).encode(),headers={'Content-Type':'application/json'},method='POST')
        with OPENER.open(req,timeout=45) as response:
            actual=json.loads(response.read())
        import math
        assert actual['cell_id']==witness['cell_id'] and math.isclose(actual['value'],float(witness['value']),rel_tol=1e-13,abs_tol=1e-14)
        result['expression_witness']='PASS'
    return result


def file_hash(path):
    digest=hashlib.sha256()
    with path.open('rb') as handle:
        for block in iter(lambda:handle.read(8*1024*1024),b''):
            digest.update(block)
    return digest.hexdigest()


try:
    original_hash=file_hash(release/'data/atlas.sqlite3')
    for phase in (['moved'] if args.resume_move else ['extracted','moved']):
        if phase=='moved':
            assert container.resolve().is_relative_to(test_root.resolve())
            assert moved.resolve().is_relative_to(test_root.resolve())
            if args.label == 'linux' and not args.native_tmp:
                # A copy also tests relocation and avoids DrvFs directory-rename
                # restrictions; retain the stopped original as test evidence.
                shutil.copytree(container, moved, symlinks=True)
                report['relocation_method']='copy_directory'
            else:
                try:
                    container.rename(moved)
                    report['relocation_method']='rename_directory'
                except PermissionError:
                    # Windows scanners/mount ACLs may retain directory handles
                    # after the verified service has stopped. A retained-source
                    # copy exercises the same release-path change safely.
                    shutil.copytree(container, moved, symlinks=True)
                    report['relocation_method']='copy_after_rename_denied'
            release=moved/args.release_name
        run('check')
        try:
            run('start')
            run('status')
            report['checks'].append({'phase':phase, **check_http()})
        finally:
            run('stop')
        assert file_hash(release/'data/atlas.sqlite3')==original_hash
    environment_count = len([p for p in (release/'.runtime/environments').glob('*') if p.is_dir()])
    report.update(status='PASS', database_unchanged=True, native_linux_filesystem=args.native_tmp,
                  relocated_environment_rebuilt=(environment_count>=2 or bool(list((release/'.runtime').glob('venv.previous.*')))))
    assert report['relocated_environment_rebuilt']
except Exception as exc:
    report.update(status='FAIL', error=repr(exc))
    raise
finally:
    report['start_wrapper_tested']=args.wrapper
    report['archive_sha256']=file_hash(archive)
    (report_dir/f'relocation-{args.label}{suffix}.json').write_text(json.dumps(report,indent=2),encoding='utf-8')
    with (ROOT/'change.log').open('a',encoding='utf-8') as log:
        log.write(f'\nSQLite actual archive relocation {args.label}: {report["status"]}; extracted+Chinese/space moved paths; evidence=relocation-{args.label}{suffix}.json.\n')
print(json.dumps(report,indent=2))
