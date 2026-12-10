"""Test the delivered delta archive on native Linux, offline and read-only."""
import csv
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import time
from urllib.request import build_opener, ProxyHandler, Request
import zipfile

assert sys.platform == 'linux'
ROOT = Path(os.environ["AGENCRNA_ROOT"]).resolve()
OUT = ROOT/'local_env/django52-upgrade'
work = Path(tempfile.mkdtemp(prefix='agencrna-django52-'))
archive = ROOT/'releases/patches/agencrna-v1.1.0-to-v1.1.1.zip'
with zipfile.ZipFile(archive) as bundle: bundle.extractall(work)
patch = work/'agencrna-v1.1.0-to-v1.1.1'
target = work/'agencrna-sqlite-v1.1.1'
env = dict(os.environ, PIP_NO_INDEX='1', HTTP_PROXY='http://127.0.0.1:9', HTTPS_PROXY='http://127.0.0.1:9')
report = {'status':'RUNNING','work':str(work),'patch_sha256':hashlib.file_digest(archive.open('rb'),'sha256').hexdigest()}
opener = build_opener(ProxyHandler({}))
def run(args):
    with (OUT/'linux.log').open('a') as log:
        subprocess.run(args,env=env,stdout=log,stderr=subprocess.STDOUT,check=True)
def launch(*args): run([sys.executable,'-B',str(target/'launch.py'),*args])
try:
    run([sys.executable,'-B',str(patch/'apply_upgrade_patch.py'),'--base',str(ROOT/'releases/agencrna-sqlite-v1.1.0'),'--target',str(target)])
    launch('check')
    launch('start','--port','8006')
    health = json.load(opener.open('http://127.0.0.1:8006/healthz/',timeout=15))
    assert health == {'status':'ok','backend':'sqlite','read_only':True}
    with (ROOT/'data/website_exports/2026-09-25_expression_v1/witness.csv').open() as handle:
        witness = next(r for r in csv.DictReader(handle) if float(r['value'])>0)
    request = Request('http://127.0.0.1:8006/agencrna/api/expression/',data=json.dumps({'geneName':witness['gene'],'cells':[witness['cell_id']]}).encode(),headers={'Content-Type':'application/json'})
    row = json.loads(opener.open(request,timeout=30).read())
    assert abs(row['value']-float(witness['value'])) < 1e-12
    report['positive_expression'] = row
    launch('stop')
    moved = work/'moved-release'
    target.rename(moved)
    target = moved
    launch('start','--port','8006')
    assert json.load(opener.open('http://127.0.0.1:8006/healthz/',timeout=15)) == health
    report.update(status='PASS',offline_install=True,relocation_restart=True,health=health)
finally:
    if (target/'.runtime').exists():
        try: launch('stop')
        except Exception as exc: report['stop_error']=str(exc)
    (OUT/'linux-report.json').write_text(json.dumps(report,indent=2))
    print(json.dumps(report,indent=2))
