"""Gate delivery on persisted test results and fix artifact BASE/HEAD identities."""
import os
import hashlib
import json
from pathlib import Path
from apply_upgrade_patch import sha

ROOT = Path(os.environ["AGENCRNA_ROOT"]).resolve()
OUT = ROOT/'local_env/django52-upgrade'
BASE = ROOT/'releases/agencrna-sqlite-v1.1.0'
TARGET = ROOT/'releases/agencrna-sqlite-v1.1.1'
archive = ROOT/'releases/patches/agencrna-v1.1.0-to-v1.1.1.zip'
tests = json.loads((OUT/'test-results.json').read_text())
assert len(tests)==4 and all(r['exit_code']==0 for r in tests)
reports = {name:json.loads((OUT/name/'report.json').read_text()) for name in ['browser','english-browser']}
reports['linux'] = json.loads((OUT/'linux-report.json').read_text())
assert all(report['status']=='PASS' for report in reports.values())
assert reports['linux']['patch_sha256']==sha(archive)
for name in ['browser','english-browser']:
    for field in ['page_errors','http_errors','external_requests']: assert not reports[name][field]
def index(root):
    return dict((name,digest) for digest,name in (line.split('  ',1) for line in (root/'checksums.sha256').read_text().splitlines()))
old,new = index(BASE),index(TARGET)
changed = sorted(name for name in old.keys()|new.keys() if old.get(name)!=new.get(name))
assert all(name.startswith('wheels/') or name in ['manifest.json','data/source-manifest.json','requirements.lock'] for name in changed)
assert old['data/atlas.sqlite3']==new['data/atlas.sqlite3']
paths = ['scripts/release_sqlite/'+name for name in ['apply_upgrade_patch.py','build_django52_patch.py','test_upgrade_patch.py','check_django52_linux.py','check_expression_browser.py','check_english_browser.py','finalize_django52_patch.py']]
paths += ['deployment/linux-container/upgrade-v1.1.1.md']
snapshot = {name:sha(ROOT/name) for name in paths}
snapshot['PATCH_ZIP'] = sha(archive)
head = hashlib.sha256(json.dumps(snapshot,sort_keys=True).encode()).hexdigest()
result = {'status':'PASS','base_zip_sha256':'41623c259c69c1efebd377d1dba2020f8102a06155daad2126c6d075eed6f058','head_snapshot':head,'snapshot':snapshot,'patch_bytes':archive.stat().st_size,'changed_payload':changed,'scientific_data_unchanged':True,'unit_tests':31,'browser_checks':{name:len(reports[name]['checks']) for name in ['browser','english-browser']},'linux_offline_relocation':True,'remote_patch_applied':False}
(OUT/'delivery.json').write_text(json.dumps(result,indent=2),encoding='utf-8')
prompt = f'''# Django upgrade independent review prompt

Please review this v1.1.0 → v1.1.1 offline patch read-only in a new Codex conversation, without modifying files or launching extra agents. The root directory is not a Git repository; the following are fixed artifact snapshots, not fabricated commits.

- BASE ZIP SHA256: {result['base_zip_sha256']}
- HEAD artifact snapshot SHA256: {head}
- Specific file SHA256s, change list and verification results: `local_env/django52-upgrade/delivery.json`.
- Actual patch ZIP SHA256: {sha(archive)}.

First verify the snapshots, then review apply_upgrade_patch.py, build_django52_patch.py, the corresponding installer tests, and upgrade-v1.1.1.md. Focus on: rejecting wrong baselines/bad shards/path escapes/existing targets, complete copying and atomic publishing, not copying runtime secrets, not changing old versions; pinned offline dependencies and new environment selection; whether the database and application are byte-identical; whether the remote commands preserve the old service and the rollback path. Tests: 31 unit/page regressions, the expression browser, the English browser, and Linux offline installation of the actual ZIP and restart after relocation.

Review the early failures and corrections in the logs; do not treat local verification as completion of the server upgrade. Do not re-review the old scientific analyses from scratch; if cross-module effects are found, trace the specific dependencies. Output issues ordered by severity, evidence paths and missing verification; even with no issues, state the actual review scope clearly. The independent review is still to be run by the user in a new conversation.
'''
(ROOT/'deployment/linux-container/review-django52-patch.md').write_text(prompt,encoding='utf-8')
print(json.dumps({k:v for k,v in result.items() if k not in ['snapshot','changed_payload']},indent=2))
