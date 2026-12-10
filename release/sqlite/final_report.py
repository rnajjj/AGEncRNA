"""Finalize release evidence only after both actual ZIP relocation checks pass."""
import json
from pathlib import Path
from urllib.request import build_opener, ProxyHandler

from build_release import ROOT, DEFAULT_RELEASE, REPORTS, sha256, verify_package, source_fingerprints, audit

release = DEFAULT_RELEASE
archive = release.parent / (release.name + '.zip')
archive_hash = sha256(archive)
sealed = verify_package(release, {'manifest.json','data/atlas.sqlite3','launch.py','start.bat','start.sh'})
reports = {}
for name, relative in {
    'full_data':'full-data-verification.json',
    'comparison':'final-comparison/comparison.json',
    'browser':'browser/summary.json',
    'windows_relocation':'relocation-windows-final3.json',
    'linux_relocation':'relocation-linux-final3.json',
}.items():
    reports[name] = json.loads((REPORTS/relative).read_text(encoding='utf-8'))
    assert reports[name]['status']=='PASS', (name, reports[name]['status'])
for name in ['windows_relocation','linux_relocation']:
    assert reports[name]['archive_sha256']==archive_hash
    assert reports[name]['start_wrapper_tested'] and reports[name]['relocated_environment_rebuilt']
    assert [phase['phase'] for phase in reports[name]['checks']]==['extracted','moved']
assert source_fingerprints()==json.loads((REPORTS/'mysql-source-baseline.json').read_text(encoding='utf-8'))
database_hash = sha256(release/'data/atlas.sqlite3')
assert database_hash==json.loads((release/'data/build-report.json').read_text(encoding='utf-8'))['database_sha256']
opener = build_opener(ProxyHandler({}))
site_status={}
for name,port in [('mysql',8000),('sqlite',8001)]:
    with opener.open(f'http://127.0.0.1:{port}/agencrna/homepage/',timeout=60) as response:
        assert response.status==200
        site_status[name]={'url':response.url,'status':response.status,'html_bytes':len(response.read())}
result={'status':'PASS','release':release.name,'archive':archive.name,
        'archive_bytes':archive.stat().st_size,'archive_sha256':archive_hash,
        'database_bytes':(release/'data/atlas.sqlite3').stat().st_size,'database_sha256':database_hash,
        'payload_files':len(sealed),'mysql_source_unchanged':True,'sites':site_status,
        'actual_final_zip_verified_on':['Windows Python3.12.3','WSL Ubuntu Python3.12.3'],
        'chrome':'BLOCKED_BY_POLICY; not counted as passed',
        'edge':'PASS desktop1440/mobile390; atlas and candidate workflows',
        'backend_equivalence':reports['comparison']['status']}
(REPORTS/'final-status.json').write_text(json.dumps(result,indent=2),encoding='utf-8')
lines=['# SQLite standalone release acceptance and comparison','',
       'The standalone release package is complete; the original MySQL code, database configuration and service are retained. Both versions have been started.','',
       f'- SQLite: http://127.0.0.1:8001/agencrna/homepage/',
       f'- MySQL: http://127.0.0.1:8000/agencrna/homepage/',
       f'- Release directory: `releases/{release.name}/`',
       f'- Migration file: `releases/{archive.name}` ({archive.stat().st_size/1024/1024:.2f} MiB), with a SHA256 file alongside.','',
       '## Data, features and migration','',
       '607,079 cells, 26,634 markers, 19 candidate associations, 3,800 partners and 53,006 enrichment results were verified field by field with consistent results; the 38 candidate images and the marker TSV match the source files.',
       'The MySQL/SQLite comparison found no differences in the tested data, filtering, pagination or sorting. SQLite text marker sorting uses NOCASE to be compatible with the existing ASCII labels.',
       'The final single ZIP completed offline start, stop, migration to paths containing Chinese characters and spaces, environment rebuilding and restart on Windows and WSL Ubuntu with start.bat/start.sh; the database hash was unchanged before and after migration. Both test instances have been stopped.',
       'The runtime directory uses an independent environment ID generated from location, interpreter and dependencies, so migration does not require renaming or deleting old environments.',
       'Edge desktop/mobile figures, filtering, CSV download and navigation passed. Chrome is restricted by a machine-enforced profile directory policy and could not be launched in isolation; this is explicitly listed as a blocker and not counted as passed.','',
       '## Query speed','',
       'Same Python/Django version, median of 5 measurements after 1 warm-up per item; DEBUG query logging was turned off for both backends and the original service settings were not changed.',
       '| Backend operation | MySQL (ms) | SQLite (ms) |','|---|---:|---:|']
for name,values in reports['comparison']['timings'].items():
    lines.append(f"| {name} | {values['mysql']['median_ms']:.2f} | {values['sqlite']['median_ms']:.2f} |")
lines += ['', 'SQLite donor and marker queries are faster and whole-cohort statistics slightly slower; the main benefit this time is removing the separate MySQL service and the data import during deployment.', '',
          '### Independently recorded HTTP responses','',
          'The following include server and serialization overhead; the original site uses the Django development server and the SQLite version uses Waitress, so the difference cannot be entirely attributed to the database. HTML/API response time is not equal to the full first-screen time in a browser.','',
          '| Page/API | Original MySQL site (ms) | SQLite version (ms) |','|---|---:|---:|']
http=reports['comparison']['http_timings_separate']
for name in http['mysql_devserver']:
    lines.append(f"| {name} | {http['mysql_devserver'][name]['median_ms']:.2f} | {http['sqlite_waitress'][name]['median_ms']:.2f} |")
lines += ['', '## Usage and scope','',
          'To migrate, copy the ZIP and extract it; on Windows double-click start.bat, on Linux run sh start.sh. The target machine needs 64-bit Python 3.12 and venv/ensurepip; dependencies are carried in the package, with no network download needed. Python 3.13 was not an environment actually run this time.',
          'Code, data, static resources and the offline installation packages are stored in separate directories, and all runtime files are under .runtime; the ZIP contains no virtual environment, private configuration, research objects or MySQL files.',
          'The original state of the expression matrix not being imported is retained. This is currently a local standalone release/comparison version and the official site was not updated; public HTTPS, supported dependency versions and regional network conditions still need separate verification at deployment.','',
          'Evidence: full-data-verification.json, final-comparison/, browser/, relocation-windows-final3.json, relocation-linux-final3.json, final-status.json. The history of failures and repairs is kept in the original logs; current results are as per the final files above.',
          'Original operation record: change.log in the workspace root.']
(REPORTS/'comparison.md').write_text('\n'.join(lines)+'\n',encoding='utf-8')
audit(f'FINAL PASS: independent SQLite release {archive.name}, archiveSHA256={archive_hash}; actualfinalZIP Windows+LinuxwrapperrelocationPASS; EdgePASS; Chromepolicyblocked; MySQLunchanged; sites8000/8001HTTP200. Evidence=local_env/reports/sqlite-release/comparison.md.')
print(json.dumps(result,indent=2))
