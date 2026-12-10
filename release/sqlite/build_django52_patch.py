"""Build the v1.1.1 offline delta; scientific payload stays byte-identical."""
import os
import json
from pathlib import Path
import shutil
import zipfile
from apply_upgrade_patch import sha, apply_patch

ROOT = Path(os.environ["AGENCRNA_ROOT"]).resolve()
BASE = ROOT / 'releases/agencrna-sqlite-v1.1.0'
TARGET = ROOT / 'releases/agencrna-sqlite-v1.1.1'
PATCH = ROOT / 'releases/patches/agencrna-v1.1.0-to-v1.1.1'
patch_payload = PATCH / 'payload'
patch_payload.mkdir(parents=True, exist_ok=False)
old = dict((name, digest) for digest,name in (line.split('  ',1) for line in (BASE/'checksums.sha256').read_text().splitlines()))
files = {name:digest for name,digest in old.items() if not name.startswith('wheels/')}
pins = {'django':'5.2.17', 'asgiref':'3.12.1', 'sqlparse':'0.6.0', 'tzdata':'2026.4', 'waitress':'3.0.2', 'whitenoise':'6.12.0'}
lock = ['# Offline pinned wheels for Django 5.2 LTS.']
supplied = []
for name,version in pins.items():
    source_dir = ROOT/'local_env/django52-upgrade/wheels' if name not in ('waitress','whitenoise') else BASE/'wheels'
    source, = source_dir.glob(f'{name}-{version}-*.whl')
    rel = 'wheels/' + source.name
    dest = patch_payload/rel
    dest.parent.mkdir(exist_ok=True)
    shutil.copy2(source, dest)
    digest = sha(dest)
    files[rel] = digest
    supplied.append(rel)
    lock.append(f'{name}=={version} --hash=sha256:{digest}')

manifest = json.loads((BASE/'manifest.json').read_text())
manifest.update(release=TARGET.name, framework='Django 5.2.17', parent_release=BASE.name)
manifest.pop('built_at',None)
source_manifest = json.loads((BASE/'data/source-manifest.json').read_text())
source_manifest['release'] = TARGET.name
source_manifest['wheels'] = [{'file':name, 'sha256':files[name]} for name in supplied]
source_manifest['framework_upgrade'] = {'base_index_sha256':sha(BASE/'checksums.sha256'), 'dependencies':pins, 'scientific_data_changed':False}
changes = {'requirements.lock':'\n'.join(lock)+'\n', 'manifest.json':json.dumps(manifest,indent=2)+'\n', 'data/source-manifest.json':json.dumps(source_manifest,indent=2)+'\n'}
for name,text in changes.items():
    dest = patch_payload/name
    dest.parent.mkdir(parents=True,exist_ok=True)
    dest.write_text(text,encoding='utf-8')
    files[name] = sha(dest)
    supplied.append(name)
spec = {'base_release':BASE.name, 'target_release':TARGET.name, 'base_index_sha256':sha(BASE/'checksums.sha256'), 'target_files':files, 'payload_files':supplied}
(PATCH/'patch.json').write_text(json.dumps(spec,indent=2),encoding='utf-8')
shutil.copy2(Path(__file__).with_name('apply_upgrade_patch.py'), PATCH/'apply_upgrade_patch.py')
apply_patch(BASE,TARGET,PATCH)
archive = PATCH.parent / (PATCH.name + '.zip')
with zipfile.ZipFile(archive,'x',compression=zipfile.ZIP_DEFLATED) as out:
    for path in sorted(PATCH.rglob('*')):
        if path.is_file(): out.write(path,PATCH.name+'/'+path.relative_to(PATCH).as_posix())
with zipfile.ZipFile(archive) as check:
    assert check.testzip() is None
(archive.parent/(archive.name+'.sha256')).write_text(f'{sha(archive)}  {archive.name}\n')
print(json.dumps({'patch':str(archive),'bytes':archive.stat().st_size,'sha256':sha(archive)},indent=2))
