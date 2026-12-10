"""Refresh only small release reports, retaining compressed matrix bytes, then verify all payloads."""
import os
import hashlib
from pathlib import Path
import shutil
import subprocess
import zipfile
from build_release import audit,sha256

ROOT=Path(os.environ["AGENCRNA_ROOT"]).resolve()
RELEASE=ROOT/'releases/agencrna-sqlite-v1.1.0'
ARCHIVE=RELEASE.parent/(RELEASE.name+'.zip')
def parse(text):return {line.split('  ',1)[1]:line.split('  ',1)[0] for line in text.splitlines()}
expected=parse((RELEASE/'checksums.sha256').read_text())
with zipfile.ZipFile(ARCHIVE) as bundle:
    previous=parse(bundle.read(RELEASE.name+'/checksums.sha256').decode())
assert not set(previous)-set(expected),'Metadata refresh cannot remove payload files'
changed={name for name,digest in expected.items() if previous.get(name)!=digest}
allowed={'manifest.json','data/build-report.json','data/baseline-build-report.json','data/source-manifest.json'}
assert changed <= allowed,changed
program=shutil.which('zip')
if not program:raise RuntimeError('Info-ZIP required for bounded metadata refresh')
files=[RELEASE.name+'/'+name for name in sorted(changed|{'checksums.sha256'})]
print('Updating only:',files,flush=True)
subprocess.run([program,'-q','-u',str(ARCHIVE),*files],cwd=RELEASE.parent,check=True)
with zipfile.ZipFile(ARCHIVE) as bundle:
    names=bundle.namelist()
    assert len(names)==len(set(names))==len(expected)+1
    assert set(names)=={RELEASE.name+'/'+name for name in set(expected)|{'checksums.sha256'}}
    assert bundle.read(RELEASE.name+'/checksums.sha256')==(RELEASE/'checksums.sha256').read_bytes()
    for name,digest in expected.items():
        check=hashlib.sha256()
        with bundle.open(RELEASE.name+'/'+name) as stream:
            for block in iter(lambda:stream.read(8*1024*1024),b''):check.update(block)
        assert check.hexdigest()==digest,name
archive_hash=sha256(ARCHIVE)
(ARCHIVE.parent/(ARCHIVE.name+'.sha256')).write_text(f'{archive_hash}  {ARCHIVE.name}\n',encoding='utf-8')
audit(f'Refreshed archive metadata without recompressing matrix; every payload SHA256/CRC reverified. ZIP SHA256={archive_hash}.')
print(archive_hash,flush=True)
