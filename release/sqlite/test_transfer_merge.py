"""Exercise the shipped PowerShell helper without duplicating the 5.75 GB ZIP."""
import os
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import tempfile

ROOT=Path(os.environ["AGENCRNA_ROOT"]).resolve()
with tempfile.TemporaryDirectory(dir=ROOT/'local_env/runtime',prefix='transfer-test-') as folder:
    root=Path(folder)
    data=bytes(range(256))*5000
    pieces=[data[i:i+500000] for i in range(0,len(data),500000)]
    manifest={'archive':'test.zip','archive_bytes':len(data),'archive_sha256':hashlib.sha256(data).hexdigest(),
              'parts':[{'name':f'test.part{i}','bytes':len(p),'sha256':hashlib.sha256(p).hexdigest()} for i,p in enumerate(pieces)]}
    (root/'parts.json').write_text(json.dumps(manifest),encoding='utf-8')
    shutil.copy2(Path(__file__).with_name('merge_transfer.ps1'),root/'merge.ps1')
    def run(*args):
        return subprocess.run(['powershell.exe','-NoProfile','-ExecutionPolicy','Bypass','-File',str(root/'merge.ps1'),*args],capture_output=True)
    assert run('-VerifyAvailable').returncode!=0
    for i,p in enumerate(pieces[:2]):(root/f'test.part{i}').write_bytes(p)
    assert run('-VerifyAvailable').returncode==0
    assert run().returncode!=0 and not (root/'test.zip').exists()
    (root/'test.part2').write_bytes(pieces[2])
    result=run()
    assert result.returncode==0,result.stderr.decode(errors='replace')
    assert (root/'test.zip').read_bytes()==data
    assert run().returncode!=0,'Must refuse overwrite'
    damaged=bytearray(pieces[0]);damaged[0]^=1
    (root/'test.part0').write_bytes(damaged)
    assert run('-VerifyAvailable').returncode!=0,'Must reject corrupted part'
print('PASS: no parts, round-one verification, missing part, exact merge, overwrite refusal, corrupt part')
