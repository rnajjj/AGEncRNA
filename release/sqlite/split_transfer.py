"""Losslessly split the sealed ZIP for two-round transfer through a 5 GB quota."""
import os
import hashlib
import argparse
import json
from pathlib import Path
import shutil
from datetime import datetime

ROOT = Path(os.environ["AGENCRNA_ROOT"]).resolve()
SOURCE = ROOT/'releases/agencrna-sqlite-v1.1.0.zip'
EXPECTED = '41623c259c69c1efebd377d1dba2020f8102a06155daad2126c6d075eed6f058'


def digest(path):
    value = hashlib.sha256()
    with path.open('rb') as handle:
        for block in iter(lambda: handle.read(8*1024*1024), b''): value.update(block)
    return value.hexdigest()


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--scheme',choices=['two-round','cloud-todesk'],default='cloud-todesk')
    args=parser.parse_args()
    dest_name='agencrna-sqlite-v1.1.0' if args.scheme=='two-round' else 'agencrna-sqlite-v1.1.0-cloud-todesk'
    DEST=ROOT/'releases/transfer'/dest_name
    PART_BYTES=2_000_000_000 if args.scheme=='two-round' else 4_990_000_000
    DEST.mkdir(parents=True, exist_ok=False)
    parts = []; whole = hashlib.sha256()
    with SOURCE.open('rb') as source:
        remaining = SOURCE.stat().st_size
        while remaining:
            name = SOURCE.name + f'.part{len(parts)+1:03}'
            path = DEST/name
            size = min(PART_BYTES, remaining); left = size; part_hash = hashlib.sha256()
            with path.open('xb') as target:
                while left:
                    block = source.read(min(left, 8*1024*1024))
                    if not block: raise ValueError('Source truncated')
                    target.write(block); part_hash.update(block); whole.update(block); left -= len(block)
            assert digest(path) == part_hash.hexdigest(), name
            parts.append(dict(name=name, bytes=size, sha256=part_hash.hexdigest()))
            remaining -= size
            print(f'Verified {name}: {size} bytes', flush=True)
        assert not source.read(1), 'Source grew while splitting'
    assert whole.hexdigest() == EXPECTED, 'Source is not the final release'
    manifest = dict(archive=SOURCE.name, archive_bytes=SOURCE.stat().st_size,
                    archive_sha256=EXPECTED, parts=parts)
    (DEST/'parts.json').write_text(json.dumps(manifest, indent=2)+'\n', encoding='utf-8')
    (DEST/'parts.sha256').write_text(''.join(f"{p['sha256']}  {p['name']}\n" for p in parts), encoding='ascii')
    shutil.copy2(Path(__file__).with_name('merge_transfer.ps1'), DEST/'merge.ps1')
    with (ROOT/'change.log').open('a', encoding='utf-8') as log:
        log.write(f'\n[{datetime.now().astimezone().isoformat()}] transfer-parts: Scheme={args.scheme}; created and read-back verified {len(parts)} parts, {PART_BYTES} bytes maximum; source ZIP hash unchanged={EXPECTED}; output={DEST.relative_to(ROOT)}.\n')
    print('Split and all part read-back hashes PASS', flush=True)


if __name__ == '__main__': main()
