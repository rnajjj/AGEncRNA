"""Create an independent release from an authenticated baseline and small patch."""
import argparse
import hashlib
import json
from pathlib import Path, PurePosixPath
import shutil

def sha(path):
    with Path(path).open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()

def child(root, name):
    p = PurePosixPath(name)
    if not name or p.is_absolute() or '..' in p.parts or '\\' in name or ':' in name or '.runtime' in p.parts:
        raise ValueError('Unsafe payload path: ' + name)
    dest = root / name
    if not dest.resolve().is_relative_to(root.resolve()):
        raise ValueError('Path escapes release: ' + name)
    cursor = dest
    while cursor != root:
        if cursor.is_symlink(): raise ValueError('Symlink in payload: ' + name)
        cursor = cursor.parent
    return dest

def apply_patch(base, target, patch):
    base, target, patch = map(lambda p: Path(p).absolute(), (base,target,patch))
    if base.is_symlink() or target.is_symlink() or patch.is_symlink():
        raise ValueError('Release roots must not be symlinks')
    base, target, patch = base.resolve(), target.resolve(), patch.resolve()
    stage = target.with_name(target.name + '.installing')
    if target.exists() or stage.exists(): raise FileExistsError('Target or staging directory exists')
    if target.is_relative_to(base) or base.is_relative_to(target) or target.is_relative_to(patch):
        raise ValueError('Overlapping release paths')
    spec = json.loads((patch / 'patch.json').read_text(encoding='utf-8'))
    if sha(base / 'checksums.sha256') != spec['base_index_sha256']:
        raise ValueError('Wrong baseline checksum index')
    old = {}
    for line in (base / 'checksums.sha256').read_text(encoding='utf-8').splitlines():
        digest, name = line.split('  ', 1)
        if name in old: raise ValueError('Duplicate base file')
        old[name] = digest
        if sha(child(base, name)) != digest: raise ValueError('Modified baseline: ' + name)
    target_files = spec['target_files']
    supplied = set(spec['payload_files'])
    if not supplied.issubset(target_files): raise ValueError('Unexpected patch files')
    if 'checksums.sha256' in target_files: raise ValueError('Checksum index must be generated')
    sources = {}
    for name, digest in target_files.items():
        child(stage, name)
        if name not in supplied and old.get(name) != digest:
            raise ValueError('Missing changed payload: ' + name)
        source = child(patch / 'payload', name) if name in supplied else child(base, name)
        if sha(source) != digest: raise ValueError('Corrupt source: ' + name)
        sources[name] = source
    stage.mkdir(parents=True, exist_ok=False)
    for name, source in sources.items():
        dest = child(stage, name)
        dest.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(source, dest)
        if sha(dest) != target_files[name]: raise ValueError('Copy verification failed: ' + name)
    (stage / 'checksums.sha256').write_text(''.join(f'{digest}  {name}\n' for name,digest in sorted(target_files.items())), encoding='utf-8')
    if target.exists(): raise FileExistsError(target)
    stage.rename(target)
    print('PASS: independent release created at ' + str(target), flush=True)

if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--base', required=True, type=Path)
    parser.add_argument('--target', required=True, type=Path)
    args = parser.parse_args()
    apply_patch(args.base, args.target, Path(__file__).resolve().parent)
