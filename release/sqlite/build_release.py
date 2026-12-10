"""Build a whitelisted, relocatable release without touching the MySQL site."""
import os
import argparse
import csv
from datetime import datetime
import gzip
import hashlib
import json
import math
from pathlib import Path, PureWindowsPath
import re
import shutil
import zipfile

ROOT = Path(os.environ["AGENCRNA_ROOT"]).resolve()
TOOLS = Path(__file__).resolve().parent
SOURCE = ROOT / 'ncRNAdatabase'
DEFAULT_RELEASE = ROOT / 'releases/agencrna-sqlite-v1.0.0'
REPORTS = ROOT / 'local_env/reports/sqlite-release'
TABLE_PACKAGE = ROOT / 'data/website_exports/2026-09-23_v1'
MARKER_PACKAGE = ROOT / 'data/website_exports/2026-09-24_markers_v1'
PINS = {'Django': '5.1.7', 'asgiref': '3.8.1', 'sqlparse': '0.5.3',
        'tzdata': '2025.1', 'waitress': '3.0.2', 'whitenoise': '6.12.0'}
MODULES = ['__init__.py', 'apps.py', 'models.py', 'views.py', 'candidate_views.py', 'atlas_summary.py']
TEMPLATES = ['homepage.html', 'allcells.html', 'cells1person.html', 'catalog.html',
             'about.html', 'aging_base.html', 'aging_candidates.html', 'aging_candidate_detail.html']


def audit(message):
    with (ROOT / 'change.log').open('a', encoding='utf-8') as stream:
        stream.write(f'\n[{datetime.now().astimezone().isoformat()}] sqlite-release: {message}\n')


def sha256(path):
    digest = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(8 * 1024 * 1024), b''):
            digest.update(block)
    return digest.hexdigest()


def safe_child(root, relative):
    relative = str(relative).replace('\\', '/')
    if not relative or relative.startswith('/') or PureWindowsPath(relative).drive or '..' in relative.split('/'):
        raise ValueError(f'Invalid relative path: {relative}')
    result = (Path(root) / relative).resolve()
    if not result.is_relative_to(Path(root).resolve()):
        raise ValueError('Path escapes root')
    return result


def payload_allowed(path):
    path = Path(path)
    forbidden_parts = {'.runtime', '.git', '.idea', '.venv', 'venv', '__pycache__', 'management'}
    return (not forbidden_parts.intersection(path.parts)
            and path.name not in {'.env', 'credentials.json', 'website_import.py', 'website_markers.py'}
            and path.suffix.lower() not in {'.pyc', '.rds', '.rdata', '.r', '.log', '.ibd'})


def typed_value(value, kind, nullable=False):
    if value == '' and nullable:
        return None
    if kind == 'str':
        return value
    if kind == 'bool':
        if value not in ('0', '1'):
            raise ValueError('Boolean must be 0 or 1')
        return value == '1'
    if kind == 'int':
        if not re.fullmatch(r'-?\d+', value):
            raise ValueError('Integer required')
        return int(value)
    if kind == 'float':
        result = float(value)
        if not math.isfinite(result):
            raise ValueError('Finite number required')
        return result
    raise ValueError(f'Unknown type: {kind}')


def stream_csv(path, columns):
    with Path(path).open(encoding='utf-8-sig', newline='') as stream:
        reader = csv.DictReader(stream)
        if reader.fieldnames != list(columns):
            raise ValueError(f'Unexpected header: {path}')
        for row in reader:
            if None in row or any(value is None for value in row.values()):
                raise ValueError(f'Malformed row: {path}:{reader.line_num}')
            yield row


def verify_package(root, required):
    root = Path(root)
    checksums = {}
    for line in (root / 'checksums.sha256').read_text(encoding='utf-8-sig').splitlines():
        digest, relative = line.split('  ', 1)
        if not re.fullmatch('[0-9a-f]{64}', digest) or relative in checksums:
            raise ValueError('Invalid/duplicate checksum')
        if sha256(safe_child(root, relative)) != digest:
            raise ValueError(f'Source hash mismatch: {relative}')
        checksums[relative] = digest
    if not set(required) <= checksums.keys():
        raise ValueError('Required source file is not sealed')
    return checksums


def source_fingerprints():
    paths = list((SOURCE / 'app02').rglob('*.py'))
    paths += list((SOURCE / 'templates').glob('*.html'))
    paths += [SOURCE / 'ncRNAdatabase/settings.py', SOURCE / 'ncRNAdatabase/urls.py', ROOT / 'local_env/local_settings.py']
    return {p.relative_to(ROOT).as_posix(): sha256(p) for p in sorted(paths) if '__pycache__' not in p.parts}


def copy_file(source, target):
    target.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(source, target)


def copy_static(target):
    source_static = SOURCE / 'static'
    queue = set()
    for template in TEMPLATES:
        text = (SOURCE / 'templates' / template).read_text(encoding='utf-8')
        queue.update(value.lstrip('/') for value in re.findall(r'''{%\s*static\s+['"]([^'"]+)['"]\s*%}''', text))
    queue.update(p.relative_to(source_static).as_posix() for p in (source_static / 'vendor').rglob('*') if p.is_file())
    queue.update(p.relative_to(source_static).as_posix() for p in (source_static / 'aging_ncrna/2026-09-23_v1').glob('*.png'))
    seen = set()
    while queue:
        relative = queue.pop()
        if relative in seen:
            continue
        seen.add(relative)
        path = safe_child(source_static, relative)
        if not path.is_file():
            raise FileNotFoundError(f'Missing static dependency: {relative}')
        copy_file(path, safe_child(target / 'static', relative))
        if path.suffix.lower() == '.css':
            text = re.sub(r'/\*.*?\*/', '', path.read_text(encoding='utf-8-sig'), flags=re.S)
            refs = re.findall(r'''url\(\s*['"]?([^)'"\s]+)['"]?\s*\)''', text)
            refs += re.findall(r'''@import\s+['"]([^'"]+)['"]''', text)
            for ref in refs:
                if ref.startswith(('data:', '#')):
                    continue
                if re.match(r'^(https?:)?//', ref):
                    raise ValueError(f'External runtime CSS dependency: {relative} -> {ref}')
                ref = ref.split('?', 1)[0].split('#', 1)[0]
                dependency = (path.parent / ref).resolve()
                if not dependency.is_relative_to(source_static.resolve()):
                    raise ValueError('CSS path escapes static root')
                queue.add(dependency.relative_to(source_static).as_posix())
    return len(seen)


def stage_release(target):
    target = Path(target).resolve()
    if target.exists():
        raise FileExistsError(f'Release already exists: {target}')
    audit('Staging independent SQLite release; preserving current MySQL site and sealed sources.')
    hashes = verify_package(TABLE_PACKAGE, {'tables/single_cell_data.csv', 'mappings/sample_sources.csv'})
    marker_hashes = verify_package(MARKER_PACKAGE, {'findallmarkers_full.csv'})
    REPORTS.mkdir(parents=True, exist_ok=True)
    baseline = source_fingerprints()
    (REPORTS / 'mysql-source-baseline.json').write_text(json.dumps(baseline, indent=2), encoding='utf-8')
    target.mkdir(parents=True)
    for path in (TOOLS / 'runtime').rglob('*'):
        if path.is_file() and payload_allowed(path.relative_to(TOOLS / 'runtime')):
            copy_file(path, target / path.relative_to(TOOLS / 'runtime'))
    for name in MODULES:
        copy_file(SOURCE / 'app02' / name, target / 'app/app02' / name)
    for folder in ('migrations', 'templatetags'):
        for path in (SOURCE / 'app02' / folder).glob('*.py'):
            copy_file(path, target / 'app/app02' / folder / path.name)
    for name in TEMPLATES:
        copy_file(SOURCE / 'templates' / name, target / 'app/templates' / name)
    helper = target / 'app/app02/atlas_summary.py'
    text = helper.read_text(encoding='utf-8')
    text, changes = re.subn(r'SOURCE_MAP = \(Path\(__file__\).*?sample_sources\.csv"\)',
                            'SOURCE_MAP = Path(settings.WEBSITE_SOURCE_MAP)', text, flags=re.S)
    if changes != 1:
        raise ValueError('Unexpected source-map implementation; inspect before adapting')
    text = text.replace('from django.db.models import Count', 'from django.conf import settings\nfrom django.db.models import Count')
    helper.write_text(text, encoding='utf-8')
    # MySQL's existing collation orders ASCII labels without case sensitivity;
    # SQLite's default BINARY collation would move cDC groups to later pages.
    views_path = target / 'app/app02/views.py'
    text = views_path.read_text(encoding='utf-8')
    text = text.replace('from django.db.models.functions import Random',
                        'from django.db.models.functions import Random, Collate')
    old = "    data = list(query.order_by(field, 'pk').values(*columns)[start:start + length])"
    new = "    order = Collate(columns[column], 'nocase') if column < 2 else field\n    if column < 2 and direction == 'desc':\n        order = order.desc()\n    data = list(query.order_by(order, 'pk').values(*columns)[start:start + length])"
    if text.count(old) != 1:
        raise ValueError('Unexpected marker sorting implementation')
    views_path.write_text(text.replace(old, new), encoding='utf-8')
    copy_file(TABLE_PACKAGE / 'mappings/sample_sources.csv', target / 'data/sample_sources.csv')
    assets = copy_static(target)
    lock = ['# Offline, pinned dependencies; hashes refer to bundled pure-Python wheels.']
    wheel_records = []
    for name, version in PINS.items():
        wheels = list((TOOLS / 'wheelhouse').glob(f'{name.lower()}-{version}-*.whl'))
        if len(wheels) != 1:
            raise ValueError(f'Exactly one wheel required: {name}=={version}')
        wheel = wheels[0]
        digest = sha256(wheel)
        copy_file(wheel, target / 'wheels' / wheel.name)
        lock.append(f'{name}=={version} --hash=sha256:{digest}')
        wheel_records.append({'name': name, 'version': version, 'wheel': wheel.name, 'sha256': digest})
    (target / 'requirements.lock').write_text('\n'.join(lock) + '\n', encoding='utf-8')
    provenance = {'release': target.name, 'source_packages': {
        TABLE_PACKAGE.name: sha256(TABLE_PACKAGE/'checksums.sha256'),
        MARKER_PACKAGE.name: sha256(MARKER_PACKAGE/'checksums.sha256')},
        'source_package_file_counts': [len(hashes), len(marker_hashes)],
        'website_source_sha256': baseline, 'wheels': wheel_records,
        'adaptations': ['Independent runtime config', 'Sample-source CSV resolves inside the release',
                        'SQLite marker text sorting uses NOCASE to preserve existing ASCII label ordering'],
        'static_files': assets}
    (target / 'data/source-manifest.json').write_text(json.dumps(provenance, indent=2), encoding='utf-8')
    audit(f'Staged {target.relative_to(ROOT)} with {assets} same-origin assets and six pinned wheels. No MySQL/source files changed.')
    return target


def seal_release(target):
    target = Path(target).resolve()
    baseline = json.loads((REPORTS / 'mysql-source-baseline.json').read_text(encoding='utf-8'))
    if source_fingerprints() != baseline:
        raise ValueError('MySQL source fingerprint changed')
    if not (target / 'data/atlas.sqlite3').is_file():
        raise FileNotFoundError('Build and validate the database before sealing')
    manifest = {'release': target.name, 'built_at': datetime.now().astimezone().isoformat(),
                'engine': 'sqlite', 'default_port': 8001, 'database': 'data/atlas.sqlite3',
                'source_manifest': 'data/source-manifest.json', 'data_report': 'data/build-report.json',
                'read_only': True, 'python_tested': '3.12.3',
                'counts': {'cells':607079, 'markers':26634, 'candidates':19, 'partners':3800, 'enrichment':53006},
                'runtime_directory_excluded': '.runtime/'}
    (target / 'manifest.json').write_text(json.dumps(manifest, indent=2), encoding='utf-8')
    entries = []
    for path in sorted(target.rglob('*')):
        if not path.is_file() or '.runtime' in path.relative_to(target).parts:
            continue
        relative = path.relative_to(target)
        if '__pycache__' in relative.parts or path.suffix == '.pyc':
            continue
        if not payload_allowed(relative):
            raise ValueError(f'Forbidden release payload: {relative}')
        if path.name == 'checksums.sha256':
            continue
        entries.append((relative.as_posix(), sha256(path)))
    (target / 'checksums.sha256').write_text(''.join(f'{digest}  {name}\n' for name,digest in entries), encoding='utf-8')
    audit(f'Sealed {target.name}: {len(entries)} payload hashes; MySQL source baseline unchanged.')
    return len(entries)


def archive_release(target):
    target = Path(target).resolve()
    checked = verify_package(target, {'manifest.json', 'data/atlas.sqlite3', 'launch.py'})
    archive = target.with_suffix('.zip') if not '.' in target.name else target.parent / (target.name + '.zip')
    if archive.exists():
        raise FileExistsError(archive)
    with zipfile.ZipFile(archive, 'x', compression=zipfile.ZIP_DEFLATED, compresslevel=6) as bundle:
        for relative in sorted([*checked, 'checksums.sha256']):
            path = safe_child(target, relative)
            bundle.write(path, target.name + '/' + relative)
    with zipfile.ZipFile(archive) as bundle:
        assert bundle.testzip() is None
        assert len(bundle.namelist()) == len(checked) + 1
        for relative, expected in checked.items():
            with bundle.open(target.name + '/' + relative) as member:
                digest = hashlib.sha256()
                for block in iter(lambda: member.read(1024 * 1024), b''):
                    digest.update(block)
            if digest.hexdigest() != expected:
                raise ValueError(f'Archived payload changed during packaging: {relative}')
    (archive.parent / (archive.name+'.sha256')).write_text(f'{sha256(archive)}  {archive.name}\n', encoding='utf-8')
    audit(f'Created verified archive {archive.name}, {archive.stat().st_size} bytes; excludes .runtime, credentials, analysis and MySQL.')
    return archive


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('action', choices=['stage','seal','archive'])
    parser.add_argument('--release', type=Path, default=DEFAULT_RELEASE)
    args = parser.parse_args()
    print({'stage': stage_release, 'seal': seal_release, 'archive': archive_release}[args.action](args.release))
