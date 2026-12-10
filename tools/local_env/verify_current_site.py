"""Current-release resource audit and local endpoint checks; preserve old baselines."""
from collections import deque
import hashlib
import json
import re
import time
from urllib.parse import urljoin, urlsplit
from urllib.request import Request
import audit_static_assets as assets
import environment as env

report = {'pages': {}, 'resources': {}, 'vendor_files': 0, 'api': {}}
env.audit('Current release audit: live pages, transitive same-origin assets, vendor hashes and sampled cell endpoint.')
paths = ['homepage/', 'catalog/', 'allcells/', 'about/', 'aging-ncrna/',
         'person/60/', 'enrichment/', 'cells1person/']
queue = deque()
for path in paths:
    url = assets.ORIGIN + '/agencrna/' + path
    started = time.monotonic()
    with assets.OPENER.open(url, timeout=60) as response:
        html = response.read().decode('utf-8')
        report['pages'][path] = {'status': response.status, 'bytes': len(html.encode()),
                                 'seconds': round(time.monotonic()-started, 3), 'final_url': response.url}
    parser = assets.Assets()
    parser.feed(html)
    queue.extend(urljoin(url, item['url']) for item in parser.items)
    clean = assets.uncomment(html)
    queue.extend(urljoin(url, item) for item in re.findall(r'''['"](/agencrna/static/[^'"<>\s]+)['"]''', clean))
    for css in re.findall(r'<style\b[^>]*>(.*?)</style>', clean, re.S | re.I):
        queue.extend(urljoin(url, item) for item in assets.css_urls(css))
while queue:
    url = queue.popleft()
    if url in report['resources']:
        continue
    assert urlsplit(url).netloc == urlsplit(assets.ORIGIN).netloc, url
    path = assets.local_file(url)
    assert path and path.is_file(), url
    result = assets.local_probe(url)
    assert result.get('status') == 200, (url, result)
    report['resources'][url] = result
    if path.suffix.lower() == '.css':
        queue.extend(urljoin(url, item) for item in assets.css_urls(path.read_text(encoding='utf-8-sig')))
vendor = assets.STATIC / 'vendor'
manifest = json.loads((vendor / 'manifest.json').read_text(encoding='utf-8'))
for item in manifest['files']:
    data = (vendor / item['path']).read_bytes()
    assert len(data) == item['bytes'] and hashlib.sha256(data).hexdigest() == item['sha256']
    report['vendor_files'] += 1
for sample in (0.05, 1):
    started = time.monotonic()
    count = 0
    with assets.OPENER.open(assets.ORIGIN + f'/agencrna/api/full-dataset/?sample={sample}', timeout=60) as response:
        assert int(response.headers['X-Total-Cells']) == 607079
        for line in response:
            row = json.loads(line)
            assert all(name in row for name in ('cell_id', 'cell_type', 'umap_1', 'umap_2', 'personid'))
            count += 1
    assert count == 607079 if sample == 1 else 25000 < count < 35000
    report['api'][str(sample)] = {'rows': count, 'seconds': round(time.monotonic()-started, 3)}
report['status'] = 'PASS'
(env.ENV_DIR / 'reports/current-site-verification.json').write_text(json.dumps(report, indent=2), encoding='utf-8')
print(json.dumps({'status': 'PASS', 'pages': len(report['pages']), 'resources': len(report['resources']),
                  'vendor_files': report['vendor_files'], 'api': report['api']}, indent=2))
env.audit(f"Current release resources/API checks PASS; {len(report['resources'])} same-origin resources and {report['vendor_files']} vendor hashes; fullendpoint607079 rows. Report=current-site-verification.json.")
