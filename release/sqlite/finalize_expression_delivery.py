"""Write concise delivery evidence only when all final acceptance checks pass."""
import os
import json
from pathlib import Path
from urllib.request import ProxyHandler, build_opener
from build_release import audit, sha256, source_fingerprints

ROOT=Path(os.environ["AGENCRNA_ROOT"]).resolve()
OUT=ROOT/'local_env/reports/expression-release'
RELEASE=ROOT/'releases/agencrna-sqlite-v1.1.0'


def main():
    reports={name:json.loads((OUT/path).read_text(encoding='utf-8')) for name,path in {
        'expression':'expression-verification.json','baseline':'full-data-verification.json',
        'browser':'browser/report.json','regressions':'regression-browser/summary.json',
        'english':'english-browser/report.json','linux_values':'linux-values.json'}.items()}
    assert all(r['status']=='PASS' for r in reports.values())
    archive=RELEASE.parent/(RELEASE.name+'.zip')
    archive_hash=(archive.parent/(archive.name+'.sha256')).read_text().split()[0]
    for platform in ('windows','linux'):
        relocation=json.loads((ROOT/f'local_env/reports/sqlite-release/relocation-{platform}-english1.json').read_text(encoding='utf-8'))
        assert relocation['status']=='PASS' and relocation['archive_sha256']==archive_hash
        assert all(c['expression_witness']=='PASS' for c in relocation['checks'])
        reports[platform]=relocation
    baseline=json.loads((OUT/'mysql-source-baseline.json').read_text())
    assert source_fingerprints()==baseline
    assert sha256(ROOT/'releases/agencrna-sqlite-v1.0.0.zip')=='283b4cf7735e90b7e45414e300265537203e1790a3324d985bfe9116ad38b322'
    opener=build_opener(ProxyHandler({}))
    with opener.open('http://127.0.0.1:8002/healthz/',timeout=10) as response:
        assert json.load(response)=={'status':'ok','backend':'sqlite','read_only':True}
    final={'status':'PASS','release':RELEASE.name,'archive_bytes':archive.stat().st_size,
           'archive_sha256':archive_hash,'database_bytes':(RELEASE/'data/atlas.sqlite3').stat().st_size,
           'expression_genes':43459,'cells':607079,'nonzero':803949479,
           'baseline_preserved':True,'preview':'http://127.0.0.1:8002/agencrna/homepage/',
           'remote_deployment':'not updated; user-assisted transfer required',
           'evidence':{name:r['status'] for name,r in reports.items()}}
    (OUT/'final-status.json').write_text(json.dumps(final,indent=2),encoding='utf-8')
    text=f'''# SQLite v1.1.0 expression query delivery

- Full coverage of 43459 genes, 607079 cells and 803949479 non-zero RNA/data expression values.
- Normalized as log1p(count / per-cell total count × 10000), keeping the original double-precision values; zero values are stored implicitly.
- All 38 candidate figures were redrawn in English; new image addresses are used and the old Chinese PNGs were removed; desktop/mobile page checks under a Chinese browser locale passed.
- The full persisted readback is byte-identical to the export; 606 independent R witness values match.
- 11 expression storage/API tests and 14 original page-behavior regressions passed.
- Edge desktop/mobile: 12 original-function items and 4 expression-workflow items passed, including unknown genes, all-zero genes and batched queries exceeding 50000 cells; no external resource requests or unexpected page errors.
- The actual ZIP passed offline extraction, startup, and restart after relocating the directory on Windows and Ubuntu; the expression witness values were correct and the database remained unchanged.
- The MySQL source code and the original v1.0.0 ZIP remain unchanged; the lab server still uses the original preview version.

## Files

- ZIP: releases/{archive.name}
- Size: {archive.stat().st_size:,} bytes ({archive.stat().st_size/1e9:.2f} GB)
- SHA256: `{archive_hash}`
- Local preview: {final['preview']}

## Performance scope

On this machine, the median warm query for a single gene with about 30354 cells is about 0.20–0.24 s; backend reading of CD3D across all 607079 cells takes about 2.60 s.
With HTTP responses sent in batches, 30000 cells were measured at about 0.43 s. These are not speed guarantees for a remote server or the public internet.

## Next steps

Transfer the new ZIP to the lab computer via ToDesk, verify the SHA256, then upload it to the container at /app/agencrna-releases.
Extract into a separate agencrna-sqlite-v1.1.0 directory and preview on a new port, without overwriting the old version.
Before the official public-internet switch, adaptation to supported framework versions, process persistence and reverse proxy configuration still need to be completed.
'''
    (OUT/'delivery.md').write_text(text,encoding='utf-8')
    index=f'''# Portable release packages

Current fully functional preview version: `{RELEASE.name}`, including all-gene expression queries and English figures.

- [{archive.name}]({archive.name}): the complete migration package, {archive.stat().st_size/1e9:.2f} GB.
- [{archive.name}.sha256]({archive.name}.sha256): transfer checksum.
- [{RELEASE.name}/README.md]({RELEASE.name}/README.md): environment requirements and startup instructions.
- `agencrna-sqlite-v1.0.0`: the retained old version for comparison, without expression queries and with the original figures.

Local preview of the new version: {final['preview']}

The original MySQL comparison version uses port 8000 and v1.0.0 uses 8001; the new version currently runs independently on 8002.
The release package default port is still 8001; when running several versions in parallel, specify the port with `launch.py start --port 8002`.

User-facing text in the figures and pages is in English. The database contains 607079 cells, 43459 genes, 803949479 non-zero expression values, and the original markers and ncRNA candidate results.
The target machine still needs 64-bit Python 3.12 with venv support; no MySQL or R environment is needed.

For migration steps see [upload instructions](../deployment/linux-container/upload-v1.1.0.md), and for acceptance records see [delivery report](../local_env/reports/expression-release/delivery.md).
'''
    (ROOT/'releases/README.md').write_text(index,encoding='utf-8')
    guide=ROOT/'deployment/linux-container/upload-v1.1.0.md'
    guide_text=guide.read_text(encoding='utf-8')
    guide_text=guide_text.replace('1a4bde5af6893514b126f31bc67b571db5b7c7017bbdf920cc49efbe65d5a50b',archive_hash)
    guide_text=guide_text.replace('5,746,167,043',f'{archive.stat().st_size:,}')
    guide.write_text(guide_text,encoding='utf-8')
    audit(f'v1.1.0 delivery PASS; full expression, browser, Windows/Linux archive relocation verified. ZIP {archive.stat().st_size} bytes SHA256={archive_hash}. Remote preview unchanged.')
    print(json.dumps(final,indent=2))


if __name__=='__main__':main()
