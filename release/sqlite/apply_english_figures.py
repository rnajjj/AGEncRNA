"""Apply versioned English figures to the unfinished v1.1 release only."""
import os
import json
from pathlib import Path
import shutil
import sqlite3
from build_release import audit,sha256

ROOT=Path(os.environ["AGENCRNA_ROOT"]).resolve()
RELEASE=ROOT/'releases/agencrna-sqlite-v1.1.0'
SOURCE=ROOT/'data/website_exports/2026-09-25_english_figures_v1'
DEST=RELEASE/'static/aging_ncrna/2026-09-25_en_v1'

assert (SOURCE/'COMPLETE').exists()
assert not DEST.exists()
labels=json.loads((SOURCE/'plot_text.json').read_text(encoding='utf-8'))
assert len(labels)==38
assert not any(0x3400<=ord(c)<=0x9FFF for c in json.dumps(labels,ensure_ascii=False))
DEST.mkdir(parents=True)
mapping={}; hashes={}
db=sqlite3.connect(RELEASE/'data/atlas.sqlite3')
rows=list(db.execute('SELECT id,age_trend_image,correlation_histogram_image FROM aging_ncrna_candidate'))
assert len(rows)==19
try:
    with db:
        for pk,age,hist in rows:
            new=[]
            for old in (age,hist):
                src=SOURCE/Path(old).name
                assert src.is_file()
                target=DEST/src.name
                shutil.copy2(src,target)
                relative=target.relative_to(RELEASE/'static').as_posix()
                mapping[old]=relative;hashes[relative]=sha256(target)
                new.append(relative)
            db.execute('UPDATE aging_ncrna_candidate SET age_trend_image=?,correlation_histogram_image=? WHERE id=?',(*new,pk))
finally:
    db.close()
# Delete only explicitly mapped obsolete generated release assets; immutable originals stay intact.
for old in mapping:
    path=(RELEASE/'static'/old).resolve()
    assert path.is_relative_to((RELEASE/'static/aging_ncrna/2026-09-23_v1').resolve())
    path.unlink()
report={'language':'en','images':38,'path_mapping':mapping,'image_sha256':hashes,
        'source_directory':SOURCE.relative_to(ROOT).as_posix(),
        'plot_text_sha256':sha256(SOURCE/'plot_text.json'),
        'age_points_sha256':sha256(SOURCE/'age_plot_points.csv'),
        'histogram_inputs_sha256':sha256(SOURCE/'histogram_inputs.csv'),
        'methods':'Same donor filtering, TMM/logCPM and fit settings as original age figures; histogram values and cutoffs reused unchanged.',
        'chinese_figures_removed_from_payload':True}
(RELEASE/'data/english-figures.json').write_text(json.dumps(report,indent=2),encoding='utf-8')
shutil.copy2(SOURCE/'plot_text.json',RELEASE/'data/english-plot-text.json')
for filename in ('allcells.html','cells1person.html'):
    path=RELEASE/'app/templates'/filename
    text=path.read_text(encoding='utf-8').replace('\u65e0\u6cd5\u8bfb\u53d6\u9519\u8bef\u8be6\u60c5','Unable to read error details')
    path.write_text(text,encoding='utf-8')
audit('Applied38 English figures with versioned URLs; changed only candidate image paths, removed obsolete Chinese PNGs from v1.1 payload. Original analysis, MySQL and v1.0 unchanged.')
print(json.dumps({'images':38,'destination':str(DEST)},indent=2))
