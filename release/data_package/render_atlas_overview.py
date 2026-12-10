"""Render existing final global UMAP coordinates; no embedding recomputation."""
import os
from datetime import datetime
import hashlib
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(os.environ["AGENCRNA_ROOT"]).resolve()
PACKAGE = ROOT / 'data/website_exports/2026-09-23_v1'
OUT = ROOT / 'ncRNAdatabase/static/image/atlas_2026-09-24.png'
cells_path = PACKAGE / 'tables/single_cell_data.csv'
annotations_path = PACKAGE / 'annotations/cell_annotations.csv'
cells = pd.read_csv(cells_path, usecols=['cell_id', 'age', 'umap_1', 'umap_2'])
labels = pd.read_csv(annotations_path, usecols=['cell_id', 'Cell_Type_L1'])
frame = cells.merge(labels, on='cell_id', validate='one_to_one')
assert len(frame) == len(cells) == len(labels) == 607079
assert frame.Cell_Type_L1.nunique() == 9
assert np.isfinite(frame[['age', 'umap_1', 'umap_2']].to_numpy()).all()
frame = frame.iloc[np.random.default_rng(20260924).permutation(len(frame))]
fig, axes = plt.subplots(1, 2, figsize=(15, 5.8), layout='constrained')
palette = ['#007F86', '#4276B6', '#DB8D40', '#715BA7', '#55915C', '#C4627A', '#64AFC1', '#A59655', '#7C858C']
for color, (label, rows) in zip(palette, frame.groupby('Cell_Type_L1', sort=True)):
    axes[0].scatter(rows.umap_1, rows.umap_2, s=.22, c=color, alpha=.65,
                    linewidths=0, rasterized=True, label=f'{label} ({len(rows):,})')
axes[0].legend(loc='upper left', bbox_to_anchor=(0, -.12), ncol=3,
               frameon=False, markerscale=10, fontsize=8)
axes[0].set_title('Final L1 annotation | 607,079 cells', loc='left', fontsize=12)
points = axes[1].scatter(frame.umap_1, frame.umap_2, c=frame.age,
                        s=.22, cmap='viridis', vmin=5, vmax=87,
                        linewidths=0, rasterized=True)
fig.colorbar(points, ax=axes[1], label='Donor age (years)', shrink=.8)
axes[1].set_title('Donor age | 67 donors, 5–87 years', loc='left', fontsize=12)
for axis in axes:
    axis.set(xlabel='Global UMAP 1', ylabel='Global UMAP 2')
    axis.spines[['top', 'right']].set_visible(False)
OUT.parent.mkdir(parents=True, exist_ok=True)
fig.savefig(OUT, dpi=150, facecolor='white')
plt.close(fig)
report = {'cells': len(frame), 'L1_groups': 9, 'sampled': False,
          'coordinates': 'Existing final global UMAP; no reclustering or recalculation',
          'display_order_seed': 20260924, 'output': str(OUT.relative_to(ROOT)),
          'hashes': {str(p.relative_to(ROOT)): hashlib.sha256(p.read_bytes()).hexdigest()
                     for p in (cells_path, annotations_path, OUT)}}
(ROOT / 'local_env/reports/atlas-overview-render.json').write_text(json.dumps(report, indent=2), encoding='utf-8')
with (ROOT / 'change.log').open('a', encoding='utf-8') as stream:
    stream.write(f'\n[{datetime.now().astimezone().isoformat()}] Rendered full-cohort current global UMAP overview; source/output hashes in atlas-overview-render.json.\n')
print(json.dumps(report, indent=2))
