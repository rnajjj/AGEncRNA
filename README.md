# AGEncRNA: a single-cell atlas of aging-related non-coding RNA in human blood

AGEncRNA uses single-cell transcriptomes of peripheral blood mononuclear cells (PBMC) from 67 donors of different ages to identify non-coding RNAs (lncRNA and others) whose expression changes with age, and makes the results available through a searchable website.

This repository contains three parts:

1. **Analysis pipeline**: Harmony integration and cell-type annotation, donor-level pseudobulk age-association models, and ncRNA–mRNA co-expression partner analysis;
2. **AGEncRNA website**: a Django database site with the cell atlas, gene expression, markers, enrichment results, and aging-related ncRNA candidates;
3. **Release tools**: package the website data into an offline SQLite release that does not need MySQL, and verify it.

> Large data (Seurat objects, expression matrices, release ZIPs; about 80 GB in total) is **not included** in this repository. See "Data availability" below.

## Data overview

| Item | Value |
|---|---|
| Donors | 67 (with age and sex) |
| Cells | 607,079 |
| Genes | 43,459 |
| Gene annotation | GENCODE v46 |

## Repository layout

```
AGEncRNA/
├── analysis/                    analysis code (mostly R)
│   ├── pipeline/                main pipeline, run in numbered order
│   │   ├── 01_harmony_theta_grid/       Harmony theta parameter grid
│   │   ├── 02_clisi_theta_selection/    cLISI evaluation and theta choice (includes a full trial run)
│   │   ├── 03_coarse_clustering/        coarse clustering + CellTypist cluster-level vote
│   │   ├── 04_coarse_annotation/        final coarse annotation
│   │   ├── 05_lineage_subsetting/       split by lineage
│   │   ├── 06_fine_clustering/          fine clustering within lineages
│   │   ├── 07_fine_annotation/          fine annotation and checks of ambiguous clusters
│   │   ├── 08_reassembly/               final annotated object + confidence table
│   │   └── 09_aging_ncrna/              pseudobulk age models, ncRNA candidates, partner genes
│   ├── celltypist/              CellTypist reference annotation (Python)
│   ├── correlation_validation/  robustness checks of lncRNA–mRNA correlations
│   ├── diagnostics/             diagnostics requested by reviewers
│   └── legacy/                  early scripts (archive only, not guaranteed to run)
├── website/                     Django website (project package ncRNAdatabase, app app02)
├── release/
│   ├── data_package/            export the website data package from analysis results and validate it
│   └── sqlite/                  build and verify the offline SQLite release
├── manuscript/                  plotting, statistics and checking scripts used in manuscript revision
├── tools/local_env/             helper scripts for a local MySQL preview environment
├── deployment/linux_container/  Linux container deployment and upgrade notes
├── configs/                     environment and path configuration
├── docs/                        method notes and release notes
└── MIGRATION.md                 map from the original workspace to this repository
```

Each analysis stage is described in [analysis/README.md](analysis/README.md).

## Quick start

### 1. Set the data path

All analysis scripts read the data root from the `AGENCRNA_ROOT` environment variable. It points to the original workspace that contains `20250106harmony_decompressed.rds`, `rerun/<stage>/results/` and so on.

```powershell
# Windows PowerShell
$env:AGENCRNA_ROOT = "D:\path\to\ncRNAdatabase"
```

```bash
# Linux / macOS
export AGENCRNA_ROOT=/path/to/ncRNAdatabase
```

Other optional variables are listed in [configs/paths.example.env](configs/paths.example.env).

### 2. Run the analysis

R environment (R ≥ 4.4 with Seurat, harmony, edgeR, variancePartition, clusterProfiler, etc.); see [configs/environment.yml](configs/environment.yml):

```bash
conda env create -f configs/environment.yml
Rscript analysis/pipeline/01_harmony_theta_grid/01_theta_grid_test.R
```

Within each stage, run the scripts in file-name order. Two scripts with the same number and `a`/`b` suffixes are parallel branches of the same step. Results are written to `$AGENCRNA_ROOT/rerun/<stage>/results/`.

### 3. Run the website (development)

```bash
cd website
python -m venv .venv && . .venv/bin/activate     # Windows: .venv\Scripts\activate
pip install -r requirements.txt
cp .env.example .env                              # fill in SECRET_KEY and database settings
python manage.py migrate
python manage.py import_website_package <data-package-dir> --apply
python manage.py runserver
```

Then open <http://127.0.0.1:8000/agencrna/homepage/>.

To run without MySQL, use the offline SQLite release; see [docs/releases/v1.1.0.md](docs/releases/v1.1.0.md).

### 4. Tests

```bash
cd website && python manage.py test app02                      # website unit tests
python -m unittest discover -s release/sqlite -p "test_*.py"     # release tool tests
python -m unittest discover -s release/data_package -p "test_*.py"
```

## Website pages

| Path | Content |
|---|---|
| `/agencrna/homepage/` | home page and atlas overview |
| `/agencrna/allcells/` | UMAP and cell types of all cells |
| `/agencrna/cells1person/`, `/agencrna/person/<id>/` | single-donor view |
| `/agencrna/catalog/` | gene expression search |
| `/agencrna/enrichment/` | enrichment results |
| `/agencrna/aging-ncrna/` | aging-related ncRNA candidates, details and partner-gene downloads |
| `/agencrna/about/` | about |

## Data availability

The following data is large or not yet public and is **not distributed with this repository**:

| Content | Location in the original workspace | Size |
|---|---|---|
| Harmony-integrated Seurat object | `20250106harmony*.rds*` | ~42 GB |
| Intermediate results of each stage | `rerun/*/results/`, `corre_test/results/`, `test/*/results/` | ~63 GB |
| Raw counts and metadata | `data/raw/`, `data/reference/` | ~14 GB |
| SQLite release packages | `releases/*.zip` | ~5.8 GB |
| Full website expression matrix | `ncRNAdatabase/static/tsv/integrated_expression_matrix.tsv` | 354 MB |

Please contact the authors for access. <!-- TODO: add the Zenodo/GEO link once the data is public -->

## Notes

- `analysis/legacy/` holds early exploratory scripts. Some files mix shell commands and notes into the R code and cannot be sourced directly; their paths were not rewritten. They are kept for reference only.
- Scripts under `release/`, `manuscript/` and `tools/local_env/` also use `AGENCRNA_ROOT` to find data and output folders in the original workspace.
- The website secret key and database password are read only from environment variables or `website/.env`; `.env` is excluded by `.gitignore`.
- See [MIGRATION.md](MIGRATION.md) for how original files map to this repository.

## Citation

Citation details will be added after publication. <!-- TODO -->

## License

The code is released under the [MIT License](LICENSE). The license covers the code in this repository only, not the data that is not distributed here.
