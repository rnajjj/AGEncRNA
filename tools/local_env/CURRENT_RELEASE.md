# Local database usage and review

Workspace: `<AGENCRNA_ROOT>`. Website: [local home page](http://127.0.0.1:8000/agencrna/homepage/). Database: `127.0.0.1:3307/ncrna_local`. MySQL is installed inside the project, so no separate download or installation is needed.

## Data and pages

- Full set of 607,079 cells, 67 donors, 21 source projects, 85 samples, 25 display cell groups, ages 5–87.
- 19 ncRNA candidate associations involving 16 genes and 6 analysis units; 200 partners per candidate, 3,800 in total; the full GO/KEGG table has 53,006 rows.
- The 38 age-trend/correlation-distribution figures are deployed as the original files, not redrawn. The new home page overview figure uses the existing global UMAP coordinates of all retained cells.
- Marker Dots uses the summary of the final 25 groups, 38 genes and all 607,079 cells. The Marker List has 26,634 rows in total, from Wilcoxon comparisons of the new final groups against the remaining cells; the statistical method and results are sealed in `data/website_exports/2026-09-24_markers_v1`.
- The UMAP, QC and Cell Meta on the all-cells page use a 5% random sample; totals and composition statistics use all cells. The individual donor page shows all cells of that donor.
- The per-cell expression triplets `gene/cellid/expression` remain not imported. They represent the expression value of a gene in a cell, unlike the marker summaries and the ncRNA candidate results. The pages clearly state that expression queries are temporarily unavailable.

## Running

Run in PowerShell at the workspace root:

```powershell
.\local_env\.venv\Scripts\python.exe local_env/environment.py start
.\local_env\.venv\Scripts\python.exe local_env/environment.py status
# After modifying the web pages, restart only Django, without interrupting MySQL
.\local_env\.venv\Scripts\python.exe local_env/restart_web.py
# Stop the services of this project
.\local_env\.venv\Scripts\python.exe local_env/environment.py stop
```

The password is stored in `local_env/runtime/credentials.json` and is not disclosed in logs or reports. Keep that file and the MySQL data directory. The Django development server listens only on this machine.

## Import and verification

The commands below only validate by default; only an explicit `--apply` writes. All imports check the local database identity, the sealed file hashes and existing records, use transactions and named locks; repeated runs skip identical records, and conflicts raise errors, with no automatic overwriting or deletion.

```powershell
.\local_env\.venv\Scripts\python.exe local_env/manage.py import_website_package data/website_exports/2026-09-23_v1 --cells full
.\local_env\.venv\Scripts\python.exe local_env/manage.py import_website_markers data/website_exports/2026-09-24_markers_v1
# To actually import, add --apply after the corresponding command

.\local_env\.venv\Scripts\python.exe local_env/verify_full_import.py
.\local_env\.venv\Scripts\python.exe local_env/verify_marker_import.py
.\local_env\.venv\Scripts\python.exe local_env/verify_current_site.py
.\local_env\.venv\Scripts\python.exe local_env/manage.py test app02.tests_import app02.tests_candidates app02.tests_atlas app02.tests_markers --noinput --keepdb
.\local_env\.venv\Scripts\python.exe local_env/check_candidate_browser.py --channel chrome
.\local_env\.venv\Scripts\python.exe local_env/check_candidate_browser.py --channel msedge
.\local_env\.venv\Scripts\python.exe local_env/check_atlas_browser.py --channel chrome --require-markers
.\local_env\.venv\Scripts\python.exe local_env/check_atlas_browser.py --channel msedge --require-markers
```

Do not use the "template unmodified/preview data only" assertions in the old `verify_preview_import.py`, `check_static_switch.py` or `verify_vendor_bundle.py` for the current release. These scripts and reports belong to earlier phase acceptance. Current resource acceptance uses `verify_current_site.py`, which does not rewrite the old baseline.

## Evidence and deployment boundaries

- `reports/full-import-verification.md/json`: readback alignment of all 15 fields of all cells, candidates and child records; hashes of 62 sealed files and 38 deployed images; 0 new records on repeated import.
- `reports/website-import-apply-*.json`, `reports/website-markers-apply-*.json`: receipts of the actual writes.
- `reports/current-site-verification.json`: page, same-origin resource and API checks.
- `reports/marker-import-verification.json`: field-by-field readback of the 26,634 markers and verification of the deployed TSV.
- `reports/candidate-browser/`, `reports/atlas-browser/`: Chrome/Edge desktop and mobile checks and screenshots. The status in each report is authoritative.
- `change.log` in the root directory: operation record.

What is complete is the local migration. The official server has not been updated; do not directly copy local credentials or start the development server to serve the public. Official deployment needs to apply the database migrations, import the sealed data, and have the web server serve the `collectstatic` output. The import commands by default allow only this local instance, and the official import configuration should be reviewed separately for the specific target.

The JS, CSS, fonts, images and marker summaries needed by the pages are all served by this site, reducing dependence on third-party CDNs for visitors from China, the US and Europe. The current browser checks block external requests, which proves that the pages run without external resources; it does not mean that global reachability testing of the official server, DNS, TLS and cross-border routes has been completed. After the official launch, first-screen, static-resource and data-API tests should be run from networks in China, the US and Europe.
