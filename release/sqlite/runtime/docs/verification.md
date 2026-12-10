# Data and verification notes

This is a standalone SQLite browsing release package; the original MySQL website was not modified. The database is opened through a read-only connection, and at run time it needs no MySQL, R, original analysis directory or network installation of dependencies.

| Data | Records |
|---|---:|
| Cell metadata | 607,079 |
| Final cell-group markers | 26,634 |
| ncRNA candidate associations | 19 (16 genes, 6 analysis units) |
| Co-expressed mRNA partners | 3,800 |
| GO/KEGG enrichment results | 53,006 |
| Original candidate images | 38 |

The full CSV fields agree with the SQLite row-by-row readback, and the database integrity and foreign-key checks passed. In the independent MySQL/SQLite comparison, the data, filtering, pagination and the tested sort results agree. SQLite marker text sorting explicitly uses NOCASE, to be compatible with the case ordering of the existing ASCII cell-type names.

The 15 page/API regression tests of the original site passed on a temporary SQLite database. Edge desktop and mobile checks passed, covering UMAP, markers, candidate filtering/paging/CSV, images and the donor page, with external resource requests blocked during testing. Chrome on this machine is restricted by a forced browser profile directory policy and could not start an isolated test, so it is not counted as passed.

The actual archive was started offline on Windows and on WSL Ubuntu under Python 3.12.3. Windows also completed relocation to paths containing Chinese characters/spaces and environment rebuilding; the first extraction and start on Ubuntu used SQLite 3.45.1, and the Windows build used SQLite 3.53.3. For migration, re-extracting the complete ZIP is recommended, avoiding carrying the `.runtime/` of the old location; Python 3.13 is within the range accepted by the launcher but was not an environment actually tested this time.

## Local speed comparison

The following are the medians of 5 measurements after one warm-up, with the same interpreter, Django 5.1.7 and identical query code, with DEBUG query logging off for both backends. Background load and caching affect the results, and they do not represent public-internet performance.

| Backend operation | MySQL | SQLite |
|---|---:|---:|
| Whole-cohort statistics query | 1,319 ms | 1,568 ms |
| Project catalog statistics | 1,323 ms | 1,582 ms |
| Donor 60 statistics | 171 ms | 50 ms |
| Candidate query | 1.02 ms | 0.72 ms |
| Marker search pagination | 31.52 ms | 10.00 ms |

On this dataset SQLite is faster for donor and marker queries and slightly slower for whole-cohort statistics; migration convenience does not mean every query is faster. HTTP responses were measured separately and include the differences between the original site development server and the Waitress server of this package, so they cannot be taken directly as a database performance comparison. The automated browser's first navigation also showed waiting before the request started, so first-screen performance meeting public-internet standards is not claimed.

The per-cell expression triplets are still not provided, and the pages keep the expression-query-unavailable notice. When analysis results are updated, a complete new version should be rebuilt, rather than directly modifying the verified database, code or static resources.
