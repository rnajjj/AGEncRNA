# Portable Release Packages

Current feature-complete preview version: `agencrna-sqlite-v1.1.0`, containing all-gene expression queries and English figures.

- [agencrna-sqlite-v1.1.0.zip](agencrna-sqlite-v1.1.0.zip): full migration package, 5.75 GB.
- [agencrna-sqlite-v1.1.0.zip.sha256](agencrna-sqlite-v1.1.0.zip.sha256): transfer checksum.
- [agencrna-sqlite-v1.1.0/README.md](agencrna-sqlite-v1.1.0/README.md): environment requirements and startup instructions.
- `agencrna-sqlite-v1.0.0`: retained old version for comparison; no expression queries, with the original figures.

Local preview of the new version: http://127.0.0.1:8002/agencrna/homepage/

The original MySQL comparison version uses port 8000 and v1.0.0 uses 8001; the new version currently runs independently on 8002.
The release package's default port is still 8001; when running several versions in parallel, specify the port with `launch.py start --port 8002`.

User-facing text in the figures and pages is in English. The database contains 607079 cells, 43459 genes, 803949479 nonzero expression values, and the original Marker and ncRNA candidate results.
The offline package still requires the target machine to already have 64-bit Python 3.12 with venv support; neither MySQL nor an R environment is needed.

For migration steps see the [upload notes](../deployment/linux-container/upload-v1.1.0.md); for acceptance records see the [delivery report](../local_env/reports/expression-release/delivery.md).
