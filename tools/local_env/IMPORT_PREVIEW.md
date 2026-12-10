# Local preview import

 Historical record: this file describes the initial preview stage with 2,621 cells. The full import and page integration were completed later; for the current status, commands and evidence, read [CURRENT_RELEASE.md](CURRENT_RELEASE.md). Do not use the old preview verification scripts to check the full database.

Completion date: 2026-09-24. The target database is the local `127.0.0.1:3307/ncrna_local`, not the official website database.

## Completed

- Three new tables were added: `aging_ncrna_candidate`, `ncrna_partner_gene`, `ncrna_enrichment_term`, corresponding to three new models of app02, with migration file `0009_aging_ncrna_tables.py`.
- Actually imported: 2,621 preview cells, 19 candidate associations (16 genes), 3,800 partners, 53,006 enrichment records.
- 200 partners per candidate; 1,584 negative correlations retained; the enrichment reporting threshold `p_adjust<0.25` is hit by 114 rows, separate from the candidate FDR<0.05.
- Running the same import again added 0 new records of all four types; no existing values were deleted or overwritten.
- 12 independent MySQL tests passed, including NULL conversion, constraints, transaction-failure rollback and status reporting of receipt/log errors after commit. The actual data have no empty q values, so the tested NULL cases must not be mistaken for the number of missing values in the source data.

## Commands

Run at the workspace root. By default it only validates; only `--apply` writes:

```powershell
.\local_env\.venv\Scripts\python.exe .\local_env\manage.py import_website_package .\data\website_exports\2026-09-23_v1 --dry-run
.\local_env\.venv\Scripts\python.exe .\local_env\manage.py import_website_package .\data\website_exports\2026-09-23_v1 --apply

# Independent SQL/CSV field-by-field check (reads the database, does not write)
.\local_env\.venv\Scripts\python.exe .\local_env\verify_preview_import.py

# Isolated test; uses test_ncrna_local, does not modify the business data of the preview database
.\local_env\.venv\Scripts\python.exe .\local_env\manage.py test app02.tests_import --noinput
```

This command has no full-import option; it reads `preview/single_cell_data_preview.csv` in a fixed way and limits the preview to at most 10,000 rows. The full import of 607,079 cells requires separate later implementation.

## Data relationships and repeated execution

- The candidate id in the CSV is valid only inside the data package. The importer finds/creates the parent record through `candidate_key` and then maps all child records to the real database primary keys, without assuming the CSV id equals the database id.
- The model attribute `ncrna_biotype` corresponds to the CSV and database column `ncRNA_biotype`; the mapping is explicit at import. `source_release` records the release version.
- An existing record with the same key is skipped if its fields are identical; if they differ, or extra child records of the candidate association exist, or there is a version conflict, an error is raised and records added within the transaction are rolled back. No implicit overwrite or deletion is provided.
- Nullable numeric values such as `q_value` are converted to NULL from empty CSV fields, booleans accept only 0/1, numbers must be finite; probability ranges, ranks, signs, foreign keys and image mappings are validated.
- When writing the report/log outside the transaction fails, the command states explicitly that the database write has been completed and does not falsely claim a rollback. The same package can be safely retried to restore the receipt.

## Scope limits

- The import entry is explicitly enabled only in `local_settings`; the database name, local address, port and the actual MySQL data directory are checked, so ordinary deployment settings do not automatically gain import permission.
- Imports into the same database use a named lock, and all data writes are placed in one transaction; the source files first pass sealed-file verification.
- The source data package stays byte-identical. The states of `prepared_not_imported` and the old verification reports in it are historical records from the 2026-09-23 sealing; the current import status is determined by the receipts in this directory.
- Adding the models is an intentional source change. Therefore what is verified is the sealed package itself, and the old models.py fingerprint recorded in it is not used to require that the current source be unchanged.
- The four old business tables for marker/expression matrices remain empty: processed_cluster_markers, gene, cellid, expression. The old static marker results were not repackaged as new results.
- The files and mappings of the 38 candidate images have been verified, but they are still in the data package and have not yet been copied into the website static directory. The candidate list/detail pages have not yet been developed.
- The web templates were not modified; the existing cell API now reads the 2,621 preview records. The old hard-coded page statistics and static analysis content have not been fully connected to the new data, so the current pages must not be understood as a complete release of the new database.

## Evidence

- `reports/website-import-dry_run-20260924-092702-639044.json`
- `reports/website-import-apply-20260924-092745-449739.json`
- `reports/website-import-apply-20260924-092844-647730.json` (repeated import, 0 added)
- `reports/preview-import-validation-20260924.json` (independent field-by-field readback)
- `logs/import-tests-final-20260924.log` (12 MySQL tests passed)
- `change.log` in the workspace root (record of the whole process)
