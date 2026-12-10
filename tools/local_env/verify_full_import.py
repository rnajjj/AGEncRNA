"""Independent, bounded-memory SQL read-back of the sealed full website import."""
import csv
import hashlib
import json
import math
import sqlite3
import tempfile
from contextlib import closing
from datetime import datetime
from itertools import islice
from pathlib import Path

import environment as env

PACKAGE = env.WORKSPACE / "data/website_exports/2026-09-23_v1"
REPORT = env.ENV_DIR / "reports/full-import-verification.json"
BATCH = 2000


def digest(path):
    value = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            value.update(chunk)
    return value.hexdigest()


def query(connection, sql, params=()):
    with connection.cursor() as cursor:
        cursor.execute(sql, params)
        names = [column[0] for column in cursor.description]
        return [dict(zip(names, row)) for row in cursor.fetchall()]


def equal(actual, source, label):
    if actual is None:
        valid = source == ""
    elif isinstance(actual, float):
        valid = math.isclose(actual, float(source), rel_tol=1e-12, abs_tol=0)
    elif isinstance(actual, int):
        valid = actual == int(source)
    else:
        valid = actual == source
    if not valid:
        raise AssertionError(f"{label}: database={actual!r}, CSV={source!r}")


def batches(path):
    with path.open(encoding="utf-8", newline="") as stream:
        reader = csv.DictReader(stream)
        while batch := list(islice(reader, BATCH)):
            yield batch


def main():
    report = {"status": "RUNNING", "started_at": datetime.now().astimezone().isoformat(),
              "batch_size": BATCH, "float_comparison": "relative tolerance 1e-12; absolute tolerance 0",
              "scope": "All CSV fields; candidate IDs mapped by candidate_key; child IDs compared by natural keys"}
    env.audit("Independent full-import verification started: bounded-memory all-field CSV/SQL comparison, duplicate checks, package and deployed PNG hashes; read-only database access.")
    connection = None
    try:
        identity = env.database_info()
        assert identity["database"] == "ncrna_local" and identity["port"] == 3307, identity
        report["database"] = identity
        connection = env.connect()
        with connection.cursor() as cursor:
            cursor.execute("START TRANSACTION READ ONLY")
        receipt = json.loads((env.ENV_DIR / "reports/website-import-apply-20260924-132944-400409.json").read_text(encoding="utf-8"))
        checksum_hash = digest(PACKAGE / "checksums.sha256")
        assert checksum_hash == receipt["checksum_file_sha256"], "Seal checksum file changed"
        checked = []
        deployed = []
        for line in (PACKAGE / "checksums.sha256").read_text(encoding="utf-8").splitlines():
            expected, relative = line.split(maxsplit=1)
            relative = relative.lstrip("*")
            assert digest(PACKAGE / relative) == expected, f"Package hash mismatch: {relative}"
            checked.append(relative)
            if relative.startswith("assets/") and relative.endswith(".png"):
                target = env.WORKSPACE / "ncRNAdatabase/static" / relative.removeprefix("assets/")
                assert digest(target) == expected, f"Deployed image mismatch: {target}"
                deployed.append(str(target.relative_to(env.WORKSPACE)))
        assert len(checked) == 62 and len(deployed) == 38, (len(checked), len(deployed))
        report.update(package_checksum_file_sha256=checksum_hash, package_hashes_verified=checked, deployed_png_hashes_verified=deployed)
        counts = {}
        for table in ("single_cell_data", "aging_ncrna_candidate", "ncrna_partner_gene", "ncrna_enrichment_term"):
            counts[table] = query(connection, f"SELECT COUNT(*) AS n FROM `{table}`")[0]["n"]
        assert counts == {"single_cell_data": 607079, "aging_ncrna_candidate": 19, "ncrna_partner_gene": 3800, "ncrna_enrichment_term": 53006}, counts
        report["table_counts"] = counts
        with tempfile.TemporaryDirectory(prefix="full-import-verification-") as temp:
            with closing(sqlite3.connect(str(Path(temp) / "source-keys.sqlite"))) as seen:
                seen.execute("CREATE TABLE source_keys (kind TEXT, natural_key TEXT, PRIMARY KEY(kind,natural_key))")
                cell_count = 0
                for batch in batches(PACKAGE / "tables/single_cell_data.csv"):
                    assert all(len(row) == 15 for row in batch), "Expected 15 cell fields"
                    seen.executemany("INSERT INTO source_keys VALUES (?,?)", (("cell", row["cell_id"]) for row in batch))
                    ids = [row["cell_id"] for row in batch]
                    stored = query(connection, "SELECT * FROM single_cell_data WHERE cell_id IN (" + ",".join(["%s"] * len(ids)) + ")", ids)
                    lookup = {row["cell_id"]: row for row in stored}
                    assert len(stored) == len(lookup) == len(batch), f"Cell key mismatch at row {cell_count}"
                    for row in batch:
                        target = lookup[row["cell_id"]]
                        for field, value in row.items():
                            equal(target[field], value, f"cell {row['cell_id']} {field}")
                    cell_count += len(batch)
                    if cell_count % 100000 == 0:
                        print(f"Compared {cell_count:,} cells across all 15 fields", flush=True)
                assert cell_count == counts["single_cell_data"]
                report.update(cells_compared=cell_count, cell_fields_compared=15, cell_value_comparisons=cell_count * 15)
                stored_candidates = query(connection, "SELECT * FROM aging_ncrna_candidate")
                by_key = {row["candidate_key"]: row for row in stored_candidates}
                assert len(by_key) == 19
                id_map = {}
                for batch in batches(PACKAGE / "tables/aging_ncrna_candidates.csv"):
                    for row in batch:
                        seen.execute("INSERT INTO source_keys VALUES (?,?)", ("candidate", row["candidate_key"]))
                        target = by_key[row["candidate_key"]]
                        assert target["source_release"] == "2026-09-23_v1"
                        id_map[row["id"]] = target["id"]
                        for field, value in row.items():
                            if field != "id":
                                equal(target[field], value, f"candidate {row['candidate_key']} {field}")
                assert len(id_map) == 19
                report["candidate_id_map"] = id_map
                for table, filename, keys in [
                    ("ncrna_partner_gene", "ncrna_partner_genes.csv", ("candidate_id", "mrna_gene")),
                    ("ncrna_enrichment_term", "ncrna_enrichment_terms.csv", ("candidate_id", "database", "term_id")),
                ]:
                    compared = 0
                    for batch in batches(PACKAGE / "tables" / filename):
                        mapped = [tuple(id_map[row[k]] if k == "candidate_id" else row[k] for k in keys) for row in batch]
                        seen.executemany("INSERT INTO source_keys VALUES (?,?)", ((table, json.dumps(key)) for key in mapped))
                        conditions = "(" + ",".join(f"`{key}`" for key in keys) + ") IN (" + ",".join("(" + ",".join(["%s"] * len(keys)) + ")" for _ in batch) + ")"
                        stored = query(connection, f"SELECT * FROM `{table}` WHERE " + conditions, [v for key in mapped for v in key])
                        lookup = {tuple(row[k] for k in keys): row for row in stored}
                        assert len(stored) == len(lookup) == len(batch), f"{table} key mismatch at {compared}"
                        for row, key in zip(batch, mapped):
                            target = lookup[key]
                            for field, value in row.items():
                                if field not in ("id", "candidate_id"):
                                    equal(target[field], value, f"{table} {key} {field}")
                        compared += len(batch)
                    assert compared == counts[table]
                    report[table + "_rows_compared"] = compared
        summaries = query(connection, "SELECT COUNT(DISTINCT cell_type) AS display_groups, COUNT(DISTINCT personid) AS donors, COUNT(DISTINCT sample_source) AS sources, COUNT(DISTINCT sample_id) AS samples, MIN(CAST(age AS UNSIGNED)) AS min_age, MAX(CAST(age AS UNSIGNED)) AS max_age, COUNT(*)-COUNT(DISTINCT cell_id) AS duplicate_cell_ids FROM single_cell_data")[0]
        assert summaries["display_groups"] == 25 and summaries["donors"] == 67 and summaries["sources"] == 21, summaries
        assert summaries["min_age"] == 5 and summaries["max_age"] == 87 and summaries["duplicate_cell_ids"] == 0, summaries
        report["cell_summary"] = summaries
        report["group_counts"] = query(connection, "SELECT cell_type, COUNT(*) AS cells FROM single_cell_data GROUP BY cell_type ORDER BY cell_type")
        for child in ("ncrna_partner_gene", "ncrna_enrichment_term"):
            assert query(connection, f"SELECT COUNT(*) AS n FROM `{child}` c LEFT JOIN aging_ncrna_candidate p ON p.id=c.candidate_id WHERE p.id IS NULL")[0]["n"] == 0, f"Orphans in {child}"
        report["expression_rows"] = query(connection, "SELECT COUNT(*) AS n FROM expression")[0]["n"]
        assert report["expression_rows"] == 0, "Expression ingestion is deferred"
        report["duplicate_source_natural_keys"] = 0
        report["duplicate_database_natural_keys"] = 0
        report["orphan_children"] = 0
        repeat_path = env.ENV_DIR / "reports/website-import-apply-20260924-134039-860095.json"
        repeat = json.loads(repeat_path.read_text(encoding="utf-8"))
        assert repeat["status"] == "PASS" and repeat["cells"] == "full"
        assert repeat["created"] == {"cells": 0, "candidates": 0, "partners": 0, "enrichment": 0}
        assert repeat["already_present"] == {"cells": 607079, "candidates": 19, "partners": 3800, "enrichment": 53006}
        assert repeat["checksum_file_sha256"] == checksum_hash
        report["idempotence"] = {"receipt": str(repeat_path.relative_to(env.WORKSPACE)), "created": repeat["created"], "already_present": repeat["already_present"]}
        report["status"] = "PASS"
    except Exception as exc:
        report["status"] = "FAIL"
        report["error"] = f"{type(exc).__name__}: {exc}"
        raise
    finally:
        if connection:
            connection.rollback()
            connection.close()
        report["finished_at"] = datetime.now().astimezone().isoformat()
        REPORT.write_text(json.dumps(report, ensure_ascii=False, indent=2, default=str), encoding="utf-8")
        REPORT.with_suffix(".md").write_text(
            f"# Independent full-import verification: {report['status']}\n\n"
            f"Cells: {report.get('cells_compared', 0):,}; fields per cell: 15.\n\n"
            f"All candidate fields and mapped child natural keys compared: {report.get('table_counts', {})}.\n\n"
            f"Package files verified: {len(report.get('package_hashes_verified', []))}; deployed PNG files verified: {len(report.get('deployed_png_hashes_verified', []))}.\n\n"
            f"Cell summary: {report.get('cell_summary', {})}.\n\n"
            "Read-only transaction; bounded batches of 2,000; duplicate source keys checked using a temporary SQLite disk index. Cell and child database duplicates excluded by unique batch matching, complete source key coverage, and equal total counts. Float tolerance: relative 1e-12, absolute 0.\n\n"
            f"Expression rows: {report.get('expression_rows', 'not reached')} (ingestion deferred).\n\n"
            f"Repeat full import: {report.get('idempotence', 'not reached')}.\n\n"
            f"Error: {report.get('error', 'None')}.\n", encoding="utf-8")
        env.audit(f"Independent full-import verification {report['status']}; report={REPORT}; error={report.get('error', 'none')}.")
        print(json.dumps({k: v for k, v in report.items() if k not in ('package_hashes_verified', 'deployed_png_hashes_verified', 'group_counts', 'candidate_id_map')}, ensure_ascii=False, indent=2, default=str))


if __name__ == "__main__":
    main()
