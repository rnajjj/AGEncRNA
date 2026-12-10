"""Independent read-only SQL/CSV comparison after preview import."""
import csv
import hashlib
import json
import math
from pathlib import Path
from urllib.request import build_opener, ProxyHandler

import environment as env

PACKAGE = env.WORKSPACE / "data/website_exports/2026-09-23_v1"


def rows(relative):
    with (PACKAGE / relative).open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def read_table(connection, table):
    with connection.cursor() as cursor:
        cursor.execute(f"SELECT * FROM `{table}`")
        names = [column[0] for column in cursor.description]
        return [dict(zip(names, row)) for row in cursor.fetchall()]


def equal(actual, text, label):
    if actual is None:
        assert text == "", label
    elif isinstance(actual, float):
        assert math.isclose(actual, float(text), rel_tol=1e-12, abs_tol=0), label
    elif isinstance(actual, int):
        assert actual == int(text), label
    else:
        assert actual == text, label


def main():
    identity = env.database_info()
    connection = env.connect()
    report = {"database": identity, "status": "PASS", "mode": "preview_only"}
    try:
        source_cells = rows("preview/single_cell_data_preview.csv")
        stored_cells = read_table(connection, "single_cell_data")
        assert len(stored_cells) == len(source_cells) == 2621
        by_cell = {row["cell_id"]: row for row in stored_cells}
        assert set(by_cell) == {row["cell_id"] for row in source_cells}
        for row in source_cells:
            for key, value in row.items():
                equal(by_cell[row["cell_id"]][key], value, f"cell {row['cell_id']} {key}")
        source_candidates = rows("tables/aging_ncrna_candidates.csv")
        stored_candidates = read_table(connection, "aging_ncrna_candidate")
        assert len(stored_candidates) == len(source_candidates) == 19
        by_key = {row["candidate_key"]: row for row in stored_candidates}
        id_map = {}
        for row in source_candidates:
            target = by_key[row["candidate_key"]]
            assert target["source_release"] == "2026-09-23_v1"
            id_map[row["id"]] = target["id"]
            for key, value in row.items():
                if key != "id":
                    equal(target[key], value, f"candidate {row['candidate_key']} {key}")
        for table, source_path, keys, expected in [
            ("ncrna_partner_gene", "tables/ncrna_partner_genes.csv", ("candidate_id", "mrna_gene"), 3800),
            ("ncrna_enrichment_term", "tables/ncrna_enrichment_terms.csv", ("candidate_id", "database", "term_id"), 53006),
        ]:
            source = rows(source_path)
            stored = read_table(connection, table)
            assert len(source) == len(stored) == expected
            lookup = {tuple(row[k] for k in keys): row for row in stored}
            assert len(lookup) == expected
            for row in source:
                actual_candidate_id = id_map[row["candidate_id"]]
                key = tuple(actual_candidate_id if k == "candidate_id" else row[k] for k in keys)
                target = lookup[key]
                for field, value in row.items():
                    if field not in ("id", "candidate_id"):
                        equal(target[field], value, f"{table} {key} {field}")
            report[table + "_rows"] = len(stored)
        with connection.cursor() as cursor:
            cursor.execute("SELECT candidate_id, COUNT(*), MIN(`rank`), MAX(`rank`) FROM ncrna_partner_gene GROUP BY candidate_id")
            assert all(count == 200 and low == 1 and high == 200 for _, count, low, high in cursor.fetchall())
            cursor.execute("SELECT COUNT(*) FROM ncrna_enrichment_term WHERE significant_fdr025=1")
            assert cursor.fetchone()[0] == 114
            cursor.execute("SELECT COUNT(*) FROM ncrna_enrichment_term WHERE q_value IS NULL")
            report["nullable_q_values"] = cursor.fetchone()[0]
            cursor.execute("SELECT COUNT(*) FROM ncrna_partner_gene WHERE spearman_r < 0")
            report["negative_partner_correlations"] = cursor.fetchone()[0]
            for child in ["ncrna_partner_gene", "ncrna_enrichment_term"]:
                cursor.execute(f"SELECT COUNT(*) FROM `{child}` child LEFT JOIN aging_ncrna_candidate parent ON child.candidate_id=parent.id WHERE parent.id IS NULL")
                assert cursor.fetchone()[0] == 0
            unchanged = {}
            for table in ["processed_cluster_markers", "gene", "cellid", "expression"]:
                cursor.execute(f"SELECT COUNT(*) FROM `{table}`")
                unchanged[table] = cursor.fetchone()[0]
            assert all(value == 0 for value in unchanged.values())
            report["unchanged_legacy_tables"] = unchanged
            cursor.execute("SELECT c.gene, c.analysis_unit, COUNT(p.id) FROM aging_ncrna_candidate c JOIN ncrna_partner_gene p ON p.candidate_id=c.id WHERE c.gene='XIST' GROUP BY c.id,c.gene,c.analysis_unit ORDER BY c.analysis_unit")
            report["representative_gene_lookup"] = [{"gene": gene, "analysis_unit": unit, "partners": count} for gene, unit, count in cursor.fetchall()]
            assert len(report["representative_gene_lookup"]) == 2
            cursor.execute("SELECT COUNT(*) FROM information_schema.SCHEMATA WHERE SCHEMA_NAME='test_ncrna_local'")
            assert cursor.fetchone()[0] == 0
        report.update(preview_cells=len(stored_cells), donors=len({r["personid"] for r in stored_cells}), display_types=len({r["cell_type"] for r in stored_cells}), candidates=len(stored_candidates), unique_candidate_genes=len({r["gene"] for r in stored_candidates}), significant_enrichment_terms=114)
    finally:
        connection.close()
    opener = build_opener(ProxyHandler({}))
    with opener.open("http://127.0.0.1:8000/agencrna/api/full-dataset/", timeout=20) as response:
        api_rows = [json.loads(line) for line in response.read().decode("utf-8").splitlines() if line]
    assert api_rows and {r["cell_id"] for r in api_rows} <= set(by_cell)
    report["existing_cell_api_rows"] = len(api_rows)
    template_hashes = json.loads((env.ENV_DIR / "reports/static-step3-changes.json").read_text(encoding="utf-8"))
    for name, metadata in template_hashes.items():
        assert hashlib.sha256((env.WORKSPACE / "ncRNAdatabase/templates" / name).read_bytes()).hexdigest() == metadata["after"]
    report["unchanged_templates"] = len(template_hashes)
    report["package_checksum_file_sha256"] = hashlib.sha256((PACKAGE / "checksums.sha256").read_bytes()).hexdigest()
    report["images_deployed"] = False
    path = env.LOGS.parent / "reports/preview-import-validation-20260924.json"
    path.write_text(json.dumps(report, ensure_ascii=False, indent=2), encoding="utf-8")
    env.audit("Preview import independent read-back PASS: all imported CSV fields and foreign keys agree; 2621/19/3800/53006 rows; legacy marker/expression tables remain empty; six templates unchanged. Report=" + str(path))
    print(json.dumps(report, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
