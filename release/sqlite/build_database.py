"""Build a new SQLite database from sealed exports without accessing MySQL.

Refuses existing build/final databases. A failed build is retained for inspection;
the caller must deliberately select a fresh release directory for another build.
"""
import argparse
from datetime import datetime, timezone
import hashlib
import json
import math
import os
from pathlib import Path
import re
import secrets
import sqlite3
import sys
import time

ROOT = Path(os.environ["AGENCRNA_ROOT"]).resolve()
SOURCE_RELEASE = "2026-09-23_v1"
MARKER_RELEASE = "2026-09-24_markers_v1"
BATCH_SIZE = 1000
EXPECTED_COUNTS = {
    "SingleCellData": 607079, "AgingNcRNACandidate": 19,
    "NcRNAPartnerGene": 3800, "NcRNAEnrichmentTerm": 53006,
    "ClusterMarker": 26634, "Gene": 0, "Cell": 0, "Expression": 0,
}
SOURCES = {
    "SingleCellData": "tables/single_cell_data.csv",
    "AgingNcRNACandidate": "tables/aging_ncrna_candidates.csv",
    "NcRNAPartnerGene": "tables/ncrna_partner_genes.csv",
    "NcRNAEnrichmentTerm": "tables/ncrna_enrichment_terms.csv",
    "ClusterMarker": "findallmarkers_full.csv",
}
MARKER_HEADERS = ["p_val", "avg_log2FC", "pct.1", "pct.2", "p_val_adj", "cluster", "gene"]


def audit(message):
    with (ROOT / "change.log").open("a", encoding="utf-8") as stream:
        stream.write(f"\n[{datetime.now().astimezone().isoformat(timespec='seconds')}] sqlite-database-build: {message}\n")


def hash_file(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def typed_field(value, field):
    """Convert CSV values strictly, including SQLite's unenforced varchar limits."""
    from django.db import models
    if value == "" and field.null:
        return None
    if value == "":
        raise ValueError(f"Required field is empty: {field.name}")
    if isinstance(field, models.BooleanField):
        if value not in ("0", "1"):
            raise ValueError(f"Invalid boolean: {field.name}")
        return int(value)
    if isinstance(field, models.IntegerField) or field.is_relation:
        if not re.fullmatch(r"-?[0-9]+", value):
            raise ValueError(f"Invalid integer: {field.name}")
        result = int(value)
        if not -(2 ** 63) <= result < 2 ** 63:
            raise ValueError(f"Integer exceeds SQLite range: {field.name}")
        if (isinstance(field, models.PositiveIntegerField) and result < 0) or ((field.primary_key or field.is_relation) and result <= 0):
            raise ValueError(f"Invalid positive identifier/count: {field.name}")
        return result
    if isinstance(field, models.FloatField):
        result = float(value)
        if not math.isfinite(result):
            raise ValueError(f"Non-finite number: {field.name}")
        return result
    if isinstance(field, (models.CharField, models.TextField)):
        if field.max_length is not None and len(value) > field.max_length:
            raise ValueError(f"Value exceeds max_length={field.max_length}: {field.name}")
        if "\x00" in value:
            raise ValueError(f"NUL in text field: {field.name}")
        return value
    raise TypeError(f"Unsupported source field type: {field.name}: {type(field).__name__}")


def insert_rows(cursor, model, headers, raw_rows, expected_count, progress=None):
    """Insert source IDs and db_column names exactly, using bounded batches."""
    from django.db import connection
    field_map = {name: field for field in model._meta.fields for name in (field.name, field.attname)}
    mapped = [{"ncRNA_biotype": "ncrna_biotype", "pct.1": "pct1", "pct.2": "pct2"}.get(name, name) for name in headers]
    if len(set(mapped)) != len(mapped):
        raise ValueError("Duplicate mapped column")
    fields = [field_map[name] for name in mapped]
    add_release = model.__name__ == "AgingNcRNACandidate"
    if add_release:
        fields.append(field_map["source_release"])
    quote = connection.ops.quote_name
    sql = "INSERT INTO " + quote(model._meta.db_table) + " (" + ", ".join(quote(field.column) for field in fields) + ") VALUES (" + ", ".join(["%s"] * len(fields)) + ")"
    batch, count = [], 0
    for raw in raw_rows:
        values = [typed_field(raw[name], field) for name, field in zip(headers, fields)]
        if add_release:
            values.append(typed_field(SOURCE_RELEASE, fields[-1]))
        batch.append(values)
        count += 1
        if count > expected_count:
            raise ValueError(f"Too many rows for {model.__name__}")
        if len(batch) == BATCH_SIZE:
            cursor.executemany(sql, batch)
            batch.clear()
        if progress and count % 100000 == 0:
            progress(f"{model.__name__}: {count} rows")
    if batch:
        cursor.executemany(sql, batch)
    if count != expected_count:
        raise ValueError(f"Row count mismatch for {model.__name__}: {count}, expected {expected_count}")
    return count


def validate_database(cursor, models):
    """Check exact cohort/cardinality and referential constraints before commit."""
    from django.db import connection
    quote = connection.ops.quote_name
    counts = {}
    for name, expected in EXPECTED_COUNTS.items():
        cursor.execute("SELECT COUNT(*) FROM " + quote(models[name]._meta.db_table))
        counts[name] = cursor.fetchone()[0]
        if counts[name] != expected:
            raise ValueError(f"Unexpected final {name} count: {counts[name]}")
    cursor.execute('SELECT COUNT(DISTINCT cell_type), COUNT(DISTINCT personid), COUNT(DISTINCT sample_source) FROM single_cell_data')
    cohort = dict(zip(["cell_types", "donors", "sources"], cursor.fetchone()))
    if cohort != {"cell_types": 25, "donors": 67, "sources": 21}:
        raise ValueError(f"Unexpected cohort cardinalities: {cohort}")
    cursor.execute('SELECT cluster, gene FROM processed_cluster_markers GROUP BY cluster, gene HAVING COUNT(*) > 1 LIMIT 1')
    if cursor.fetchone():
        raise ValueError("Duplicate marker natural identity")
    cursor.execute('SELECT DISTINCT cluster FROM processed_cluster_markers')
    groups = {row[0] for row in cursor.fetchall()}
    cursor.execute('SELECT DISTINCT cell_type FROM single_cell_data')
    if groups != {row[0] for row in cursor.fetchall()}:
        raise ValueError("Marker groups differ from imported cell types")
    cursor.execute('SELECT candidate_id FROM ncrna_partner_gene GROUP BY candidate_id HAVING COUNT(*) != 200 OR MIN(rank) != 1 OR MAX(rank) != 200 LIMIT 1')
    if cursor.fetchone():
        raise ValueError("Candidate partners must have all 200 ranks")
    cursor.execute("PRAGMA foreign_key_check")
    if cursor.fetchall():
        raise ValueError("SQLite foreign key check failed")
    return {"counts": counts, "cohort": cohort, "foreign_key_check": "PASS", "marker_identity_check": "PASS"}


def publish_database(build_path, final_path):
    """Publish a complete file atomically, without overwriting even on POSIX."""
    if final_path.exists():
        raise FileExistsError(f"Final database already exists: {final_path.name}")
    # Same-volume hard-link creation is atomic and fails if another publisher won.
    os.link(build_path, final_path)
    build_path.unlink()


def build_database(release):
    release = Path(release).resolve()
    build_path, final_path = release / "data/atlas.build.sqlite3", release / "data/atlas.sqlite3"
    if final_path.exists() or build_path.exists():
        raise FileExistsError("Refusing an existing build or final SQLite database")
    if not (release / "app/config/settings.py").is_file():
        raise ValueError("Stage the standalone application/config before building its database")
    from build_release import verify_package, stream_csv
    source = ROOT / "data/website_exports" / SOURCE_RELEASE
    markers = ROOT / "data/website_exports" / MARKER_RELEASE
    required = {"manifest.json", "schema.json", *[path for name, path in SOURCES.items() if name != "ClusterMarker"]}
    marker_required = {"manifest.json", "findallmarkers_full.csv", "COMPLETE"}
    source_hashes = verify_package(source, required)
    marker_hashes = verify_package(markers, marker_required)
    source_seal_hash, marker_seal_hash = hash_file(source / "checksums.sha256"), hash_file(markers / "checksums.sha256")
    schema = json.loads((source / "schema.json").read_text(encoding="utf-8"))
    if schema["release"] != SOURCE_RELEASE:
        raise ValueError("Unexpected sealed source release")
    manifest = json.loads((markers / "manifest.json").read_text(encoding="utf-8"))
    if manifest["release"] != MARKER_RELEASE or manifest["marker_count"] != EXPECTED_COUNTS["ClusterMarker"]:
        raise ValueError("Unexpected sealed marker release")
    started = time.perf_counter()
    audit("Starting fresh standalone database from verified sealed exports; no MySQL access.")
    os.environ["AGENCRNA_BUILD_RELEASE"] = str(release)
    os.environ["AGENCRNA_SECRET_KEY"] = secrets.token_urlsafe(48)
    os.environ["DJANGO_SETTINGS_MODULE"] = "build_settings"
    sys.dont_write_bytecode = True
    sys.path[:0] = [str(Path(__file__).resolve().parent), str(release / "app")]
    import django
    django.setup()
    if django.get_version() != "5.1.7":
        raise ValueError("Database build requires Django 5.1.7")
    from django.apps import apps
    from django.core.management import call_command
    from django.db import connection, transaction
    if connection.vendor != "sqlite" or Path(connection.settings_dict["NAME"]).resolve() != build_path:
        raise ValueError("Build settings did not select the new SQLite build file")
    models = {name: apps.get_model("app02", name) for name in EXPECTED_COUNTS}
    build_path.parent.mkdir(parents=True, exist_ok=True)
    with build_path.open("xb"):
        pass
    try:
        with connection.cursor() as cursor:
            cursor.execute("PRAGMA journal_mode=DELETE")
            cursor.execute("PRAGMA synchronous=FULL")
        call_command("migrate", interactive=False, verbosity=1)
        with transaction.atomic():
            with connection.cursor() as cursor:
                for name, path in SOURCES.items():
                    if name == "ClusterMarker":
                        source_path, headers = markers / path, MARKER_HEADERS
                    else:
                        source_path = source / path
                        headers = schema["tables"][path]["columns"]
                        if schema["tables"][path]["rows"] != EXPECTED_COUNTS[name]:
                            raise ValueError(f"Sealed schema count disagreement: {name}")
                    count = insert_rows(cursor, models[name], headers, stream_csv(source_path, headers), EXPECTED_COUNTS[name], lambda text: print(text, flush=True))
                    print(f"Loaded {name}: {count}", flush=True)
                validation = validate_database(cursor, models)
                if verify_package(source, required) != source_hashes or verify_package(markers, marker_required) != marker_hashes:
                    raise ValueError("A source package changed during import")
                if hash_file(source / "checksums.sha256") != source_seal_hash or hash_file(markers / "checksums.sha256") != marker_seal_hash:
                    raise ValueError("A package checksum manifest changed during import")
        with connection.cursor() as cursor:
            cursor.execute("VACUUM")
            cursor.execute("ANALYZE")
            cursor.execute("PRAGMA integrity_check")
            integrity = [row[0] for row in cursor.fetchall()]
            if integrity != ["ok"]:
                raise ValueError(f"SQLite integrity check failed: {integrity}")
            cursor.execute("PRAGMA foreign_key_check")
            if cursor.fetchall():
                raise ValueError("SQLite foreign keys failed after finalization")
            cursor.execute("SELECT type, name, tbl_name, sql FROM sqlite_master WHERE sql IS NOT NULL ORDER BY type, name")
            schema_objects = [dict(zip(["type", "name", "table", "sql"], row)) for row in cursor.fetchall()]
            cursor.execute("SELECT app, name FROM django_migrations ORDER BY app, name")
            migrations = [list(row) for row in cursor.fetchall()]
            cursor.execute("PRAGMA journal_mode")
            if cursor.fetchone()[0].lower() != "delete":
                raise ValueError("Final database must use DELETE journal mode")
        connection.close()
        for suffix in ("-wal", "-shm", "-journal"):
            if Path(str(build_path) + suffix).exists():
                raise ValueError(f"Unexpected SQLite sidecar: {suffix}")
        with sqlite3.connect(build_path.as_uri() + "?mode=ro", uri=True) as readonly:
            try:
                readonly.execute("CREATE TABLE __readonly_probe (value INTEGER)")
            except sqlite3.OperationalError as error:
                if "readonly" not in str(error).lower():
                    raise
            else:
                raise ValueError("Read-only SQLite probe unexpectedly allowed writes")
        readonly.close()
        report = {"status": "PASS", "created_at": datetime.now(timezone.utc).isoformat(),
                  "django": django.get_version(), "sqlite": sqlite3.sqlite_version,
                  "source_release": SOURCE_RELEASE, "marker_release": MARKER_RELEASE,
                  "source_checksums_sha256": source_seal_hash, "marker_checksums_sha256": marker_seal_hash,
                  "source_files": {path: source_hashes[path] for path in sorted(required)},
                  "marker_files": {path: marker_hashes[path] for path in sorted(marker_required)},
                  "integrity_check": integrity, "readonly_probe": "PASS", "journal_mode": "delete",
                  "migrations": migrations, "schema": schema_objects,
                  "database_sha256": hash_file(build_path), "database_bytes": build_path.stat().st_size,
                  "elapsed_seconds": round(time.perf_counter() - started, 3), **validation}
        # Reporting failure occurs before publication, so an incomplete result stays a build.
        report_path = release / "data/build-report.json"
        with report_path.open("x", encoding="utf-8") as stream:
            json.dump(report, stream, ensure_ascii=False, indent=2)
            stream.write("\n")
        publish_database(build_path, final_path)
        audit(f"PASS; cells={validation['counts']['SingleCellData']}; markers={validation['counts']['ClusterMarker']}; database_sha256={report['database_sha256']}.")
        print(json.dumps({key: value for key, value in report.items() if key != "schema"}, ensure_ascii=False, indent=2), flush=True)
        return report
    except Exception as exc:
        connection.close()
        audit(f"FAILED ({type(exc).__name__}); final database not overwritten; build retained for inspection.")
        raise


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--release", type=Path, required=True)
    args = parser.parse_args()
    build_database(args.release)


if __name__ == "__main__":
    main()
