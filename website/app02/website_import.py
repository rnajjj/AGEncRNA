"""Validate sealed website data and reconcile it without overwrites or deletions."""
from collections import defaultdict
from contextlib import contextmanager
import csv
import hashlib
import json
import math
from itertools import islice
from pathlib import Path, PurePosixPath
import re

from django.conf import settings
from django.db import connection, models, transaction

from .models import AgingNcRNACandidate, NcRNAEnrichmentTerm, NcRNAPartnerGene, SingleCellData

FILES = {
    "cells": "preview/single_cell_data_preview.csv",
    "candidates": "tables/aging_ncrna_candidates.csv",
    "partners": "tables/ncrna_partner_genes.csv",
    "enrichment": "tables/ncrna_enrichment_terms.csv",
}
HEADERS = {
    "cells": "cell_id cell_type sample_source sample_id personid gender age nfeature_rna ncount_rna percent_mt log10_genes_per_umi seurat_cluster age_group umap_1 umap_2".split(),
    "candidates": "id candidate_key analysis_unit gene ncRNA_biotype fdr_ncrna_subset logfc_per_year direction confidence_tier age_trend_image correlation_histogram_image".split(),
    "partners": "id candidate_id mrna_gene spearman_r rank".split(),
    "enrichment": "id candidate_id database term_id description gene_ratio background_ratio p_value p_adjust q_value gene_ids gene_count rich_factor fold_enrichment z_score significant_fdr025".split(),
}
MODEL_TYPES = {"cells": SingleCellData, "candidates": AgingNcRNACandidate, "partners": NcRNAPartnerGene, "enrichment": NcRNAEnrichmentTerm}
CELL_BATCH_SIZE = 1000


class CellRows:
    """Re-readable cells; retain only identity strings during validation."""

    def __init__(self, path, table, checksum):
        self.path, self.table, self.checksum = path, table, checksum

    def __len__(self):
        return self.table["rows"]

    def __iter__(self):
        seen = set()
        with self.path.open(encoding="utf-8-sig", newline="") as stream:
            reader = csv.DictReader(stream)
            if reader.fieldnames != HEADERS["cells"] or reader.fieldnames != self.table["columns"]:
                raise ValueError(f"Unexpected CSV header: {self.path}")
            for raw in reader:
                if None in raw or any(v is None for v in raw.values()):
                    raise ValueError(f"Malformed CSV row: {self.path}")
                row = {name: convert(SingleCellData, name, value) for name, value in raw.items()}
                if row["cell_id"] in seen:
                    raise ValueError(f"Duplicate source IDs: {self.path}")
                seen.add(row["cell_id"])
                if row["nfeature_rna"] <= 0 or row["ncount_rna"] < row["nfeature_rna"] or not 0 <= row["percent_mt"] <= 100:
                    raise ValueError("Invalid cell QC fields")
                yield row
        if not seen or len(seen) != len(self):
            raise ValueError(f"Unexpected CSV row count: {self.path}")
        # Recheck on every pass so a changed file cannot be committed after loading.
        if sha256(self.path) != self.checksum:
            raise ValueError(f"Package checksum mismatch: {self.path}")


class ImportConflict(ValueError):
    """The package would overwrite or mix incompatible existing records."""


def sha256(path):
    value = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            value.update(block)
    return value.hexdigest()


def inside(root, relative):
    rel = PurePosixPath(relative)
    if not relative or rel.is_absolute() or ".." in rel.parts or "\\" in relative or ":" in relative:
        raise ValueError("Invalid package-relative path")
    target = (root / relative).resolve()
    if not target.is_relative_to(root.resolve()):
        raise ValueError("Package path escapes its directory")
    return target


def require_local_database():
    allowed = getattr(settings, "WEBSITE_IMPORT_DATABASE_NAMES", ())
    config = connection.settings_dict
    if not allowed or connection.vendor != "mysql" or config["NAME"] not in allowed:
        raise ValueError("Importer is not enabled for this database")
    if config["HOST"] != getattr(settings, "WEBSITE_IMPORT_HOST", None) or config["HOST"] not in ("127.0.0.1", "localhost"):
        raise ValueError("Importer requires the configured loopback host")
    if int(config["PORT"]) != getattr(settings, "WEBSITE_IMPORT_PORT", None):
        raise ValueError("Importer requires the configured local port")
    with connection.cursor() as cursor:
        cursor.execute("SELECT DATABASE(), @@port, @@datadir")
        name, port, directory = cursor.fetchone()
    expected = getattr(settings, "WEBSITE_IMPORT_DATADIR", None)
    if name != config["NAME"] or port != int(config["PORT"]) or not expected or Path(directory).resolve() != Path(expected).resolve():
        raise ValueError("Actual MySQL instance does not match the configured local target")
    return {"name": name, "host": config["HOST"], "port": port, "datadir": directory}


def integer(value, label):
    if not re.fullmatch(r"[0-9]+", str(value)):
        raise ValueError(f"Invalid integer: {label}")
    return int(value)


def probability(value, label):
    if not 0 <= value <= 1:
        raise ValueError(f"Probability out of range: {label}")


def stable_key(unit, gene):
    payload = json.dumps([unit, gene], ensure_ascii=False, separators=(",", ":"))
    return "nc_" + hashlib.sha256(payload.encode("utf-8")).hexdigest()[:20]


def convert(model, name, raw):
    field = model._meta.get_field(name)
    if raw == "" and field.null:
        return None
    if raw == "":
        raise ValueError(f"Required field empty: {model.__name__}.{name}")
    if isinstance(field, models.BooleanField):
        if raw not in ("0", "1"):
            raise ValueError(f"Boolean must be 0/1: {name}")
        return raw == "1"
    if isinstance(field, models.IntegerField):
        return field.clean(integer(raw, name), None)
    if isinstance(field, models.FloatField):
        value = float(raw)
        if not math.isfinite(value):
            raise ValueError(f"Non-finite value: {name}")
        return field.clean(value, None)
    return field.clean(raw, None)


def load_preview_package(directory, cells="preview"):
    """Validate a package; full cells are a re-readable stream, preview stays a list."""
    if cells not in ("preview", "full"):
        raise ValueError("Cells must be preview or full")
    files = dict(FILES)
    if cells == "full":
        files["cells"] = "tables/single_cell_data.csv"
    root = Path(directory).resolve()
    checksums = inside(root, "checksums.sha256")
    covered = {}
    for line in checksums.read_text(encoding="utf-8").splitlines():
        checksum, relative = line.split("  ", 1)
        if not re.fullmatch(r"[0-9a-f]{64}", checksum) or relative in covered:
            raise ValueError("Invalid or duplicate checksum entry")
        path = inside(root, relative)
        if sha256(path) != checksum:
            raise ValueError(f"Package checksum mismatch: {relative}")
        covered[relative] = checksum
    required = {"manifest.json", "schema.json", "validation_report.json", "mappings/candidate_images.csv", *files.values()}
    if not required <= covered.keys():
        raise ValueError("Package checksum coverage is incomplete")
    manifest = json.loads((root / "manifest.json").read_text(encoding="utf-8"))
    schema = json.loads((root / "schema.json").read_text(encoding="utf-8"))
    validation = json.loads((root / "validation_report.json").read_text(encoding="utf-8"))
    release = manifest["release"]
    if schema["release"] != release or validation.get("status") != "PASS" or not re.fullmatch(r"[A-Za-z0-9_.-]{1,64}", release):
        raise ValueError("Package release or validation status is invalid")
    for entry in manifest["output_files"]:
        relative = entry["path"]
        if covered.get(relative) != entry["sha256"] or inside(root, relative).stat().st_size != entry["bytes"]:
            raise ValueError(f"Manifest checksum disagreement: {relative}")
    rows = {}
    for kind, relative in files.items():
        if kind == "cells" and cells == "full":
            data = CellRows(inside(root, relative), schema["tables"][relative], covered[relative])
            for _ in data:
                pass
            rows[kind] = data
            continue
        with inside(root, relative).open(encoding="utf-8-sig", newline="") as stream:
            reader = csv.DictReader(stream)
            if reader.fieldnames != HEADERS[kind] or reader.fieldnames != schema["tables"][relative]["columns"]:
                raise ValueError(f"Unexpected CSV header: {relative}")
            converted = []
            for row in reader:
                if None in row or any(v is None for v in row.values()):
                    raise ValueError(f"Malformed CSV row: {relative}")
                item = {}
                for name, value in row.items():
                    if name in ("id", "candidate_id"):
                        item["_source_id" if name == "id" else "_candidate_source_id"] = integer(value, name)
                    else:
                        target = "ncrna_biotype" if name == "ncRNA_biotype" else name
                        item[target] = convert(MODEL_TYPES[kind], target, value)
                converted.append(item)
        if len(converted) != schema["tables"][relative]["rows"] or not converted:
            raise ValueError(f"Unexpected CSV row count: {relative}")
        identity = "cell_id" if kind == "cells" else "_source_id"
        if len({r[identity] for r in converted}) != len(converted):
            raise ValueError(f"Duplicate source IDs: {relative}")
        rows[kind] = converted
    if cells == "preview" and len(rows["cells"]) > 10000:
        raise ValueError("This command accepts only small preview cohorts, not full-cell imports")
    for cell in rows["cells"] if cells == "preview" else ():
        if cell["nfeature_rna"] <= 0 or cell["ncount_rna"] < cell["nfeature_rna"] or not 0 <= cell["percent_mt"] <= 100:
            raise ValueError("Invalid cell QC fields")
    candidates = {r["_source_id"]: r for r in rows["candidates"]}
    business_keys = set()
    for row in candidates.values():
        key = (row["analysis_unit"], row["gene"])
        if key in business_keys or row["candidate_key"] != stable_key(*key):
            raise ValueError("Invalid or duplicate candidate business identity")
        business_keys.add(key)
        if row["confidence_tier"] != "high_confidence" or not 0 <= row["fdr_ncrna_subset"] < 0.05:
            raise ValueError("This package importer accepts only the high-confidence candidate subset")
        if not ((row["direction"] == "up" and row["logfc_per_year"] > 0) or (row["direction"] == "down" and row["logfc_per_year"] < 0)):
            raise ValueError("Candidate direction does not match its age coefficient")
        row["source_release"] = release
        for name in ("age_trend_image", "correlation_histogram_image"):
            path = "assets/" + row[name]
            if path not in covered or not inside(root, path).is_file():
                raise ValueError("Candidate image is not covered by package checksums")
    partners = defaultdict(list)
    for row in rows["partners"]:
        cid = row["_candidate_source_id"]
        if cid not in candidates:
            raise ValueError("Partner refers to a missing candidate")
        if not -1 <= row["spearman_r"] <= 1 or not 1 <= row["rank"] <= 200:
            raise ValueError("Invalid partner correlation/rank")
        partners[cid].append(row)
    for cid in candidates:
        group = partners[cid]
        if sorted(r["rank"] for r in group) != list(range(1, 201)) or len({r["mrna_gene"] for r in group}) != 200:
            raise ValueError("Every candidate must have 200 uniquely ranked partner genes")
    term_keys = set()
    for row in rows["enrichment"]:
        cid = row["_candidate_source_id"]
        key = (cid, row["database"], row["term_id"])
        if cid not in candidates or key in term_keys:
            raise ValueError("Missing candidate or duplicate enrichment term")
        term_keys.add(key)
        probability(row["p_value"], "p_value")
        probability(row["p_adjust"], "p_adjust")
        if row["q_value"] is not None:
            probability(row["q_value"], "q_value")
        if row["significant_fdr025"] != (row["p_adjust"] < 0.25):
            raise ValueError("Enrichment report flag does not match the 0.25 threshold")
    with (root / "mappings/candidate_images.csv").open(encoding="utf-8-sig", newline="") as stream:
        images = list(csv.DictReader(stream))
    seen_images = set()
    for row in images:
        cid = integer(row["candidate_id"], "candidate_id")
        key = (cid, row["kind"])
        if cid not in candidates or key in seen_images or row["kind"] not in ("age_trend", "correlation_histogram"):
            raise ValueError("Invalid candidate image mapping")
        seen_images.add(key)
        parent = candidates[cid]
        column = "age_trend_image" if row["kind"] == "age_trend" else "correlation_histogram_image"
        if row["candidate_key"] != parent["candidate_key"] or row["static_path"] != parent[column] or covered.get("assets/" + row["static_path"]) != row["sha256"]:
            raise ValueError("Image mapping disagrees with its candidate or checksum")
    if len(images) != 2 * len(candidates):
        raise ValueError("Every candidate needs two image mappings")
    return {"root": str(root), "release": release, "cells": cells, "checksum_file_sha256": sha256(checksums), "rows": rows, "counts": {kind: len(data) for kind, data in rows.items()}, "image_count": len(images)}


def same_value(actual, expected):
    if isinstance(expected, float) and actual is not None:
        return math.isclose(actual, expected, rel_tol=1e-12, abs_tol=0)
    return actual == expected


def insert_missing(model, expected, key_fields, scope, exact_scope=False):
    fields = list(expected[0])
    existing = {tuple(row[f] for f in key_fields): row for row in scope.values(*fields)}
    intended = {tuple(row[f] for f in key_fields) for row in expected}
    if exact_scope and set(existing) - intended:
        raise ImportConflict(f"Unexpected existing {model.__name__} rows for these candidates")
    missing = []
    for row in expected:
        key = tuple(row[f] for f in key_fields)
        stored = existing.get(key)
        if stored is None:
            missing.append(model(**row))
        elif any(not same_value(stored[field], row[field]) for field in fields):
            raise ImportConflict(f"Existing {model.__name__} differs at identity {key}; no overwrite permitted")
    if missing:
        model.objects.bulk_create(missing, batch_size=1000)
    return len(missing)


@contextmanager
def import_lock():
    name = "website_import:" + connection.settings_dict["NAME"]
    with connection.cursor() as cursor:
        cursor.execute("SELECT GET_LOCK(%s, 10)", [name])
        if cursor.fetchone()[0] != 1:
            raise ImportConflict("Another import is using this database")
    try:
        yield
    finally:
        with connection.cursor() as cursor:
            cursor.execute("SELECT RELEASE_LOCK(%s)", [name])


def apply_preview_package(batch):
    require_local_database()
    clean = lambda row: {k: v for k, v in row.items() if not k.startswith("_")}
    rows = batch["rows"]
    with import_lock(), transaction.atomic():
        created = {}
        created["cells"] = 0
        cell_iterator = iter(rows["cells"])
        while expected_cells := list(islice(cell_iterator, CELL_BATCH_SIZE)):
            created["cells"] += insert_missing(SingleCellData, expected_cells, ["cell_id"], SingleCellData.objects.filter(cell_id__in=[r["cell_id"] for r in expected_cells]))
        expected_candidates = [clean(r) for r in rows["candidates"]]
        keys = [r["candidate_key"] for r in expected_candidates]
        created["candidates"] = insert_missing(AgingNcRNACandidate, expected_candidates, ["candidate_key"], AgingNcRNACandidate.objects.filter(candidate_key__in=keys))
        actual_ids = dict(AgingNcRNACandidate.objects.filter(candidate_key__in=keys).values_list("candidate_key", "id"))
        id_map = {r["_source_id"]: actual_ids[r["candidate_key"]] for r in rows["candidates"]}
        expected_partners = [{**clean(r), "candidate_id": id_map[r["_candidate_source_id"]]} for r in rows["partners"]]
        created["partners"] = insert_missing(NcRNAPartnerGene, expected_partners, ["candidate_id", "mrna_gene"], NcRNAPartnerGene.objects.filter(candidate_id__in=id_map.values()), exact_scope=True)
        expected_terms = [{**clean(r), "candidate_id": id_map[r["_candidate_source_id"]]} for r in rows["enrichment"]]
        created["enrichment"] = insert_missing(NcRNAEnrichmentTerm, expected_terms, ["candidate_id", "database", "term_id"], NcRNAEnrichmentTerm.objects.filter(candidate_id__in=id_map.values()), exact_scope=True)
    return {"created": created, "already_present": {kind: batch["counts"][kind] - amount for kind, amount in created.items()}, "candidate_id_map": id_map}
