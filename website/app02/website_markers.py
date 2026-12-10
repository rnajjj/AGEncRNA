"""Validate and insert sealed final-group markers into the guarded local database."""
import csv
import json
import math
from pathlib import Path
import re

from django.db import transaction

from .models import ClusterMarker, SingleCellData
from .website_import import ImportConflict, convert, import_lock, inside, require_local_database, sha256

MARKER_FILE = "findallmarkers_full.csv"
HEADERS = ["p_val", "avg_log2FC", "pct.1", "pct.2", "p_val_adj", "cluster", "gene"]
METHOD = {
    "assay": "RNA", "slot": "data", "test": "wilcox", "only_pos": True,
    "min_pct": 0.25, "logfc_threshold": 0.25, "return_thresh": 0.01,
    "adjustment": "bonferroni", "n_features": 43459,
}
BATCH_SIZE = 1000


def load_marker_package(directory):
    """Read a completed, checksummed export without writing to any database."""
    root = Path(directory).resolve()
    checksum_path = inside(root, "checksums.sha256")
    checksum_hash = sha256(checksum_path)
    covered = {}
    for line in checksum_path.read_text(encoding="utf-8").splitlines():
        checksum, relative = line.split("  ", 1)
        if not re.fullmatch(r"[0-9a-f]{64}", checksum) or relative in covered:
            raise ValueError("Invalid or duplicate checksum entry")
        if sha256(inside(root, relative)) != checksum:
            raise ValueError(f"Marker package checksum mismatch: {relative}")
        covered[relative] = checksum
    required = {"manifest.json", MARKER_FILE, "METHOD.txt", "source_hashes.csv", "COMPLETE"}
    if not required <= covered.keys():
        raise ValueError("Marker package checksum coverage is incomplete")
    manifest = json.loads(inside(root, "manifest.json").read_text(encoding="utf-8"))
    release = manifest.get("release", "")
    if not isinstance(release, str) or not re.fullmatch(r"[A-Za-z0-9_.-]{1,64}", release):
        raise ValueError("Invalid marker release")
    method = manifest.get("method", {})
    if not isinstance(method, dict) or any(method.get(k) != v for k, v in METHOD.items()):
        raise ValueError("Marker method does not match the final RNA Wilcoxon export")
    if method["only_pos"] is not True:
        raise ValueError("Marker method requires only_pos=true")
    if not isinstance(manifest.get("source"), dict) or not manifest["source"]:
        raise ValueError("Marker source provenance is required")
    entries = set()
    for entry in manifest["output_files"]:
        relative = entry["path"]
        if relative in entries or covered.get(relative) != entry["sha256"]:
            raise ValueError(f"Manifest checksum disagreement: {relative}")
        if inside(root, relative).stat().st_size != entry["bytes"]:
            raise ValueError(f"Manifest file-size disagreement: {relative}")
        entries.add(relative)
    if not required - {"manifest.json"} <= entries:
        raise ValueError("Marker manifest coverage is incomplete")
    rows, keys = [], set()
    with inside(root, MARKER_FILE).open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream)
        if reader.fieldnames != HEADERS:
            raise ValueError("Unexpected marker CSV header")
        for raw in reader:
            if None in raw or any(value is None for value in raw.values()):
                raise ValueError("Malformed marker CSV row")
            row = {name.replace("pct.", "pct"): convert(
                ClusterMarker, name.replace("pct.", "pct"), value
            ) for name, value in raw.items()}
            if any(not row[name].strip() or row[name] != row[name].strip() for name in ("cluster", "gene")):
                raise ValueError("Marker identities must be nonempty and trimmed")
            key = (row["cluster"], row["gene"])
            if key in keys:
                raise ValueError(f"Duplicate marker identity: {key}")
            keys.add(key)
            if not 0 <= row["p_val"] < 0.01 or not 0 <= row["p_val_adj"] <= 1:
                raise ValueError("Marker p-values violate the raw p < 0.01 export threshold")
            if row["avg_log2FC"] < 0.25:
                raise ValueError("Marker log2 fold change must be at least 0.25")
            if not all(0 <= row[name] <= 1 for name in ("pct1", "pct2")) or max(row["pct1"], row["pct2"]) < 0.25:
                raise ValueError("Marker detection fractions violate min.pct=0.25")
            expected_adjusted = min(1.0, row["p_val"] * 43459)
            if not math.isclose(row["p_val_adj"], expected_adjusted, rel_tol=1e-10, abs_tol=0.0):
                raise ValueError("Marker adjusted p-value does not match Bonferroni over 43459 features")
            rows.append(row)
    if not rows or type(manifest.get("marker_count")) is not int or len(rows) != manifest["marker_count"]:
        raise ValueError("Unexpected marker row count")
    # Detect mutations during validation; apply also reloads the entire sealed package.
    if sha256(checksum_path) != checksum_hash or sha256(inside(root, MARKER_FILE)) != covered[MARKER_FILE]:
        raise ValueError("Marker package changed during validation")
    return {
        "root": str(root), "release": release, "rows": rows,
        "marker_count": len(rows), "cluster_count": len({r["cluster"] for r in rows}),
        "checksum_file_sha256": checksum_hash, "file_hashes": covered,
        "source": manifest["source"], "method": method,
    }


def reconcile_markers(batch):
    """Reject incomplete/stale label sets, duplicate stored keys, extras and conflicts."""
    expected = {(row["cluster"], row["gene"]): row for row in batch["rows"]}
    actual_groups = set(SingleCellData.objects.values_list("cell_type", flat=True).distinct())
    if {key[0] for key in expected} != actual_groups:
        raise ImportConflict("Marker clusters must exactly match the imported cell types")
    seen = set()
    for row in ClusterMarker.objects.values(*batch["rows"][0]).iterator(chunk_size=BATCH_SIZE):
        key = (row["cluster"], row["gene"])
        if key in seen:
            raise ImportConflict(f"Duplicate existing marker identity: {key}")
        seen.add(key)
        if key not in expected:
            raise ImportConflict(f"Unexpected existing marker identity: {key}")
        if row != expected[key]:
            raise ImportConflict(f"Existing marker differs at identity {key}; no overwrite permitted")
    return [row for key, row in expected.items() if key not in seen]


def inspect_marker_package(batch):
    """Read-only reconciliation used by the default dry run."""
    require_local_database()
    with import_lock(), transaction.atomic():
        missing = reconcile_markers(batch)
    return {"missing": len(missing), "already_present": batch["marker_count"] - len(missing)}


def apply_marker_package(batch):
    """Insert only missing markers in one transaction under the shared import lock."""
    require_local_database()
    with import_lock(), transaction.atomic():
        current = load_marker_package(batch["root"])
        if current["checksum_file_sha256"] != batch["checksum_file_sha256"]:
            raise ImportConflict("Marker package changed after validation")
        missing = reconcile_markers(current)
        for start in range(0, len(missing), BATCH_SIZE):
            ClusterMarker.objects.bulk_create(
                [ClusterMarker(**row) for row in missing[start:start + BATCH_SIZE]],
                batch_size=BATCH_SIZE,
            )
    return {"created": len(missing), "already_present": current["marker_count"] - len(missing)}
