"""Validate fresh R marker outputs and seal their database-import manifest."""
import os
import csv
import hashlib
import json
import math
from datetime import datetime
from pathlib import Path

ROOT = Path(os.environ["AGENCRNA_ROOT"]).resolve()
OUT = ROOT / "data/website_exports/2026-09-24_markers_v1"


def sha256(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def rows(name, delimiter=","):
    with (OUT / name).open(encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle, delimiter=delimiter))


def main():
    assert (OUT / "COMPLETE").is_file(), "R export has not completed"
    assert not (OUT / "manifest.json").exists(), "Already sealed"
    for row in rows("output_hashes.csv"):
        assert sha256(OUT / row["file"]) == row["sha256"], row["file"]
    counts = rows("group_counts.csv")
    groups = {r["Cell_Type"] for r in counts}
    assert len(groups) == 25 and sum(int(r["n_cells"]) for r in counts) == 607079
    markers = rows("findallmarkers_full.csv")
    assert set(markers[0]) == {"p_val", "avg_log2FC", "pct.1", "pct.2", "p_val_adj", "cluster", "gene"}
    assert {r["cluster"] for r in markers} == groups
    seen = set()
    for row in markers:
        key = row["cluster"], row["gene"]
        assert key not in seen and key[1]
        seen.add(key)
        p, fc, p1, p2, padj = (float(row[x]) for x in ("p_val", "avg_log2FC", "pct.1", "pct.2", "p_val_adj"))
        assert all(map(math.isfinite, (p, fc, p1, p2, padj)))
        assert 0 <= p < 0.01 and fc >= 0.25
        assert 0 <= p1 <= 1 and 0 <= p2 <= 1 and max(p1, p2) >= 0.25
        assert math.isclose(padj, min(1, p * 43459), rel_tol=1e-10, abs_tol=1e-300)
    averages = {r["Cell_Type"]: r for r in rows("dotplot_average.tsv", "\t")}
    fractions = {r["Cell_Type"]: r for r in rows("dotplot_detection_fraction.tsv", "\t")}
    long = rows("dotplot_long.csv")
    assert set(averages) == set(fractions) == groups and len(long) == 950
    for row in long:
        cell, gene = row["Cell_Type"], row["gene"]
        avg, pct = float(row["average_expression"]), float(row["detection_fraction"])
        assert math.isfinite(avg) and avg >= 0 and 0 <= pct <= 1
        assert avg == float(averages[cell][gene]) and pct == float(fractions[cell][gene])
    # The runner has exited before this finalizer runs, so log hashes are stable.
    artifacts = sorted(p for p in OUT.iterdir() if p.is_file() and p.name not in {"manifest.json", "checksums.sha256"})
    manifest = {
        "release": OUT.name,
        "created_at": datetime.now().astimezone().isoformat(),
        "marker_count": len(markers),
        "method": {
            "assay": "RNA", "slot": "data", "test": "wilcox", "only_pos": True,
            "min_pct": 0.25, "logfc_threshold": 0.25, "return_thresh": 0.01,
            "adjustment": "bonferroni", "n_features": 43459,
            "base": 2, "max_cells_per_ident": "Inf", "densify": False,
            "comparison": "each final display group versus all other cells",
            "dotplot_average": "mean(expm1(RNA data)) including zeros",
            "dotplot_detection": "fraction of cells with RNA data > 0, range 0..1",
        },
        "source": {
            "files": rows("source_hashes.csv"),
            "n_cells": 607079, "n_groups": 25,
            "grouping": "Sub_cell_type, falling back to Cell_Type_L1 for missing/empty values",
            "labels_validated_against": "data/website_exports/2026-09-23_v1/tables/single_cell_data.csv",
            "presto_commit": "b5df6ee6097eb62522f2e557aa93ac21bab2d05f",
            "software": rows("software_versions.csv"),
            "prior_marker_tables_reused": False,
            "age_models_rerun": False,
            "finalizer_sha256": sha256(Path(__file__)),
        },
        "output_files": [{"path": p.name, "bytes": p.stat().st_size, "sha256": sha256(p)} for p in artifacts],
    }
    (OUT / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    hashed = artifacts + [OUT / "manifest.json"]
    (OUT / "checksums.sha256").write_text("".join(f"{sha256(p)}  {p.name}\n" for p in hashed), encoding="utf-8")
    with (ROOT / "change.log").open("a", encoding="utf-8") as handle:
        handle.write(f"\n[{datetime.now().astimezone().isoformat()}] final25-markers: Independently validated {len(markers)} markers across25groups, Bonferroni43459, filter thresholds,950dotplot rows and existing output hashes; sealed manifest.json/checksums.sha256.\n")
    print(json.dumps({"status": "PASS", "release": OUT.name, "markers": len(markers), "groups": 25, "hashed_files": len(hashed)}))


if __name__ == "__main__":
    main()
