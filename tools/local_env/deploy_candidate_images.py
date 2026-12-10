"""Copy the sealed candidate plots into local static files without changing pixels."""
import csv
import hashlib
import json
from pathlib import Path, PurePosixPath
import shutil

import environment as env

PACKAGE = env.WORKSPACE / "data/website_exports/2026-09-23_v1"
STATIC = env.WORKSPACE / "ncRNAdatabase/static"


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    checksums = dict((line.split("  ", 1)[1], line.split("  ", 1)[0]) for line in (PACKAGE / "checksums.sha256").read_text(encoding="utf-8").splitlines())
    mapping = PACKAGE / "mappings/candidate_images.csv"
    assert digest(mapping) == checksums["mappings/candidate_images.csv"]
    with mapping.open(encoding="utf-8", newline="") as stream:
        rows = list(csv.DictReader(stream))
    assert len(rows) == 38
    connection = env.connect()
    with connection.cursor() as cursor:
        cursor.execute("SELECT candidate_key, age_trend_image, correlation_histogram_image FROM aging_ncrna_candidate WHERE source_release=%s", ("2026-09-23_v1",))
        candidates = {key: {"age_trend": age, "correlation_histogram": corr} for key, age, corr in cursor.fetchall()}
    connection.close()
    assert len(candidates) == 19
    pending = []
    for row in rows:
        relative = row["static_path"]
        rel = PurePosixPath(relative)
        assert not rel.is_absolute() and ".." not in rel.parts and "\\" not in relative and ":" not in relative
        assert candidates[row["candidate_key"]][row["kind"]] == relative
        source = (PACKAGE / "assets" / relative).resolve()
        target = (STATIC / relative).resolve()
        assert source.is_relative_to(PACKAGE.resolve()) and target.is_relative_to(STATIC.resolve())
        assert digest(source) == row["sha256"] == checksums["assets/" + relative]
        if target.exists():
            assert digest(target) == row["sha256"], "Refusing to replace different image content"
        pending.append((source, target, row))
    for source, target, row in pending:
        target.parent.mkdir(parents=True, exist_ok=True)
        if not target.exists():
            shutil.copyfile(source, target)
        assert digest(target) == row["sha256"]
    report = {"images": len(pending), "candidate_associations": len(candidates), "source_package_unchanged": True, "target": str(STATIC / "aging_ncrna/2026-09-23_v1"), "files": [{"path": row["static_path"], "sha256": row["sha256"]} for _, _, row in pending]}
    (env.ENV_DIR / "reports/candidate-image-deployment.json").write_text(json.dumps(report, indent=2), encoding="utf-8")
    env.audit("Deployed38 candidate PNGs to local website static directory; source/target/package hashes and candidate_key ownership all match. No image editing and no online deployment. Report=candidate-image-deployment.json.")
    print("Verified and copied38 original PNGs for19 candidates.")


if __name__ == "__main__":
    main()
