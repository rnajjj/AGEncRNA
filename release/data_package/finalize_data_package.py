"""Refresh release metadata after documentation and pre-import normalization."""
import os
from datetime import datetime
import hashlib
import json
from pathlib import Path

import pandas as pd

ROOT = Path(os.environ["AGENCRNA_ROOT"]).resolve()
OUT = ROOT / "data/website_exports/2026-09-23_v1"


def digest(path):
    result = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(8 * 1024 * 1024), b""):
            result.update(block)
    return result.hexdigest()


def audit(message):
    with (ROOT / "change.log").open("a", encoding="utf-8") as stream:
        stream.write(f"\n[{datetime.now().astimezone().isoformat(timespec='seconds')}] data-package-metadata: {message}\n")


def main():
    # Restore UTF-8 producer paths after the Windows stdin transport replaced
    # Chinese characters with question marks in the initial metadata-only pass.
    audit_csv = OUT / "audits/marker_source_audit.csv"
    rows = pd.read_csv(audit_csv, dtype=str, keep_default_na=False, encoding="utf-8")
    rows.loc[rows.kind.isin(["dot_mean", "dot_fraction"]), "producer"] = "Rscript/\u5bfc\u51fa\u7f51\u7ad9\u6240\u9700\u8868\u8fbe\u6570\u636e.R"
    for path in rows.source_path:
        if not (ROOT / path).is_file():
            raise FileNotFoundError(path)
    for path in rows.producer:
        if path and not (ROOT / path).is_file():
            raise FileNotFoundError(path)
    rows.to_csv(audit_csv, index=False, encoding="utf-8", lineterminator="\n")
    fields = pd.read_csv(OUT / "field_dictionary.csv", dtype=str, keep_default_na=False)
    manifest = json.loads((OUT / "manifest.json").read_text(encoding="utf-8"))
    for entry in manifest["source_files"]:
        if entry["path"].startswith("scripts/website/"):
            path = ROOT / entry["path"]
            entry.update(bytes=path.stat().st_size, sha256=digest(path))
    existing = {entry["path"] for entry in manifest["source_files"]}
    extra = set(rows.source_path) | {p for p in rows.producer if p}
    extra.update(["scripts/website/test_data_contracts.py", "scripts/website/validate_data_package.py", "scripts/website/finalize_data_package.py"])
    for relative in sorted(extra - existing):
        path = ROOT / relative
        manifest["source_files"].append({"path": relative, "bytes": path.stat().st_size, "sha256": digest(path)})
    manifest["source_files"].sort(key=lambda item: item["path"])
    manifest["finalized_at"] = datetime.now().astimezone().isoformat()
    manifest["output_files"] = [{"path": p.relative_to(OUT).as_posix(), "bytes": p.stat().st_size, "sha256": digest(p)} for p in sorted(OUT.rglob("*")) if p.is_file() and p.name not in {"manifest.json", "validation_report.json", "checksums.sha256"}]
    (OUT / "manifest.json").write_text(json.dumps(manifest, ensure_ascii=False, indent=2), encoding="utf-8")
    audit(f"Finalized metadata: {len(rows)} marker audit rows, {len(fields)} field dictionary rows, {len(manifest['source_files'])} source hashes, {len(manifest['output_files'])} output hashes. Validation report/checksum list excluded from manifest to avoid recursive self-hashing.")
    print(json.dumps({"marker_audit_rows": len(rows), "field_dictionary_rows": len(fields), "source_files": len(manifest["source_files"]), "output_files": len(manifest["output_files"])}))


if __name__ == "__main__":
    main()
