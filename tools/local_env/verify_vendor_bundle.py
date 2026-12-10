"""Verify staged vendor files without modifying live template references."""
import hashlib
import json
from pathlib import Path
import re
import subprocess
from urllib.parse import unquote, urlsplit

import audit_static_assets as assets
import environment as env

VENDOR = assets.STATIC / "vendor"


def main():
    manifest = json.loads((VENDOR / "manifest.json").read_text(encoding="utf-8"))
    result = {"file_hashes": [], "javascript_syntax": [], "css_dependencies": [], "source_maps": [], "http": [], "templates_unchanged": [], "existing_assets_unchanged": []}
    env.audit("Vendor verification started: hashes, Node syntax, CSS/font references, source-map paths, local HTTP, and unchanged existing templates/assets.")
    for entry in manifest["files"]:
        path = VENDOR / entry["path"]
        body = path.read_bytes()
        assert len(body) == entry["bytes"] and hashlib.sha256(body).hexdigest() == entry["sha256"], entry["path"]
        result["file_hashes"].append(entry["path"])
        if path.suffix.lower() == ".js":
            check = subprocess.run(["node", "--check", str(path)], capture_output=True, text=True)
            assert check.returncode == 0, f"{entry['path']}: {check.stderr}"
            result["javascript_syntax"].append(entry["path"])
        if path.suffix.lower() in (".css", ".js"):
            text = body.decode("utf-8-sig")
            references = assets.css_urls(text) if path.suffix.lower() == ".css" else []
            for ref in references:
                parts = urlsplit(ref)
                assert not parts.scheme and not parts.netloc and not parts.path.startswith("/"), f"Nonlocal CSS dependency: {entry['path']} -> {ref}"
                target = (path.parent / unquote(parts.path)).resolve()
                assert target.is_relative_to(VENDOR.resolve()) and target.is_file(), f"Missing CSS dependency: {entry['path']} -> {ref}"
                result["css_dependencies"].append({"from": entry["path"], "to": str(target.relative_to(VENDOR))})
            for ref in re.findall(r"[#@]\s*sourceMappingURL=([^\s*]+)", text[-500:]):
                assert (path.parent / ref).is_file(), f"Missing source map: {entry['path']} -> {ref}"
                result["source_maps"].append({"from": entry["path"], "map": ref})
        url = assets.ORIGIN + "/agencrna/static/vendor/" + entry["path"]
        probe = assets.local_probe(url)
        assert probe.get("status") == 200, f"HTTP failure: {url}: {probe}"
        result["http"].append({"path": entry["path"], **probe})
    baseline = json.loads((assets.REPORTS / "static-assets-before.json").read_text(encoding="utf-8"))
    for name, expected in baseline["template_sha256"].items():
        assert hashlib.sha256((assets.PROJECT / "templates" / name).read_bytes()).hexdigest() == expected, name
        result["templates_unchanged"].append(name)
    for item in baseline["assets"].values():
        if "sha256" in item:
            assert hashlib.sha256((assets.PROJECT / item["file"]).read_bytes()).hexdigest() == item["sha256"], item["file"]
            result["existing_assets_unchanged"].append(item["file"])
    result["summary"] = {key: len(value) for key, value in result.items()}
    (assets.REPORTS / "vendor-verification.json").write_text(json.dumps(result, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps(result["summary"], indent=2))
    env.audit("Vendor verification passed: " + json.dumps(result["summary"]) + "; report=local_env/reports/vendor-verification.json. Browser interaction and regional reachability are not tested at this stage.")


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        env.audit(f"Vendor verification failed ({type(exc).__name__}); see command output; templates remain unchanged.")
        raise
