"""Fetch pinned upstream npm archives and verify registry integrity, without npm install."""
import base64
import hashlib
import json
from pathlib import Path
import tarfile
from urllib.parse import quote, urlsplit
from urllib.request import urlopen

import environment as env

CACHE = env.ENV_DIR / "downloads" / "vendor"
PACKAGES = [
    ("jquery", "3.6.0"),
    ("bootstrap", "4.3.1"),
    ("bootstrap", "5.2.0"),
    ("popper.js", "1.15.0"),
    ("@popperjs/core", "2.11.5"),
    ("datatables.net", "1.11.5"),
    ("datatables.net-dt", "1.11.5"),
    ("chroma-js", "2.4.2"),
    ("papaparse", "5.3.0"),
    ("font-awesome", "4.7.0"),
    ("plotly.js-dist-min", "1.58.5"),
    ("echarts", "5.5.0"),
    ("bootstrap-autocomplete", "2.3.7"),
    ("lineicons", "1.0.2"),
]


def fetch(url, target):
    if urlsplit(url).scheme != "https" or urlsplit(url).hostname != "registry.npmjs.org":
        raise ValueError("Only the official npm registry is permitted by this fetcher.")
    if target.exists():
        return target.read_bytes()
    with urlopen(url, timeout=40) as response:
        body = response.read()
    target.write_bytes(body)
    return body


def main():
    CACHE.mkdir(parents=True, exist_ok=True)
    result = []
    env.audit("Fetching pinned vendor archives from registry.npmjs.org; verify name/version and registry digest, never run package install scripts.")
    for name, version in PACKAGES:
        tag = name.replace("/", "-") + "-" + version
        metadata_url = f"https://registry.npmjs.org/{quote(name, safe='')}/{version}"
        meta = json.loads(fetch(metadata_url, CACHE / (tag + ".json")))
        assert meta["name"] == name and meta["version"] == version
        archive_path = CACHE / (tag + ".tgz")
        archive = fetch(meta["dist"]["tarball"], archive_path)
        integrity = meta["dist"].get("integrity")
        if integrity:
            algorithm, expected = integrity.split("-", 1)
            actual = base64.b64encode(hashlib.new(algorithm, archive).digest()).decode()
            assert actual == expected, f"Archive integrity mismatch: {tag}"
        else:
            assert hashlib.sha1(archive).hexdigest() == meta["dist"]["shasum"], tag
        with tarfile.open(archive_path, "r:gz") as bundle:
            files = [m.name for m in bundle.getmembers() if m.isfile()]
        item = {
            "name": name, "version": version, "metadata_url": metadata_url,
            "tarball": meta["dist"]["tarball"], "integrity": integrity,
            "registry_sha1": meta["dist"]["shasum"],
            "archive_sha256": hashlib.sha256(archive).hexdigest(),
            "license_declared": meta.get("license"), "repository": meta.get("repository"),
            "files": files,
        }
        result.append(item)
        env.audit(f"Verified vendor archive {tag}: registry integrity passed, archive SHA-256={item['archive_sha256']}.")
        interesting = [p for p in files if any(s in p.lower() for s in ["license", "notice", "lineicon", "fontawesome-webfont", "jquery.datatables.min", "chroma.min", "papaparse.min", "datatool.min", "autocomplete.min"])]
        print(json.dumps({"package": tag, "license": item["license_declared"], "repository": item["repository"], "file_count": len(files), "selected_names": interesting[:20]}, ensure_ascii=False), flush=True)
    (CACHE / "verified-packages.json").write_text(json.dumps(result, ensure_ascii=False, indent=2), encoding="utf-8")
    env.audit(f"Pinned archive fetch completed: {len(result)} packages; inventories saved to local_env/downloads/vendor/verified-packages.json.")


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        env.audit(f"Vendor fetch stopped ({type(exc).__name__}); no website references were changed.")
        raise
