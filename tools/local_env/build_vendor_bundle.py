"""Stage selected upstream files under versioned static/vendor directories."""
from datetime import datetime
import hashlib
import json
from pathlib import Path, PurePosixPath
import tarfile

import environment as env

CACHE = env.ENV_DIR / "downloads" / "vendor"
OUT = env.WORKSPACE / "ncRNAdatabase" / "static" / "vendor"
PLANS = {
    "jquery": ["dist/jquery.min.js", "dist/jquery.min.map", "external/sizzle/LICENSE.txt"],
    "bootstrap": ["dist/css/bootstrap.min.css", "dist/css/bootstrap.min.css.map", "dist/js/bootstrap.min.js", "dist/js/bootstrap.min.js.map", "dist/js/bootstrap.bundle.min.js", "dist/js/bootstrap.bundle.min.js.map"],
    "popper.js": ["dist/umd/popper.min.js", "dist/umd/popper.min.js.map"],
    "@popperjs/core": ["dist/umd/popper.min.js", "dist/umd/popper.min.js.map"],
    "datatables.net": ["js/jquery.dataTables.min.js"],
    "datatables.net-dt": ["css/jquery.dataTables.min.css", "images/"],
    "chroma-js": ["chroma.min.js"],
    "papaparse": ["papaparse.min.js"],
    "font-awesome": ["css/font-awesome.min.css", "fonts/"],
    "plotly.js-dist-min": ["plotly.min.js"],
    "echarts": ["dist/echarts.min.js", "dist/extension/dataTool.min.js", "licenses/"],
    "bootstrap-autocomplete": ["dist/latest/"],
    "lineicons": ["web-font-files/"],
}
EXTRAS = {
    "popper.js": [("popper-1.15.0-LICENSE.md", "LICENSE.md", "https://raw.githubusercontent.com/FezVrasta/popper.js/v1.15.0/LICENSE.md")],
    "font-awesome": [
        ("font-awesome-v4-license.html", "licenses/upstream-license-page.html", "https://fontawesome.com/v4/license/"),
        ("OFL-1.1.txt", "licenses/OFL-1.1.txt", "https://raw.githubusercontent.com/spdx/license-list-data/main/text/OFL-1.1.txt"),
        ("MIT.txt", "licenses/MIT.txt", "https://raw.githubusercontent.com/spdx/license-list-data/main/text/MIT.txt"),
    ],
}


def write_asset(path, content):
    target = OUT / path
    if not target.resolve().is_relative_to(OUT.resolve()):
        raise ValueError("Vendor path escapes its root.")
    if target.exists() and target.read_bytes() != content:
        raise RuntimeError(f"Refusing to overwrite different staged content: {path}")
    target.parent.mkdir(parents=True, exist_ok=True)
    if not target.exists():
        target.write_bytes(content)
    return {"path": path.as_posix(), "bytes": len(content), "sha256": hashlib.sha256(content).hexdigest()}


def main():
    metadata = json.loads((CACHE / "verified-packages.json").read_text(encoding="utf-8"))
    manifest = {"schema_version": 1, "created_at": datetime.now().astimezone().isoformat(), "stage": "prepared_only_no_template_switch", "packages": [], "files": []}
    env.audit("Building versioned static/vendor resource bundle from verified upstream archives; website references and old assets stay unchanged.")
    for item in metadata:
        name, version = item["name"], item["version"]
        tag = name.replace("/", "-") + "-" + version
        archive = CACHE / (tag + ".tgz")
        assert hashlib.sha256(archive.read_bytes()).hexdigest() == item["archive_sha256"]
        slug = "popper-core" if name == "@popperjs/core" else name
        base = Path(slug) / version
        files = []
        with tarfile.open(archive, "r:gz") as bundle:
            members = {m.name.removeprefix("package/"): m for m in bundle.getmembers() if m.isfile() and m.name.startswith("package/")}
            chosen = {"package.json"}
            for pattern in PLANS[name]:
                matches = [p for p in members if p.startswith(pattern)] if pattern.endswith("/") else [pattern] if pattern in members else []
                if not matches:
                    raise RuntimeError(f"Expected asset absent: {tag}/{pattern}")
                chosen.update(matches)
            chosen.update(p for p in members if "/" not in p and (p.lower().startswith("license") or p.lower().startswith("notice")))
            if name == "font-awesome":
                chosen.add("README.md")
            for source in sorted(chosen):
                relative = PurePosixPath(source)
                if relative.is_absolute() or ".." in relative.parts:
                    raise ValueError(source)
                destination = source.removeprefix("web-font-files/") if name == "lineicons" else source
                entry = write_asset(base / destination, bundle.extractfile(members[source]).read())
                entry.update({"package": name, "version": version, "archive_member": "package/" + source})
                manifest["files"].append(entry)
                files.append(entry["path"])
        for cached_name, destination, url in EXTRAS.get(name, []):
            entry = write_asset(base / destination, (CACHE / cached_name).read_bytes())
            entry.update({"package": name, "version": version, "source_url": url})
            manifest["files"].append(entry)
            files.append(entry["path"])
        if name == "font-awesome":
            notice = (
                "Font Awesome 4.7.0 by Dave Gandy\n"
                "Upstream license information: https://fontawesome.com/v4/license/\n"
                "Font copyright, retained from the upstream SVG metadata: Copyright Dave Gandy 2016. All rights reserved.\n"
                "Fonts: SIL Open Font License 1.1. CSS: MIT. Upstream README documentation: CC BY 3.0.\n"
                "Original CSS headers, font metadata and attributed upstream README are preserved.\n"
                "licenses/OFL-1.1.txt and licenses/MIT.txt are unmodified standard license texts from SPDX;\n"
                "the MIT text contains template placeholders and is supplemented by the upstream notices above.\n"
                "licenses/upstream-license-page.html preserves the publisher's license-scope statement.\n"
            )
            entry = write_asset(base / "LICENSE-NOTICE.txt", notice.encode("utf-8"))
            entry.update({"package": name, "version": version, "source_note": "Attribution and license-scope notice assembled from upstream CSS/SVG/README and publisher license page; not an upstream source file."})
            manifest["files"].append(entry)
            files.append(entry["path"])
        package = {key: value for key, value in item.items() if key != "files"}
        package["directory"] = base.as_posix()
        package["files"] = files
        manifest["packages"].append(package)
        env.audit(f"Staged {name}@{version}: {len(files)} files in static/vendor/{base.as_posix()}, license declaration={item['license_declared']}.")
    (OUT / "manifest.json").write_text(json.dumps(manifest, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps({"packages": len(manifest["packages"]), "files": len(manifest["files"]), "bytes": sum(x["bytes"] for x in manifest["files"])}, indent=2))
    env.audit("Vendor bundle manifest saved at ncRNAdatabase/static/vendor/manifest.json; every selected file records SHA-256 and upstream provenance.")


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        env.audit(f"Vendor staging stopped ({type(exc).__name__}); existing site remains unchanged.")
        raise
