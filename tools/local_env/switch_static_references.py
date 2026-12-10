"""Apply the scoped step-3 reference changes against the saved template baseline."""
import difflib
import hashlib
import json
from pathlib import Path
import re

import environment as env

TEMPLATES = env.WORKSPACE / "ncRNAdatabase" / "templates"
NAMES = ["homepage", "allcells", "cells1person", "catalog", "enrichment", "about"]
STATIC = re.compile(r"{%\s*static\s+(['\"])(.*?)\1\s*%}")
TAGS = re.compile(r'<script\b[^>]*\bsrc="[^"]+"[^>]*>\s*</script>|<link\b[^>]*>', re.I)


def source_name(value):
    match = STATIC.search(value)
    return match[2].lstrip("/") if match else value


def rewrite(name, original, replacements):
    start = original.index("<head>") + len("<head>")
    end = original.index("</head>")
    head = original[start:end]
    # Remove only obsolete commented-out asset tags, not page/body comments.
    head = re.sub(r"<!--.*?-->", lambda m: "" if re.search(r"<(?:script|link)\b", m[0], re.I) else m[0], head, flags=re.S)
    boot = "5.2.0" if name == "homepage" else "4.3.1"
    seen = {"bootstrap-css": False, "bootstrap-js": False}
    local = {
        "js/echarts.min.js": "vendor/echarts/5.5.0/dist/echarts.min.js",
        "js/dataTool.min.js": "vendor/echarts/5.5.0/dist/extension/dataTool.min.js",
        "js/plotly-latest.min.js": "vendor/plotly.js-dist-min/1.58.5/plotly.min.js",
        "js/bootstrap-autocomplete.min.js": "vendor/bootstrap-autocomplete/2.3.7/dist/latest/bootstrap-autocomplete.min.js",
        "css/lineicons.css": "vendor/lineicons/1.0.2/lineicons.css",
    }

    def replace_tag(match):
        tag = match[0]
        if re.search(r'rel="(?:preconnect|dns-prefetch)"', tag):
            return ""
        attr = re.search(r'(?:src|href)="([^"]+)"', tag)
        if not attr:
            return tag
        raw = attr[1]
        source = source_name(raw)
        file = source.rsplit("/", 1)[-1]
        target = None
        if file in ("bootstrap.min.js", "bootstrap.bundle.min.js"):
            if seen["bootstrap-js"]:
                return ""
            seen["bootstrap-js"] = True
            target = f"vendor/bootstrap/{boot}/dist/js/bootstrap.bundle.min.js"
        elif file == "bootstrap.min.css":
            if seen["bootstrap-css"]:
                return ""
            seen["bootstrap-css"] = True
            target = f"vendor/bootstrap/{boot}/dist/css/bootstrap.min.css"
        elif file == "popper.min.js":
            return ""  # The selected Bootstrap bundle contains Popper.
        elif raw in replacements:
            target = "vendor/" + replacements[raw]
        elif source in local:
            target = local[source]
        if target:
            return tag[:attr.start(1)] + "{% static '" + target + "' %}" + tag[attr.end(1):]
        return tag

    head = TAGS.sub(replace_tag, head)
    for obsolete in ["    <!-- \u8fd9\u4e2a\u94fe\u63a5\u4f3c\u4e4e\u5f88\u4e0d\u7a33\u5b9a\uff0c\u4f46\u662f\u6211\u4e0d\u6e05\u695a\u4e3a\u4ec0\u4e48\u66ff\u6362\u4e3a\u9759\u6001\u6587\u4ef6\u5931\u8d25\uff1f\uff1f\uff1f -->"]:
        head = head.replace(obsolete, "")
    result = original[:start] + head + original[end:]
    if name == "homepage":
        result = result.replace('data-toggle="collapse"', 'data-bs-toggle="collapse"')
        result = result.replace('data-target="#collapsibleNavbar"', 'data-bs-target="#collapsibleNavbar"')
        result = result.replace("navbar-nav ml-auto", "navbar-nav ms-auto")
        result = result.replace("\u4f7f\u7528 ml-auto \u7c7b", "\u4f7f\u7528 ms-auto \u7c7b")

        def footer_tag(match):
            tag = match[0]
            attr = re.search(r'src="([^"]+)"', tag)
            if not attr:
                return tag
            source = source_name(attr[1])
            if source in ("js/bootstrap.min.js", "js/jquery-3.6.4.min.js", "plugins/echarts.min.js"):
                return ""
            if source == "js/main.js":
                return tag[:attr.start(1)] + "{% static 'js/homepage.js' %}" + tag[attr.end(1):]
            return tag

        result = TAGS.sub(footer_tag, result)
    if name == "enrichment":
        for filename in ("DC_up.pptx", "DC_down.pptx", "MONO_down.pptx"):
            old = "'/static/enrich/" + filename + "'"
            new = '"{% static \'enrich/' + filename + '\' %}"'
            assert old in result, filename
            result = result.replace(old, new)
    assert all(seen.values()), name
    return result


def main():
    baseline = json.loads((env.ENV_DIR / "reports/static-step3-baseline.json").read_text(encoding="utf-8"))
    mapping = json.loads((env.ENV_DIR / "reports/vendor-migration-map.json").read_text(encoding="utf-8"))["external_url_candidates"]
    changes = {}
    diffs = []
    pending = []
    # Validate all six originals before changing any of them.
    for name in NAMES:
        path = TEMPLATES / (name + ".html")
        raw = path.read_bytes()
        assert hashlib.sha256(raw).hexdigest() == baseline["sha256"][path.name], f"Changed since snapshot: {path}"
        original = raw.decode("utf-8")
        updated = rewrite(name, original, mapping)
        pending.append((path, updated))
        changes[path.name] = {"before": baseline["sha256"][path.name], "after": hashlib.sha256(updated.encode("utf-8")).hexdigest()}
        diffs.extend(difflib.unified_diff(original.splitlines(True), updated.splitlines(True), fromfile="before/" + path.name, tofile="after/" + path.name))
    for path, updated in pending:
        path.write_bytes(updated.encode("utf-8"))
        env.audit(f"Switched {path.name} to paired local vendor references; Bootstrap {'5.2.0' if path.stem == 'homepage' else '4.3.1'}, one bundle with embedded Popper. Page body/research content preserved except homepage navbar compatibility attributes and download URL generation.")
    (env.ENV_DIR / "reports/static-step3-changes.json").write_text(json.dumps(changes, indent=2), encoding="utf-8")
    (env.ENV_DIR / "reports/static-step3-changes.diff").write_text("".join(diffs), encoding="utf-8")
    print("Updated six active templates. Review diff: local_env/reports/static-step3-changes.diff")


if __name__ == "__main__":
    main()
