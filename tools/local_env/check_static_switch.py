"""Check actual served resource dependencies and preserve visible page content."""
import argparse
from collections import Counter
from html.parser import HTMLParser
import json
from pathlib import Path
import re
from urllib.parse import urljoin, urlsplit

import audit_static_assets as audit
import environment as env


class Page(audit.Assets):
    def __init__(self):
        super().__init__()
        self.ignore = 0
        self.visible = []
        self.toggles = []

    def handle_starttag(self, tag, attrs):
        super().handle_starttag(tag, attrs)
        if tag in ("script", "style"):
            self.ignore += 1
        attrs = dict(attrs)
        if "data-toggle" in attrs or "data-bs-toggle" in attrs:
            self.toggles.append(attrs)

    def handle_endtag(self, tag):
        if tag in ("script", "style"):
            self.ignore -= 1

    def handle_data(self, text):
        if not self.ignore:
            self.visible.append(text)


def library(url):
    name = urlsplit(url).path.rsplit("/", 1)[-1]
    if re.fullmatch(r"jquery(?:-\d[\w.]*)?(?:\.min)?\.js", name):
        return "jquery"
    if re.fullmatch(r"bootstrap(?:\.bundle)?(?:\.min)?\.js", name):
        return "bootstrap-js"
    if re.fullmatch(r"bootstrap(?:\.min)?\.css", name):
        return "bootstrap-css"
    if name == "echarts.min.js":
        return "echarts"
    return None


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--phase", choices=["before", "after"], required=True)
    phase = parser.parse_args().phase
    baseline = json.loads((env.ENV_DIR / "reports/static-step3-baseline.json").read_text(encoding="utf-8"))
    backup = env.WORKSPACE / baseline["backup"]
    report = {"phase": phase, "pages": {}, "resources": {}, "errors": []}
    users = {}
    env.audit(f"Static switch checks started ({phase}): actual rendered HTML, library duplication/API attributes, recursive CSS dependencies and unchanged visible content.")
    for name in audit.PAGES:
        page_url = audit.ORIGIN + f"/agencrna/{name}/"
        with audit.OPENER.open(page_url, timeout=15) as response:
            html = response.read().decode("utf-8")
        page = Page()
        page.feed(html)
        old = Page()
        old.feed((backup / "rendered" / (name + ".html")).read_text(encoding="utf-8"))
        same_text = " ".join("".join(page.visible).split()) == " ".join("".join(old.visible).split())
        if not same_text:
            report["errors"].append(f"{name}: visible content differs from baseline")
        urls = [urljoin(page_url, item["url"]) for item in page.items]
        counts = Counter(library(u) for u in urls if library(u))
        for kind in ["jquery", "bootstrap-js", "bootstrap-css"]:
            if counts[kind] != 1:
                report["errors"].append(f"{name}: {kind} loaded {counts[kind]} times")
        if counts["echarts"] > 1:
            report["errors"].append(f"{name}: multiple ECharts versions load")
        for item in page.items:
            url = urljoin(page_url, item["url"])
            users.setdefault(url, []).append(name)
            local = audit.local_file(url)
            if library(url) == "bootstrap-js" and local and local.is_file():
                source = local.read_text(encoding="utf-8-sig")[:300]
                match = re.search(r"Bootstrap v(\d)", source)
                if match:
                    wrong = "data-toggle" if match[1] == "5" else "data-bs-toggle"
                    if any(wrong in attrs for attrs in page.toggles):
                        report["errors"].append(f"{name}: Bootstrap {match[1]} has incompatible {wrong} attributes")
        for raw in re.findall(r"['\"](/(?:agencrna/)?static/[^'\"<>\s]+)['\"]", audit.uncomment(html)):
            users.setdefault(urljoin(page_url, raw), []).append(name)
        report["pages"][name] = {"libraries": dict(counts), "visible_content_unchanged": same_text}
    queue = list(users)
    seen = set()
    while queue:
        url = queue.pop(0)
        if url in seen:
            continue
        seen.add(url)
        if urlsplit(url).netloc != urlsplit(audit.ORIGIN).netloc:
            report["errors"].append("External resource dependency: " + url)
            report["resources"][url] = {"external": True}
            continue
        probe = audit.local_probe(url)
        report["resources"][url] = probe
        if probe.get("status") != 200:
            report["errors"].append(f"Resource HTTP {probe.get('status')}: {url}")
        path = audit.local_file(url)
        if path and path.is_file() and path.suffix == ".css":
            for child in audit.css_urls(path.read_text(encoding="utf-8-sig")):
                queue.append(urljoin(url, child))
    out = env.ENV_DIR / "reports" / f"static-switch-{phase}.json"
    out.write_text(json.dumps(report, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps({"pages": len(report["pages"]), "resources": len(report["resources"]), "errors": report["errors"]}, ensure_ascii=False, indent=2))
    env.audit(f"Static switch checks ({phase}): {len(report['errors'])} failures; report={out.relative_to(env.WORKSPACE)}.")
    raise SystemExit(1 if report["errors"] else 0)


if __name__ == "__main__":
    main()
