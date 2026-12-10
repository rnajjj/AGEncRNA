"""Read-only audit of rendered pages and transitive local CSS dependencies."""
from collections import Counter, defaultdict
from datetime import datetime
import hashlib
from html.parser import HTMLParser
import json
from pathlib import Path
import re
from urllib.error import HTTPError
from urllib.parse import unquote, urljoin, urlsplit
from urllib.request import build_opener, ProxyHandler, Request

import environment as env

PROJECT = env.WORKSPACE / "ncRNAdatabase"
STATIC = PROJECT / "static"
REPORTS = env.ENV_DIR / "reports"
ORIGIN = f"http://127.0.0.1:{env.config()['web_port']}"
PAGES = ["homepage", "allcells", "cells1person", "catalog", "enrichment", "about"]
OPENER = build_opener(ProxyHandler({}))


class Assets(HTMLParser):
    def __init__(self):
        super().__init__()
        self.items = []

    def handle_starttag(self, tag, attrs):
        attrs = dict(attrs)
        key = None
        if tag in ("script", "img", "iframe", "source", "video", "audio"):
            key = "src"
        if tag == "link" and set(attrs.get("rel", "").split()) & {"stylesheet", "icon", "preload", "modulepreload"}:
            key = "href"
        if key and attrs.get(key):
            self.items.append({"tag": tag, "url": attrs[key], "line": self.getpos()[0]})


def uncomment(text):
    return re.sub(r"<!--.*?-->|{%\s*comment\s*%}.*?{%\s*endcomment\s*%}", "", text, flags=re.S)


def css_urls(text):
    text = re.sub(r"/\*.*?\*/", "", text, flags=re.S)
    urls = re.findall(r"url\(\s*['\"]?([^)'\"]+)['\"]?\s*\)", text)
    urls += re.findall(r"@import\s+['\"]([^'\"]+)['\"]", text)
    return [u.strip() for u in urls if not u.strip().startswith(("data:", "#"))]


def local_file(url):
    parts = urlsplit(url)
    if parts.netloc != urlsplit(ORIGIN).netloc or not parts.path.startswith("/agencrna/static/"):
        return None
    return STATIC / unquote(parts.path.removeprefix("/agencrna/static/"))


def local_probe(url):
    try:
        with OPENER.open(Request(url, method="HEAD"), timeout=10) as response:
            return {"status": response.status, "content_type": response.headers.get("Content-Type"), "bytes": response.headers.get("Content-Length")}
    except HTTPError as exc:
        return {"status": exc.code}
    except OSError as exc:
        return {"error": type(exc).__name__}


def main():
    env.audit("Static resource audit started: six rendered pages, template references, local CSS imports/fonts, HEAD checks on local URLs only; no remote CDN or regional reachability claims.")
    REPORTS.mkdir(exist_ok=True)
    report = {"time": datetime.now().astimezone().isoformat(), "origin": ORIGIN, "pages": {}, "assets": {}, "template_sha256": {}, "template_inventory": {}}
    users = defaultdict(set)
    reasons = defaultdict(set)
    for name in PAGES:
        page_url = ORIGIN + f"/agencrna/{name}/"
        with OPENER.open(page_url, timeout=10) as response:
            html = response.read().decode("utf-8")
        parser = Assets()
        parser.feed(html)
        clean = uncomment(html)
        # Literal URLs in inline JS include fetch/download paths. Record these
        # separately: they may be used on interaction, not during initial load.
        dynamic = sorted(set(re.findall(r"['\"](/(?:agencrna/)?static/[^'\"<>\s]+)['\"]", clean)))
        report["pages"][name] = {"resources": parser.items, "static_literal_candidates": dynamic}
        for item in parser.items:
            url = urljoin(page_url, item["url"])
            users[url].add(name)
            reasons[url].add("html:" + item["tag"])
        for path in dynamic:
            url = urljoin(page_url, path)
            users[url].add(name)
            reasons[url].add("static-literal")
        for css in re.findall(r"<style\b[^>]*>(.*?)</style>", clean, re.S | re.I):
            for raw in css_urls(css):
                url = urljoin(page_url, raw)
                users[url].add(name)
                reasons[url].add("inline-css")

    queue = list(users)
    seen = set()
    while queue:
        url = queue.pop(0)
        if url in seen:
            continue
        seen.add(url)
        record = {"references": sorted(reasons[url])}
        path = local_file(url)
        remote = urlsplit(url).netloc != urlsplit(ORIGIN).netloc
        record["external"] = remote
        if remote:
            record["http_test"] = "not performed (no regional probes)"
        else:
            record.update(local_probe(url))
        if path is not None:
            record["file"] = str(path.relative_to(PROJECT))
            record["exists"] = path.is_file()
            if path.is_file() and path.suffix.lower() in (".js", ".css"):
                text = path.read_text(encoding="utf-8-sig", errors="replace")
                record["header"] = text[:350]
                record["sha256"] = hashlib.sha256(path.read_bytes()).hexdigest()
                if path.suffix.lower() == ".css":
                    record["css_dependencies"] = []
                    for raw in css_urls(text):
                        child = urljoin(url, raw)
                        record["css_dependencies"].append(child)
                        users[child].update(users[url])
                        reasons[child].add("css:" + record["file"])
                        queue.append(child)
        report["assets"][url] = record
    for url, record in report["assets"].items():
        record["pages"] = sorted(users[url])

    for path in sorted((PROJECT / "templates").glob("*.html")):
        raw = path.read_bytes()
        report["template_sha256"][path.name] = hashlib.sha256(raw).hexdigest()
        parser = Assets()
        parser.feed(uncomment(raw.decode("utf-8-sig")))
        report["template_inventory"][path.name] = {
            "routed_main_page": path.stem in PAGES,
            "external_resource_tags": [x for x in parser.items if x["url"].startswith(("http://", "https://", "//"))],
        }
    external = {u: r for u, r in report["assets"].items() if r["external"]}
    failed = {u: r for u, r in report["assets"].items() if not r["external"] and r.get("status") != 200}
    report["summary"] = {
        "rendered_pages": len(PAGES), "templates": len(report["template_inventory"]),
        "external_unique_urls": len(external),
        "external_hosts": sorted({urlsplit(u).netloc for u in external}),
        "local_unique_urls_checked": len(report["assets"]) - len(external),
        "local_non_200_urls": len(failed),
    }
    out = REPORTS / "static-assets-before.json"
    out.write_text(json.dumps(report, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps(report["summary"], ensure_ascii=False, indent=2))
    print("EXTERNAL")
    for url, record in external.items():
        print(url, ",".join(record["pages"]))
    print("LOCAL_NON_200")
    for url, record in failed.items():
        print(url, record.get("status", record.get("error")))
    env.audit("Static resource inventory saved to local_env/reports/static-assets-before.json; summary=" + json.dumps(report["summary"]) + "; website source files unchanged.")


if __name__ == "__main__":
    main()
