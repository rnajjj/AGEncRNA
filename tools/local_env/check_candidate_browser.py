"""Local desktop/mobile browser checks with every external page request blocked."""
import argparse
import csv
import io
import json
import re
from urllib.parse import urlsplit

from playwright.sync_api import sync_playwright, expect

import environment as env

ORIGIN = "http://127.0.0.1:8000"
LIST = ORIGIN + "/agencrna/aging-ncrna/"
OUT = env.ENV_DIR / "reports/candidate-browser"


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--channel", choices=["chrome", "msedge"], default="chrome")
    channel = parser.parse_args().channel
    out = OUT / channel
    out.mkdir(parents=True, exist_ok=True)
    report = {"origin": ORIGIN, "channel": channel, "external_requests": [], "page_errors": [], "failed_requests": [], "http_errors": [], "checks": []}
    env.audit(f"Candidate browser validation started using installed {channel} headlessly, isolated temporary contexts and blocked external page requests; no regional reachability claim.")
    with sync_playwright() as playwright:
        browser = playwright.chromium.launch(channel=channel, headless=True)
        report["browser_version"] = browser.version
        for mode, viewport in [("desktop", {"width": 1440, "height": 1000}), ("mobile", {"width": 390, "height": 844})]:
            context = browser.new_context(viewport=viewport, accept_downloads=True, device_scale_factor=1)

            def route_request(route):
                url = route.request.url
                parts = urlsplit(url)
                if parts.scheme in ("http", "https") and parts.netloc != "127.0.0.1:8000":
                    report["external_requests"].append(url)
                    route.abort()
                else:
                    route.continue_()

            context.route("**/*", route_request)
            page = context.new_page()
            page.on("pageerror", lambda error: report["page_errors"].append(str(error)))
            page.on("requestfailed", lambda request: report["failed_requests"].append({"url": request.url, "failure": request.failure}))
            page.on("response", lambda response: report["http_errors"].append({"url": response.url, "status": response.status}) if response.status >= 400 else None)
            response = page.goto(LIST, wait_until="networkidle")
            assert response.status == 200
            expect(page.locator("tr[data-candidate-key]")).to_have_count(19)
            assert page.evaluate("document.documentElement.scrollWidth <= window.innerWidth + 1")
            page.screenshot(path=str(out / f"{mode}-list.png"), full_page=True)
            if mode == "mobile":
                page.get_by_role("button", name="Toggle navigation").click()
                expect(page.get_by_role("button", name="Toggle navigation")).to_have_attribute("aria-expanded", "true")
                expect(page.locator("#agingNavigation").get_by_role("link", name="Trend", exact=True)).to_be_visible()
                expect(page.locator("#agingNavigation")).to_have_class(re.compile(r"\bshow\b"))
                page.get_by_role("button", name="Toggle navigation").click()
                expect(page.get_by_role("button", name="Toggle navigation")).to_have_attribute("aria-expanded", "false")
                expect(page.locator("#agingNavigation")).not_to_be_visible()
            page.get_by_label("Gene", exact=True).fill("XIST")
            page.get_by_role("button", name="Apply filters").click()
            page.wait_for_load_state("load")
            expect(page.locator("tr[data-candidate-key]")).to_have_count(2)
            target = page.locator("tr[data-candidate-key]").filter(has_text="CD14 monocyte")
            target.get_by_role("link", name="XIST", exact=True).click()
            page.wait_for_load_state("load")
            expect(page.get_by_role("heading", name="XIST", exact=True)).to_be_visible()
            page.wait_for_function("Array.from(document.querySelectorAll('img.candidate-plot')).length===2 && Array.from(document.querySelectorAll('img.candidate-plot')).every(img=>img.complete && img.naturalWidth>0)")
            assert page.evaluate("document.documentElement.scrollWidth <= window.innerWidth + 1")
            expect(page.locator("#partner-genes tbody tr")).to_have_count(25)
            page.get_by_role("link", name="Next partners", exact=True).click()
            page.wait_for_load_state("load")
            expect(page.locator("#partner-genes tbody tr").first.locator("td").first).to_have_text("26")
            page.get_by_label("mRNA gene", exact=True).fill("NO_SUCH_GENE")
            page.get_by_role("button", name="Search partners", exact=True).click()
            page.wait_for_load_state("load")
            expect(page.get_by_text("No partner genes match this search.", exact=True)).to_be_visible()
            page.get_by_label("mRNA gene", exact=True).fill("")
            page.get_by_role("button", name="Search partners", exact=True).click()
            page.wait_for_load_state("load")
            with page.expect_download() as download_info:
                page.get_by_role("link", name="Download filtered partners CSV", exact=True).click()
                page.wait_for_load_state("load")
            download = download_info.value
            downloaded = out / f"{mode}-partners.csv"
            download.save_as(downloaded)
            data = list(csv.DictReader(io.StringIO(downloaded.read_text(encoding="utf-8-sig"))))
            assert len(data) == 200 and {r["analysis_unit"] for r in data} == {"CD14 monocyte"}
            page.get_by_label("Database", exact=True).select_option("KEGG")
            page.get_by_label("Terms to show", exact=True).select_option("all")
            page.get_by_role("button", name="Filter terms", exact=True).click()
            page.wait_for_load_state("load")
            expect(page.locator("#enrichment tbody tr")).to_have_count(25)
            page.get_by_role("link", name="Next terms", exact=True).click()
            page.wait_for_load_state("load")
            assert "database=KEGG" in page.url and "significance=all" in page.url and "term_page=2" in page.url
            page.get_by_label("Term ID or description", exact=True).fill("NO_SUCH_TERM")
            page.get_by_role("button", name="Filter terms", exact=True).click()
            page.wait_for_load_state("load")
            expect(page.get_by_text("No terms match these filters.", exact=True)).to_be_visible()
            page.get_by_label("Term ID or description", exact=True).fill("")
            page.get_by_label("Database", exact=True).select_option("")
            page.get_by_label("Terms to show", exact=True).select_option("reported")
            page.get_by_role("button", name="Filter terms", exact=True).click()
            page.wait_for_load_state("load")
            with page.expect_download() as download_info:
                page.get_by_role("link", name="Download filtered enrichment CSV", exact=True).click()
                page.wait_for_load_state("load")
            downloaded = out / f"{mode}-enrichment.csv"
            download_info.value.save_as(downloaded)
            data = list(csv.DictReader(io.StringIO(downloaded.read_text(encoding="utf-8-sig"))))
            assert data and all(float(r["p_adjust"]) < .25 for r in data)
            page.evaluate("window.scrollTo(0,0)")
            page.screenshot(path=str(out / f"{mode}-detail.png"), full_page=True)
            page.goto(ORIGIN + "/agencrna/enrichment/", wait_until="networkidle")
            assert page.url == LIST
            report["checks"].append({"mode": mode, "list_rows": 19, "filtered_xist_rows": 2, "images_loaded": 2, "partner_download_rows": 200, "reported_enrichment_download_rows": len(data), "legacy_redirect": True, "horizontal_page_overflow": False})
            context.close()
        browser.close()
    unexpected_failures = [r for r in report["failed_requests"] if not (urlsplit(r["url"]).path.endswith(".csv") and "ERR_ABORTED" in str(r["failure"]))]
    report["unexpected_failed_requests"] = unexpected_failures
    report["status"] = "PASS" if not any([report["external_requests"], report["page_errors"], report["http_errors"], unexpected_failures]) else "FAIL"
    (out / "report.json").write_text(json.dumps(report, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps(report, ensure_ascii=False, indent=2))
    assert report["status"] == "PASS"
    env.audit(f"Candidate browser {channel} checks PASS on desktop1440px/mobile390px; filters/pagination/downloads/images/navbar/legacy redirect verified with no external page requests or unexpected console/network errors. Evidence={out}.")


if __name__ == "__main__":
    main()
