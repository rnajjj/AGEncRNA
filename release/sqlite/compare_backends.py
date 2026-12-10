"""Read-only MySQL/SQLite equivalence and warmed backend benchmarks.

Run with local_env/.venv/Scripts/python.exe. Workers use separate import paths
but the same interpreter, Django version, requests, warmup and repetitions.
"""
import argparse
import csv
from datetime import datetime
import hashlib
import io
import json
import math
import os
from pathlib import Path
import platform
import statistics
import subprocess
import sys
import time
from urllib.error import HTTPError
from urllib.request import Request, ProxyHandler, build_opener

urlopen = build_opener(ProxyHandler({})).open

ROOT = Path(os.environ["AGENCRNA_ROOT"]).resolve()
DEFAULT_RELEASE = ROOT / "releases/agencrna-sqlite-v1.0.0"
DEFAULT_OUTPUT = ROOT / "local_env/reports/sqlite-release/backend-comparison"


def audit(message):
    with (ROOT / "change.log").open("a", encoding="utf-8") as stream:
        stream.write(f"\n[{datetime.now().astimezone().isoformat(timespec='seconds')}] sqlite-comparison: {message}\n")


def canonical(value):
    """Ignore container ordering for keyed data; keep ordered sequences elsewhere."""
    return json.dumps(value, sort_keys=True, ensure_ascii=False, separators=(",", ":"), default=str)


def keyed(rows, fields):
    result = {}
    for row in rows:
        key = canonical([row[field] for field in fields])
        if key in result:
            raise AssertionError(f"Duplicate business key: {key}")
        result[key] = row
    return result


def differences(left, right, path="", limit=30):
    found = []

    def visit(a, b, current):
        if len(found) >= limit:
            return
        if isinstance(a, (int, float)) and not isinstance(a, bool) and isinstance(b, (int, float)) and not isinstance(b, bool):
            if not math.isclose(a, b, rel_tol=1e-12, abs_tol=0):
                found.append({"path": current, "mysql": a, "sqlite": b})
        elif isinstance(a, dict) and isinstance(b, dict):
            for key in sorted(a.keys() | b.keys()):
                if key not in a or key not in b:
                    found.append({"path": current + "/" + key, "missing_from": "mysql" if key not in a else "sqlite"})
                else:
                    visit(a[key], b[key], current + "/" + key)
                if len(found) >= limit:
                    return
        elif isinstance(a, list) and isinstance(b, list):
            if len(a) != len(b):
                found.append({"path": current, "mysql_length": len(a), "sqlite_length": len(b)})
            for index, (av, bv) in enumerate(zip(a, b)):
                visit(av, bv, current + f"/{index}")
        elif a != b:
            found.append({"path": current, "mysql": a, "sqlite": b})
    visit(left, right, path)
    return found


def csv_rows(response):
    assert response.status_code == 200, response.status_code
    rows = list(csv.DictReader(io.StringIO(response.content.decode("utf-8-sig"))))
    numeric = {"spearman_r", "rank", "p_value", "p_adjust", "q_value", "gene_count", "rich_factor", "fold_enrichment", "z_score", "significant_fdr025"}
    for row in rows:
        for key in row.keys() & numeric:
            row[key] = float(row[key]) if row[key] != "" else None
    return rows


def worker(args):
    sys.dont_write_bytecode = True
    if args.worker == "mysql":
        sys.path[:0] = [str(ROOT / "local_env"), str(ROOT / "ncRNAdatabase")]
        os.environ["DJANGO_SETTINGS_MODULE"] = "local_settings"
    else:
        sys.path[:0] = [str(args.release / "app"), str(args.release)]
        os.environ["DJANGO_SETTINGS_MODULE"] = "config.settings"
    import django
    django.setup()
    from django.conf import settings
    configured_debug = settings.DEBUG
    settings.DEBUG = False  # Match query-logging overhead without editing either config.
    from django.db import connection
    from django.db.models import Q
    from django.test import RequestFactory
    from unittest.mock import patch
    from app02.atlas_summary import atlas_context, catalog_context
    from app02 import candidate_views, views
    from app02.models import AgingNcRNACandidate, ClusterMarker, SingleCellData

    connection.ensure_connection()
    with connection.cursor() as cursor:
        if connection.vendor == "mysql":
            cursor.execute("SET SESSION TRANSACTION READ ONLY")
            cursor.execute("SELECT VERSION()")
        else:
            cursor.execute("PRAGMA query_only=ON")
            cursor.execute("SELECT sqlite_version()")
        database_version = cursor.fetchone()[0]
    assert django.get_version() == "5.1.7", "Controlled comparison requires Django 5.1.7"
    rf = RequestFactory()

    def capture(view, path, params=None, *view_args):
        with patch.object(candidate_views, "render", side_effect=lambda request, template, context: context):
            return view(rf.get(path, params or {}), *view_args)

    candidate_fields = [field.name for field in AgingNcRNACandidate._meta.fields if field.name != "id"]
    marker_fields = ["gene", "cluster", "avg_log2FC", "p_val", "p_val_adj", "pct1", "pct2"]
    snapshot = {"atlas": atlas_context(), "donor_60": atlas_context("60")}
    catalog = catalog_context()
    snapshot["catalog"] = {project["source"]: dict(
        project, donors=keyed(project["donors"], ["person_id"])
    ) for project in catalog["projects"]}
    snapshot["candidates"] = keyed(candidate_views.public_candidates().values(*candidate_fields), ["candidate_key"])
    assert len(snapshot["candidates"]) == 19
    assert snapshot["donor_60"]["atlas"]["cell_count"] == 18364
    ordered = {}
    filters = [{}, {"q": "XIST"}, {"q": "xist"}, {"unit": "CD14 monocyte"}, {"direction": "down"}]
    for params in filters:
        for sort in ("fdr", "gene", "unit", "effect"):
            params = dict(params, sort=sort)
            result = capture(candidate_views.candidate_list, "/agencrna/aging-ncrna/", params)
            name = "candidate_list:" + canonical(params)
            keys = [row.candidate_key for row in result["candidates"]]
            snapshot[name] = sorted(keys)
            ordered[name] = keys

    target = candidate_views.public_candidates().get(gene="XIST", analysis_unit="CD14 monocyte")
    partner_filters = [{}, {"partner_q": "RPL"}, {"partner_q": "rpl"}, {"partner_q": "NO_SUCH_GENE"}]
    term_filters = [{}, {"database": "KEGG", "significance": "all"}, {"database": "GO_BP", "term_q": "immune", "significance": "all"}, {"term_q": "NO_SUCH_TERM"}]
    # Every candidate's full scoped partner CSV plus reported terms is compared.
    for candidate in candidate_views.public_candidates():
        for kind, view, key in [("partners", candidate_views.partners_csv, ["mrna_gene"]), ("terms", candidate_views.terms_csv, ["database", "term_id"])]:
            data = csv_rows(view(rf.get("/"), candidate.candidate_key))
            assert all(row["gene"] == candidate.gene and row["analysis_unit"] == candidate.analysis_unit for row in data), "CSV scope leak"
            if kind == "partners":
                assert len(data) == 200
            snapshot[f"csv:{candidate.candidate_key}:{kind}"] = keyed(data, key)
    for kind, view, cases, keys in [
        ("partners", candidate_views.partners_csv, partner_filters, ["mrna_gene"]),
        ("terms", candidate_views.terms_csv, term_filters, ["database", "term_id"]),
    ]:
        for params in cases:
            rows = csv_rows(view(rf.get("/", params), target.candidate_key))
            name = f"filtered_csv:{kind}:" + canonical(params)
            snapshot[name] = keyed(rows, keys)
            ordered[name] = [[row[k] for k in keys] for row in rows]
    for page in (1, 2, 3):
        params = {"partner_page": page, "term_page": page, "database": "KEGG", "significance": "all"}
        context = capture(candidate_views.candidate_detail, "/", params, target.candidate_key)
        ordered[f"detail_page:{page}"] = {
            "partners": [(row.rank, row.mrna_gene) for row in context["partners"]],
            "terms": [(row.database, row.term_id) for row in context["terms"]],
            "partner_count": context["partners"].paginator.count,
            "term_count": context["terms"].paginator.count,
        }

    for search in ("CD14 monocyte", "cd14 MONOCYTE", "XIST", "HLA", ""):
        query = ClusterMarker.objects.all()
        if search:
            query = query.filter(Q(gene__icontains=search) | Q(cluster__icontains=search))
        snapshot["marker_search:" + search] = keyed(query.values(*marker_fields), ["cluster", "gene"])
        for column, direction in ((0, "asc"), (1, "asc"), (2, "desc"), (4, "asc")):
            for start in (0, 25):
                params = {"search[value]": search, "start": start, "length": 25,
                          "order[0][column]": column, "order[0][dir]": direction}
                response = views.get_markers(rf.post("/agencrna/api/markers/", params))
                assert response.status_code == 200
                ordered["marker_page:" + canonical(params)] = json.loads(response.content)
    donor_response = views.get_person_dataset(rf.get("/agencrna/api/person-dataset/", {"person_id": "60", "sample": "1"}))
    donor_rows = [json.loads(chunk) for chunk in donor_response.streaming_content]
    snapshot["donor_60_api"] = keyed(donor_rows, ["cell_id"])
    assert len(donor_rows) == 18364
    expression = views.get_gene_expression(rf.post("/agencrna/api/expression/", data='{"geneName":"XIST","cells":[]}', content_type="application/json"))
    snapshot["expression"] = {"status": expression.status_code, "body": json.loads(expression.content)}
    assert expression.status_code == 503
    snapshot["legacy_redirects"] = {}
    for name, view in [("cells1person", views.cells1person), ("enrichment", views.enrichment)]:
        response = view(rf.get("/agencrna/" + name + "/"))
        snapshot["legacy_redirects"][name] = {"status": response.status_code, "location": response["Location"]}

    def candidate_query():
        list(candidate_views.public_candidates().order_by("fdr_ncrna_subset", "gene", "analysis_unit").values(*candidate_fields))

    def marker_query():
        q = ClusterMarker.objects.filter(Q(gene__icontains="CD14 monocyte") | Q(cluster__icontains="CD14 monocyte"))
        q.count()
        list(q.order_by("-avg_log2FC", "pk").values(*marker_fields)[:25])

    operations = {"atlas_context": atlas_context, "catalog_context": catalog_context,
                  "donor_60_context": lambda: atlas_context("60"),
                  "candidate_query": candidate_query, "marker_search_page": marker_query}
    timings = {}
    for name, operation in operations.items():
        operation()  # Exactly one explicit warmup, excluded from measured samples.
        samples = []
        for _ in range(args.repeats):
            start = time.perf_counter()
            operation()
            samples.append((time.perf_counter() - start) * 1000)
        timings[name] = {"warmups": 1, "repeats": args.repeats, "raw_ms": samples, "median_ms": statistics.median(samples)}
    report = {"backend": args.worker, "python": sys.version, "executable": sys.executable,
              "django": django.get_version(), "database_vendor": connection.vendor,
              "database_version": database_version, "settings": os.environ["DJANGO_SETTINGS_MODULE"],
              "configured_debug": configured_debug, "benchmark_debug": settings.DEBUG,
              "app_module": str(Path(views.__file__).resolve()), "timings": timings,
              "snapshot": snapshot, "ordered_results": ordered}
    args.output.mkdir(parents=True, exist_ok=True)
    (args.output / f"{args.worker}.json").write_text(json.dumps(report, ensure_ascii=False, indent=2), encoding="utf-8")
    connection.close()
    print(json.dumps({"backend": args.worker, "timings": timings, "snapshot_sections": len(snapshot)}), flush=True)


def http_benchmark(origin, repeats):
    """Separate end-to-end evidence, including server/framework/serialization cost."""
    result = {}
    for name, path, data in [
        ("homepage", "/agencrna/homepage/", None),
        ("catalog", "/agencrna/catalog/", None),
        ("donor_60", "/agencrna/person/60/", None),
        ("candidates", "/agencrna/aging-ncrna/", None),
        ("markers", "/agencrna/api/markers/", b"search%5Bvalue%5D=CD14+monocyte&start=0&length=25"),
    ]:
        samples, statuses = [], []
        for index in range(repeats + 1):
            start = time.perf_counter()
            try:
                response = urlopen(Request(origin.rstrip("/") + path, data=data), timeout=120)
            except HTTPError as exc:
                response = exc
            with response:
                response.read()
                status = response.status
            if index:
                samples.append((time.perf_counter() - start) * 1000)
                statuses.append(status)
        result[name] = {"warmups": 1, "raw_ms": samples, "median_ms": statistics.median(samples), "statuses": statuses}
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--release", type=Path, default=DEFAULT_RELEASE)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    parser.add_argument("--repeats", type=int, default=5)
    parser.add_argument("--worker", choices=["mysql", "sqlite"], help=argparse.SUPPRESS)
    parser.add_argument("--http", action="store_true", help="Also record separate live HTTP timings")
    parser.add_argument("--mysql-origin", default="http://127.0.0.1:8000")
    parser.add_argument("--sqlite-origin", default="http://127.0.0.1:8001")
    args = parser.parse_args()
    args.release, args.output = args.release.resolve(), args.output.resolve()
    if args.repeats < 5:
        parser.error("Use at least five measured repetitions")
    if args.worker:
        return worker(args)
    audit(f"Read-only backend comparison started; release={args.release}; same interpreter={sys.executable}.")
    args.output.mkdir(parents=True, exist_ok=True)
    for backend in ("mysql", "sqlite"):
        command = [sys.executable, "-X", "utf8", str(Path(__file__).resolve()), "--worker", backend,
                   "--release", str(args.release), "--output", str(args.output), "--repeats", str(args.repeats)]
        environment = dict(os.environ)
        environment.pop("PYTHONPATH", None)
        completed = subprocess.run(command, env=environment, text=True, encoding="utf-8", capture_output=True)
        (args.output / f"{backend}-worker.log").write_text(completed.stdout + completed.stderr, encoding="utf-8")
        if completed.returncode:
            raise RuntimeError(f"{backend} worker failed; inspect {args.output / (backend + '-worker.log')}")
    mysql = json.loads((args.output / "mysql.json").read_text(encoding="utf-8"))
    sqlite = json.loads((args.output / "sqlite.json").read_text(encoding="utf-8"))
    value_differences = differences(mysql["snapshot"], sqlite["snapshot"])
    ordering_differences = differences(mysql["ordered_results"], sqlite["ordered_results"])
    report = {"status": "PASS" if not value_differences and not ordering_differences else "FAIL",
              "business_value_differences": value_differences,
              "user_visible_ordering_paging_differences": ordering_differences,
              "timings": {name: {backend: item["timings"][name] for backend, item in [("mysql", mysql), ("sqlite", sqlite)]} for name in mysql["timings"]},
              "environment": {"platform": platform.platform(), "same_python": mysql["executable"] == sqlite["executable"], "django": mysql["django"]},
              "limitations": ["One explicit warmup and at least five repetitions per operation; OS/database caches remain warm.",
                              "Both backend workers set DEBUG=False in memory to match query-logging overhead; configs remain unchanged.",
                              "Backend workers run sequentially on the same machine; background load may affect timings.",
                              "Randomly sampled cohorts are not compared byte-for-byte.",
                              "HTTP includes dev-server versus Waitress overhead and is not a backend speed measurement."]}
    if args.http:
        report["http_timings_separate"] = {"mysql_devserver": http_benchmark(args.mysql_origin, args.repeats), "sqlite_waitress": http_benchmark(args.sqlite_origin, args.repeats)}
        if any(status != 200 for backend in report["http_timings_separate"].values() for operation in backend.values() for status in operation["statuses"]):
            report["status"] = "FAIL"
    (args.output / "comparison.json").write_text(json.dumps(report, ensure_ascii=False, indent=2), encoding="utf-8")
    lines = ["# MySQL / SQLite comparison", "", "Status: " + report["status"], "", "| Warm backend operation | MySQL median ms | SQLite median ms |", "|---|---:|---:|"]
    for name, timing in report["timings"].items():
        lines.append(f"| {name} | {timing['mysql']['median_ms']:.2f} | {timing['sqlite']['median_ms']:.2f} |")
    lines += ["", f"Business differences: {len(value_differences)}; user-visible order/paging differences: {len(ordering_differences)} (up to 30 examples each).", "", *report["limitations"]]
    (args.output / "comparison.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    audit(f"Backend comparison {report['status']}; evidence={args.output}.")
    print(json.dumps({key: value for key, value in report.items() if key != "timings"}, ensure_ascii=False, indent=2))
    return 0 if report["status"] == "PASS" else 1


if __name__ == "__main__":
    raise SystemExit(main())
