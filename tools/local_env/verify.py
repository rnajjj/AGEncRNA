"""Check database identity, SQL round-trip, migrations, and local HTTP serving."""
import json
import subprocess
import urllib.request

import environment as env


def main():
    env.audit("Verification started: pip dependencies, Django checks, migration state, SQL round-trip, business table counts, local HTTP and static resources.")
    subprocess.run([str(env.PYTHON), "-m", "pip", "check"], check=True)
    env.manage("check", "--database", "default")
    env.manage("migrate", "--check")
    env.manage("makemigrations", "--check", "--dry-run")
    report = {"mysql": env.database_info()}
    connection = env.connect()
    try:
        with connection.cursor() as cursor:
            cursor.execute("CREATE TEMPORARY TABLE environment_probe (id INT PRIMARY KEY, label VARCHAR(32)) CHARACTER SET utf8mb4")
            cursor.execute("INSERT INTO environment_probe VALUES (%s, %s)", (1, "\u73af\u5883\u9a8c\u8bc1"))
            cursor.execute("SELECT label FROM environment_probe WHERE id=1")
            assert cursor.fetchone()[0] == "\u73af\u5883\u9a8c\u8bc1"
            cursor.execute("DROP TEMPORARY TABLE environment_probe")
            report["utf8mb4_roundtrip"] = "passed (temporary table removed)"
            cursor.execute("SELECT COUNT(*) FROM django_migrations")
            report["applied_migrations"] = cursor.fetchone()[0]
            report["business_table_rows"] = {}
            for table in ["single_cell_data", "processed_cluster_markers", "gene", "cellid", "expression",
                          "aging_ncrna_candidate", "ncrna_partner_gene", "ncrna_enrichment_term"]:
                cursor.execute(f"SELECT COUNT(*) FROM `{table}`")
                report["business_table_rows"][table] = cursor.fetchone()[0]
    finally:
        connection.close()
    cfg = env.config()
    origin = f"http://127.0.0.1:{cfg['web_port']}"
    opener = urllib.request.build_opener(urllib.request.ProxyHandler({}))
    report["http"] = {}
    paths = [
        "/agencrna/homepage/", "/agencrna/allcells/", "/agencrna/cells1person/",
        "/agencrna/catalog/", "/agencrna/enrichment/", "/agencrna/about/",
        "/agencrna/aging-ncrna/", "/agencrna/api/full-dataset/?sample=0.01", "/agencrna/api/markers/",
        "/agencrna/static/vendor/echarts/5.5.0/dist/echarts.min.js",
        "/agencrna/static/vendor/jquery/3.6.0/dist/jquery.min.js",
    ]
    for path in paths:
        request = urllib.request.Request(origin + path)
        if path == "/agencrna/api/markers/":
            request = urllib.request.Request(origin + path, data=b"draw=1&start=0&length=10", method="POST")
        with opener.open(request, timeout=15) as response:
            body = response.read()
            assert response.status == 200, path
            if path == "/agencrna/api/markers/":
                payload = json.loads(body)
                assert payload["recordsTotal"] == report["business_table_rows"]["processed_cluster_markers"]
            report["http"][path] = {"method": request.get_method(), "status": response.status, "bytes": len(body)}
    (env.LOGS / "verification.json").write_text(json.dumps(report, indent=2), encoding="utf-8")
    env.audit("Verification passed; report=local_env/logs/verification.json; migrations=" + str(report["applied_migrations"]) + "; business row counts=" + json.dumps(report["business_table_rows"]) + "; HTTP checks=" + str(len(paths)))
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        env.audit(f"Verification failed ({type(exc).__name__}); see command output. No research data were imported.")
        raise
