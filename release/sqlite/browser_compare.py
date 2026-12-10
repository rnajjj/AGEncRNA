"""Run existing browser regressions against an independent, configurable origin.

Original check scripts are read and adapted in memory; they are never edited.
Each suite/channel runs in a separate process and retains screenshots and reports.
"""
import argparse
from datetime import datetime
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import traceback
import uuid
from urllib.parse import urlsplit

ROOT = Path(os.environ["AGENCRNA_ROOT"]).resolve()
DEFAULT_OUTPUT = ROOT / "local_env/reports/sqlite-release/browser"


def audit(message):
    with (ROOT / "change.log").open("a", encoding="utf-8") as stream:
        stream.write(f"\n[{datetime.now().astimezone().isoformat(timespec='seconds')}] sqlite-browser: {message}\n")


def managed_profile_blocker(channel):
    """A mandatory UserDataDir overrides Playwright's isolated temporary profile."""
    if sys.platform != "win32" or channel != "chrome":
        return None
    import winreg
    policy_path = r"Software\Policies\Google\Chrome"
    for hive, label in [(winreg.HKEY_LOCAL_MACHINE, "HKLM"), (winreg.HKEY_CURRENT_USER, "HKCU")]:
        try:
            with winreg.OpenKey(hive, policy_path, 0, winreg.KEY_READ) as key:
                value, _ = winreg.QueryValueEx(key, "UserDataDir")
        except FileNotFoundError:
            continue
        if value:
            return {
                "code": "managed_chrome_profile_not_isolatable",
                "policy": label + "\\" + policy_path + "\\UserDataDir",
                "value": value,
                "reason": "Mandatory Chrome UserDataDir overrides temporary --user-data-dir. An isolated test cannot run without using the managed browser profile; browser policy and personal profiles are left unchanged.",
                "reference": "https://raw.githubusercontent.com/chromium/chromium/main/components/policy/resources/templates/policy_definitions/Miscellaneous/UserDataDir.yaml",
            }
    return None


def adapted_source(suite, origin, output, expression=False):
    name = "check_candidate_browser.py" if suite == "candidate" else "check_atlas_browser.py"
    source_path = ROOT / "local_env" / name
    original = source_path.read_text(encoding="utf-8")
    source = original.replace("http://127.0.0.1:8000", origin)
    source = source.replace("127.0.0.1:8000", urlsplit(origin).netloc)
    expression = "__import__('pathlib').Path(" + repr(str(output / suite)) + ")"
    if suite == "candidate":
        needle = 'OUT = env.ENV_DIR / "reports/candidate-browser"'
        assert source.count(needle) == 1, "Candidate browser output declaration changed; review adapter"
        source = source.replace(needle, "OUT = " + expression)
        source = source.replace("headless=True)", "headless=True, args=['--no-proxy-server'])")
        source = source.replace("report['page_errors'].append(str(error))", "report['page_errors'].append({'url': page.url, 'message': str(error), 'stack': error.stack})")
        source = source.replace('report["page_errors"].append(str(error))', 'report["page_errors"].append({"url": page.url, "message": str(error), "stack": error.stack})')
    else:
        needle = "out = env.ENV_DIR / 'reports/atlas-browser' / args.channel"
        assert source.count(needle) == 1, "Atlas browser output declaration changed; review adapter"
        source = source.replace(needle, "out = " + expression + " / args.channel")
        source = source.replace("assert check['marker_rows'] > 0", "assert check['marker_rows'] == 26634")
    if expression and suite == 'atlas':
        source = source.replace("expect(page.locator('#expression')).to_contain_text('unavailable')",
                                "expect(page.locator('#expression-form')).to_be_visible()")
    assert "reports/candidate-browser" not in source and "reports/atlas-browser" not in source
    compile(source, str(source_path), "exec")
    return source_path, original, source


def worker(args):
    source_path, original, source = adapted_source(args.worker, args.origin, args.output, args.expression)
    destination = args.output / args.worker / args.channel
    destination.mkdir(parents=True, exist_ok=True)
    blocker = managed_profile_blocker(args.channel)
    if blocker:
        report = {"status": "BLOCKED_BY_POLICY", "suite": args.worker, "channel": args.channel,
                  "origin": args.origin, "checks": [], "blocker": blocker}
        (destination / "report.json").write_text(json.dumps(report, indent=2), encoding="utf-8")
        (args.output / "chrome-policy-blocker.json").write_text(json.dumps(report, indent=2), encoding="utf-8")
        audit(f"{args.worker}/{args.channel} blocked by mandatory UserDataDir policy; no browser/profile/config changes.")
        print(json.dumps(report, indent=2), flush=True)
        return 2
    (destination / "adapter-source.sha256").write_text(hashlib.sha256(original.encode()).hexdigest() + "  " + str(source_path) + "\n", encoding="utf-8")
    sys.path.insert(0, str(ROOT / "local_env"))
    sys.argv = [str(source_path), "--channel", args.channel]
    if args.worker == "atlas":
        sys.argv.append("--require-markers")
    namespace = {"__name__": "__main__", "__file__": str(source_path)}
    try:
        exec(compile(source, str(source_path), "exec"), namespace)
    except Exception as exc:
        # The original candidate script may fail before saving its local report.
        failure = {"status": "FAIL", "origin": args.origin, "suite": args.worker,
                   "channel": args.channel, "error": repr(exc), "traceback": traceback.format_exc()}
        frame = exc.__traceback__
        while frame is not None:
            partial = frame.tb_frame.f_locals.get("report")
            if isinstance(partial, dict) and "page_errors" in partial:
                failure["partial_browser_report"] = partial
            frame = frame.tb_next
        (destination / "adapter-failure.json").write_text(json.dumps(failure, indent=2), encoding="utf-8")
        raise


def probe_launch(args):
    """Compare inherited versus workspace temp roots using fresh blank profiles."""
    from playwright.sync_api import sync_playwright
    original = {name: os.environ.get(name) for name in ("TEMP", "TMP", "TMPDIR")}
    results = []
    for temporary in ("inherited", "workspace"):
        if temporary == "workspace":
            scratch = ROOT / "local_env/runtime/browser-probes" / uuid.uuid4().hex
            scratch.mkdir(parents=True)
            for name in original:
                os.environ[name] = str(scratch)
        for channel in args.channels:
            result = {"channel": channel, "temporary_root": temporary}
            blocker = managed_profile_blocker(channel)
            if blocker:
                result.update(status="BLOCKED_BY_POLICY", blocker=blocker)
                results.append(result)
                print(json.dumps(result), flush=True)
                continue
            try:
                with sync_playwright() as pw:
                    browser = pw.chromium.launch(channel=channel, headless=True, args=['--no-proxy-server'], timeout=20000)
                    result.update(status="PASS", version=browser.version)
                    browser.close()
            except Exception as exc:
                result.update(status="FAIL", error=str(exc))
            results.append(result)
            print(json.dumps(result), flush=True)
    for name, value in original.items():
        if value is None:
            os.environ.pop(name, None)
        else:
            os.environ[name] = value
    args.output.mkdir(parents=True, exist_ok=True)
    (args.output / "launch-probe.json").write_text(json.dumps(results, indent=2), encoding="utf-8")
    audit(f"Fresh-profile launch diagnostic complete; evidence={args.output / 'launch-probe.json'}.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--origin", default="http://127.0.0.1:8001")
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    parser.add_argument("--channels", nargs="+", choices=["chrome", "msedge"], default=["chrome", "msedge"])
    parser.add_argument("--suite", choices=["all", "atlas", "candidate"], default="all")
    parser.add_argument("--worker", choices=["atlas", "candidate"], help=argparse.SUPPRESS)
    parser.add_argument("--channel", choices=["chrome", "msedge"], help=argparse.SUPPRESS)
    parser.add_argument("--validate-adapters", action="store_true", help="Compile adapters without launching a browser")
    parser.add_argument("--probe-launch", action="store_true", help="Diagnose launch with inherited and workspace temporary roots")
    parser.add_argument("--expression", action="store_true", help="Expect the v1.1 expression form instead of the v1.0 unavailable notice")
    args = parser.parse_args()
    parts = urlsplit(args.origin)
    if parts.scheme != "http" or parts.hostname not in ("127.0.0.1", "localhost") or parts.path not in ("", "/") or parts.query or parts.fragment or parts.username:
        parser.error("Use an HTTP loopback origin with no path, credentials or query")
    args.origin = args.origin.rstrip("/")
    args.output = args.output.resolve()
    if args.probe_launch:
        return probe_launch(args)
    suites = ["atlas", "candidate"] if args.suite == "all" else [args.suite]
    if args.validate_adapters:
        for suite in suites:
            adapted_source(suite, args.origin, args.output)
        print("Browser adapters compile; original helper files unchanged.")
        return 0
    if args.worker:
        return worker(args)
    args.output.mkdir(parents=True, exist_ok=True)
    audit(f"Validation started; origin={args.origin}; channels={args.channels}; suites={suites}; external requests blocked.")
    results = []
    for channel in args.channels:
        for suite in suites:
            command = [sys.executable, "-X", "utf8", str(Path(__file__).resolve()),
                       "--worker", suite, "--channel", channel, "--origin", args.origin, "--output", str(args.output)]
            if args.expression:
                command.append('--expression')
            print(f"Running {suite} / {channel} desktop1440 and mobile390 at {args.origin}", flush=True)
            run = subprocess.run(command, text=True, encoding="utf-8", capture_output=True)
            destination = args.output / suite / channel
            destination.mkdir(parents=True, exist_ok=True)
            (destination / "runner.log").write_text(run.stdout + run.stderr, encoding="utf-8")
            status = "PASS" if run.returncode == 0 else "BLOCKED_BY_POLICY" if run.returncode == 2 else "FAIL"
            completed_checks = 0
            if run.returncode == 0:
                completed_checks = len(json.loads((destination / "report.json").read_text(encoding="utf-8")).get("checks", []))
            results.append({"suite": suite, "channel": channel, "status": status,
                            "tests_ran": completed_checks, "evidence": str(destination)})
            print(json.dumps(results[-1]), flush=True)
    statuses = {item["status"] for item in results}
    status = "FAIL" if "FAIL" in statuses else "PARTIAL" if "BLOCKED_BY_POLICY" in statuses else "PASS"
    report = {"origin": args.origin, "status": status,
              "tests_ran": sum(item["tests_ran"] for item in results), "runs": results}
    (args.output / "summary.json").write_text(json.dumps(report, indent=2), encoding="utf-8")
    audit(f"Validation {report['status']}; evidence={args.output}.")
    print(json.dumps(report, indent=2))
    return 0 if report["status"] == "PASS" else 2 if report["status"] == "PARTIAL" else 1


if __name__ == "__main__":
    raise SystemExit(main())
