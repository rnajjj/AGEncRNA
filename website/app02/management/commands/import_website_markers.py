"""Explicit local marker import; defaults to validation and read-only reconciliation."""
from datetime import datetime
import json
from pathlib import Path

from django.conf import settings
from django.core.management.base import BaseCommand, CommandError

from app02.management.commands.import_website_package import audit
from app02.website_import import require_local_database
from app02.website_markers import apply_marker_package, inspect_marker_package, load_marker_package


class Command(BaseCommand):
    help = "Validate a sealed final-group marker package; --apply inserts missing local marker rows."

    def add_arguments(self, parser):
        parser.add_argument("package", type=Path)
        mode = parser.add_mutually_exclusive_group()
        mode.add_argument("--apply", action="store_true")
        mode.add_argument("--dry-run", action="store_true")

    def handle(self, *args, **options):
        action = "apply" if options["apply"] else "dry_run"
        write_completed = False
        try:
            audit(f"Marker {action} requested; package={options['package']}.")
            target = require_local_database()
            batch = load_marker_package(options["package"])
            report = {key: value for key, value in batch.items() if key != "rows"}
            report.update(action=action, database=target)
            if options["apply"]:
                report.update(apply_marker_package(batch))
                write_completed = True
            else:
                report.update(inspect_marker_package(batch))
            report["status"] = "PASS"
            directory = Path(settings.WEBSITE_IMPORT_REPORT_DIR)
            directory.mkdir(parents=True, exist_ok=True)
            path = directory / f"website-markers-{action}-{datetime.now().strftime('%Y%m%d-%H%M%S-%f')}.json"
            path.write_text(json.dumps(report, ensure_ascii=False, indent=2), encoding="utf-8")
            audit(f"Marker {action} passed; release={batch['release']}; rows={batch['marker_count']}; created={report.get('created', 0)}; receipt={path}.")
            report["receipt"] = str(path)
            self.stdout.write(json.dumps(report, ensure_ascii=False, indent=2))
        except Exception as exc:
            try:
                audit(f"Marker {action} failed ({type(exc).__name__}); write_completed={write_completed}.")
            except Exception:
                pass
            if write_completed:
                raise CommandError(f"Database write completed but receipt failed; rerun safely to recover. {exc}") from exc
            raise CommandError(str(exc)) from exc
