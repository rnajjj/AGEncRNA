"""Explicitly local management entry point, with opt-in full cells."""
from datetime import datetime
import json
from pathlib import Path

from django.conf import settings
from django.core.management.base import BaseCommand, CommandError

from app02.website_import import apply_preview_package, load_preview_package, require_local_database


def audit(message):
    destination = getattr(settings, "WEBSITE_IMPORT_LOG", None)
    if destination:
        with Path(destination).open("a", encoding="utf-8") as stream:
            stream.write(f"\n[{datetime.now().astimezone().isoformat(timespec='seconds')}] website-import: {message}\n")


class Command(BaseCommand):
    help = "Validate a sealed website package; --apply inserts into the enabled local database; --cells full opts into all cells."

    def add_arguments(self, parser):
        parser.add_argument("package", type=Path)
        parser.add_argument("--cells", choices=("preview", "full"), default="preview")
        mode = parser.add_mutually_exclusive_group()
        mode.add_argument("--apply", action="store_true")
        mode.add_argument("--dry-run", action="store_true")

    def handle(self, *args, **options):
        action = "apply" if options["apply"] else "dry_run"
        write_completed = False
        try:
            audit(f"Requested {action}; cells={options['cells']}; package={options['package']}.")
            target = require_local_database()
            batch = load_preview_package(options["package"], cells=options["cells"])
            report = {"action": action, "release": batch["release"], "mode": "full_cells" if options["cells"] == "full" else "preview_only", "cells": options["cells"], "database": target, "package": batch["root"], "checksum_file_sha256": batch["checksum_file_sha256"], "validated_rows": batch["counts"], "image_paths_checked": batch["image_count"], "images_deployed": False}
            if options["apply"]:
                report.update(apply_preview_package(batch))
                write_completed = True
            report["status"] = "PASS"
            directory = Path(settings.WEBSITE_IMPORT_REPORT_DIR)
            directory.mkdir(parents=True, exist_ok=True)
            path = directory / f"website-import-{action}-{datetime.now().strftime('%Y%m%d-%H%M%S-%f')}.json"
            path.write_text(json.dumps(report, ensure_ascii=False, indent=2), encoding="utf-8")
            audit(f"{action} passed; release={batch['release']}; rows={batch['counts']}; created={report.get('created', {})}; receipt={path}.")
            report["receipt"] = str(path)
            self.stdout.write(json.dumps(report, ensure_ascii=False, indent=2))
        except Exception as exc:
            try:
                audit(f"{action} failed ({type(exc).__name__}); write_completed={write_completed}. Details follow in command output.")
            except Exception:
                # A secondary logging failure must not hide the database outcome.
                pass
            if write_completed:
                raise CommandError(f"Database write completed, but receipt output failed; rerun safely to recover the receipt. {exc}") from exc
            raise CommandError(str(exc)) from exc
