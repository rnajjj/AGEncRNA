"""Synthetic sealed exports exercise marker-only writes on the isolated test database."""
import csv
import io
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

from django.core.management import call_command
from django.core.management.base import CommandError
from django.db import IntegrityError
from django.test import TestCase, override_settings

from .models import ClusterMarker, SingleCellData
from .website_import import ImportConflict, sha256
from .website_markers import HEADERS, METHOD, apply_marker_package, load_marker_package


class WebsiteMarkerTests(TestCase):
    def setUp(self):
        self.temp = TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name) / "package"
        self.root.mkdir()
        overrides = override_settings(
            WEBSITE_IMPORT_REPORT_DIR=Path(self.temp.name) / "reports",
            WEBSITE_IMPORT_LOG=Path(self.temp.name) / "audit.log",
        )
        overrides.enable()
        self.addCleanup(overrides.disable)
        SingleCellData.objects.create(
            cell_id="SYNTHETIC_MARKER_CELL", cell_type="Naive B cell", sample_source="TEST",
            sample_id="TEST", personid="TEST", gender="Unknown", age="40", nfeature_rna=100,
            ncount_rna=1000, percent_mt=2, log10_genes_per_umi=0.6,
            seurat_cluster="0", age_group="adult", umap_1=0, umap_2=0,
        )
        self.rows = [dict(zip(HEADERS, [1e-8, 0.5, 0.5, 0.1, 43459e-8, "Naive B cell", "GENE_A"]))]
        self.seal()

    def seal(self, method=None):
        with (self.root / "findallmarkers_full.csv").open("w", newline="", encoding="utf-8") as stream:
            writer = csv.DictWriter(stream, fieldnames=HEADERS)
            writer.writeheader()
            writer.writerows(self.rows)
        (self.root / "METHOD.txt").write_text("Synthetic test method", encoding="utf-8")
        (self.root / "source_hashes.csv").write_text("path,sha256\nfixture," + "0" * 64 + "\n", encoding="utf-8")
        (self.root / "COMPLETE").write_text("Synthetic complete", encoding="utf-8")
        files = [p for p in self.root.iterdir() if p.name not in ("manifest.json", "checksums.sha256")]
        manifest = {
            "release": "synthetic-markers", "marker_count": len(self.rows),
            "source": {"fixture": True}, "method": METHOD if method is None else method,
            "output_files": [{"path": p.name, "bytes": p.stat().st_size, "sha256": sha256(p)} for p in files],
        }
        (self.root / "manifest.json").write_text(json.dumps(manifest), encoding="utf-8")
        files.append(self.root / "manifest.json")
        (self.root / "checksums.sha256").write_text(
            "\n".join(sha256(p) + "  " + p.name for p in files) + "\n", encoding="utf-8"
        )

    def test_command_defaults_to_dry_run_with_receipt(self):
        output = io.StringIO()
        call_command("import_website_markers", str(self.root), stdout=output)
        report = json.loads(output.getvalue())
        self.assertEqual(report["action"], "dry_run")
        self.assertEqual(report["missing"], 1)
        self.assertEqual(report["method"]["adjustment"], "bonferroni")
        self.assertIn("findallmarkers_full.csv", report["file_hashes"])
        self.assertTrue(Path(report["receipt"]).is_file())
        self.assertEqual(ClusterMarker.objects.count(), 0)
        self.assertEqual(SingleCellData.objects.count(), 1)

    def test_apply_repeats_without_changes(self):
        batch = load_marker_package(self.root)
        self.assertEqual(apply_marker_package(batch), {"created": 1, "already_present": 0})
        self.assertEqual(apply_marker_package(batch), {"created": 0, "already_present": 1})
        self.assertEqual(SingleCellData.objects.count(), 1)

    def test_existing_conflicts_extras_and_duplicates_are_rejected(self):
        batch = load_marker_package(self.root)
        item = batch["rows"][0]
        for changed, error in [(dict(item, avg_log2FC=0.7), "differs"), (dict(item, gene="EXTRA"), "Unexpected")]:
            with self.subTest(error=error):
                ClusterMarker.objects.create(**changed)
                with self.assertRaisesRegex(ImportConflict, error):
                    apply_marker_package(batch)
                self.assertEqual(ClusterMarker.objects.count(), 1)
                ClusterMarker.objects.all().delete()
        ClusterMarker.objects.create(**item)
        ClusterMarker.objects.create(**item)
        with self.assertRaisesRegex(ImportConflict, "Duplicate existing"):
            apply_marker_package(batch)

    def test_unknown_or_missing_cluster_is_rejected(self):
        self.rows[0]["cluster"] = "Unknown synthetic type"
        self.seal()
        with self.assertRaisesRegex(ImportConflict, "exactly match"):
            apply_marker_package(load_marker_package(self.root))
        self.assertEqual(ClusterMarker.objects.count(), 0)

    def test_invalid_statistics_fail_before_writes(self):
        base = dict(self.rows[0])
        changes = [
            {"p_val": "nan"}, {"avg_log2FC": "inf"}, {"p_val": 0.01},
            {"p_val_adj": -1}, {"avg_log2FC": 0.249}, {"pct.1": 1.1},
            {"pct.1": 0.1, "pct.2": 0.2}, {"p_val_adj": 0.2}, {"gene": " "},
        ]
        for change in changes:
            with self.subTest(change=change):
                self.rows = [dict(base, **change)]
                self.seal()
                with self.assertRaises(ValueError):
                    load_marker_package(self.root)
        self.assertEqual(ClusterMarker.objects.count(), 0)

    def test_duplicate_source_and_bad_method_are_rejected(self):
        self.rows.append(dict(self.rows[0]))
        self.seal()
        with self.assertRaisesRegex(ValueError, "Duplicate marker"):
            load_marker_package(self.root)
        self.rows.pop()
        self.seal(method=dict(METHOD, adjustment="BH"))
        with self.assertRaisesRegex(ValueError, "method"):
            load_marker_package(self.root)

    def test_checksum_and_post_validation_mutation_are_rejected(self):
        batch = load_marker_package(self.root)
        with (self.root / "findallmarkers_full.csv").open("a", encoding="utf-8") as stream:
            stream.write("tampered\n")
        with self.assertRaisesRegex(ValueError, "checksum"):
            apply_marker_package(batch)
        self.rows[0]["gene"] = "CHANGED"
        self.seal()
        with self.assertRaisesRegex(ImportConflict, "changed after"):
            apply_marker_package(batch)
        self.assertEqual(ClusterMarker.objects.count(), 0)

    def test_missing_completion_and_path_escape_are_rejected(self):
        (self.root / "COMPLETE").unlink()
        with self.assertRaises(FileNotFoundError):
            load_marker_package(self.root)
        self.seal()
        with (self.root / "checksums.sha256").open("a", encoding="utf-8") as stream:
            stream.write("0" * 64 + "  ../outside.csv\n")
        with self.assertRaisesRegex(ValueError, "path"):
            load_marker_package(self.root)

    @override_settings(WEBSITE_IMPORT_DATABASE_NAMES=())
    def test_local_database_guard_is_required(self):
        with self.assertRaisesRegex(CommandError, "not enabled"):
            call_command("import_website_markers", str(self.root), apply=True, stdout=io.StringIO())
        self.assertEqual(ClusterMarker.objects.count(), 0)

    def test_second_batch_failure_rolls_back_first_batch(self):
        self.rows = [dict(self.rows[0], gene=f"GENE_{i:04}") for i in range(1001)]
        self.seal()
        manager = ClusterMarker.objects
        real_create = manager.bulk_create
        sizes = []

        def fail_second(objects, **kwargs):
            sizes.append(len(objects))
            if len(sizes) == 2:
                raise IntegrityError("Synthetic second-batch failure")
            return real_create(objects, **kwargs)

        with patch.object(manager, "bulk_create", side_effect=fail_second):
            with self.assertRaisesRegex(IntegrityError, "second-batch"):
                apply_marker_package(load_marker_package(self.root))
        self.assertEqual(sizes, [1000, 1])
        self.assertEqual(ClusterMarker.objects.count(), 0)
        self.assertEqual(SingleCellData.objects.count(), 1)
