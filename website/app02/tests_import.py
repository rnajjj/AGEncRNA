"""Importer behavior on an isolated MySQL test database, with synthetic CSV fixtures."""
import csv
import hashlib
import io
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

from django.core.management import call_command
from django.core.management.base import CommandError
from django.db import IntegrityError, connection, transaction
from django.test import TestCase, override_settings

from .models import AgingNcRNACandidate, NcRNAEnrichmentTerm, NcRNAPartnerGene, SingleCellData
from .website_import import ImportConflict, apply_preview_package, load_preview_package


def candidate_key(unit, gene):
    value = json.dumps([unit, gene], ensure_ascii=False, separators=(",", ":"))
    return "nc_" + hashlib.sha256(value.encode()).hexdigest()[:20]


class WebsiteImportTests(TestCase):
    def setUp(self):
        self.temp = TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name) / "package"
        self.root.mkdir()
        self.overrides = override_settings(WEBSITE_IMPORT_REPORT_DIR=Path(self.temp.name) / "reports", WEBSITE_IMPORT_LOG=Path(self.temp.name) / "audit.log")
        self.overrides.enable()
        self.addCleanup(self.overrides.disable)
        self.key = candidate_key("Naive B cell", "GENE_A")
        self.files = {}
        self.cells = [{"cell_id": "TEST_CELL", "cell_type": "Naive B cell", "sample_source": "TEST_PROJECT", "sample_id": "TEST_SAMPLE", "personid": "TEST_DONOR", "gender": "Unknown", "age": "40", "nfeature_rna": 100, "ncount_rna": 1000, "percent_mt": 2, "log10_genes_per_umi": -1, "seurat_cluster": "4", "age_group": "5", "umap_1": 1.2, "umap_2": -3.4}]
        self.full_cells = self.cells + [dict(self.cells[0], cell_id="FULL_CELL")]
        self.candidates = [{"id": 71, "candidate_key": self.key, "analysis_unit": "Naive B cell", "gene": "GENE_A", "ncRNA_biotype": "lincRNA", "fdr_ncrna_subset": .01, "logfc_per_year": -.1, "direction": "down", "confidence_tier": "high_confidence", "age_trend_image": "aging_ncrna/test/age.png", "correlation_histogram_image": "aging_ncrna/test/correlation.png"}]
        self.partners = [{"id": i, "candidate_id": 71, "mrna_gene": "MRNA_" + str(i), "spearman_r": (1 - i / 201) * (-1 if i % 2 == 0 else 1), "rank": i} for i in range(1, 201)]
        self.terms = [{"id": 99, "candidate_id": 71, "database": "GO_BP", "term_id": "GO:TEST", "description": "Synthetic test term", "gene_ratio": "1/200", "background_ratio": "1/1000", "p_value": .001, "p_adjust": .04, "q_value": "", "gene_ids": "1234", "gene_count": 1, "rich_factor": .005, "fold_enrichment": 5, "z_score": 3, "significant_fdr025": 1}]
        self.seal()

    def seal(self):
        self.files = {}
        for relative, rows in [("preview/single_cell_data_preview.csv", self.cells), ("tables/single_cell_data.csv", self.full_cells), ("tables/aging_ncrna_candidates.csv", self.candidates), ("tables/ncrna_partner_genes.csv", self.partners), ("tables/ncrna_enrichment_terms.csv", self.terms)]:
            path = self.root / relative
            path.parent.mkdir(parents=True, exist_ok=True)
            with path.open("w", newline="", encoding="utf-8") as stream:
                writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
                writer.writeheader()
                writer.writerows(rows)
            self.files[relative] = {"rows": len(rows), "columns": list(rows[0])}
        images = []
        for kind, image in [("age_trend", "age.png"), ("correlation_histogram", "correlation.png")]:
            relative = "aging_ncrna/test/" + image
            path = self.root / "assets" / relative
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_bytes(b"synthetic integrity fixture")
            images.append({"candidate_id": 71, "candidate_key": self.key, "kind": kind, "source_path": "not-used-by-importer", "static_path": relative, "sha256": hashlib.sha256(path.read_bytes()).hexdigest(), "width": 1, "height": 1})
        p = self.root / "mappings/candidate_images.csv"
        p.parent.mkdir(exist_ok=True)
        with p.open("w", newline="", encoding="utf-8") as stream:
            writer = csv.DictWriter(stream, fieldnames=list(images[0]), lineterminator="\n")
            writer.writeheader()
            writer.writerows(images)
        (self.root / "schema.json").write_text(json.dumps({"release": "test-release", "tables": self.files}), encoding="utf-8")
        (self.root / "validation_report.json").write_text(json.dumps({"status": "PASS"}), encoding="utf-8")
        manifest = {"release": "test-release", "output_files": []}
        for path in self.root.rglob("*"):
            if path.is_file() and path.name not in ["manifest.json", "checksums.sha256"]:
                manifest["output_files"].append({"path": path.relative_to(self.root).as_posix(), "bytes": path.stat().st_size, "sha256": hashlib.sha256(path.read_bytes()).hexdigest()})
        (self.root / "manifest.json").write_text(json.dumps(manifest), encoding="utf-8")
        entries = [hashlib.sha256(p.read_bytes()).hexdigest() + "  " + p.relative_to(self.root).as_posix() for p in sorted(self.root.rglob("*")) if p.is_file() and p.name != "checksums.sha256"]
        (self.root / "checksums.sha256").write_text("\n".join(entries) + "\n", encoding="utf-8")

    def test_command_defaults_to_no_database_writes(self):
        output = io.StringIO()
        call_command("import_website_package", str(self.root), stdout=output)
        self.assertEqual(json.loads(output.getvalue())["action"], "dry_run")
        self.assertEqual(SingleCellData.objects.count(), 0)
        self.assertEqual(AgingNcRNACandidate.objects.count(), 0)

    def test_full_cells_require_explicit_selection(self):
        preview, full = io.StringIO(), io.StringIO()
        call_command("import_website_package", str(self.root), stdout=preview)
        call_command("import_website_package", str(self.root), cells="full", stdout=full)
        self.assertEqual(json.loads(preview.getvalue())["validated_rows"]["cells"], 1)
        self.assertEqual(json.loads(full.getvalue())["validated_rows"]["cells"], 2)
        self.assertEqual(SingleCellData.objects.count(), 0)

    def test_full_expands_preview_and_repeat_creates_nothing(self):
        apply_preview_package(load_preview_package(self.root))
        output = io.StringIO()
        call_command("import_website_package", str(self.root), cells="full", apply=True, stdout=output)
        self.assertEqual(json.loads(output.getvalue())["created"], {"cells": 1, "candidates": 0, "partners": 0, "enrichment": 0})
        output = io.StringIO()
        call_command("import_website_package", str(self.root), cells="full", apply=True, stdout=output)
        self.assertEqual(json.loads(output.getvalue())["created"], {"cells": 0, "candidates": 0, "partners": 0, "enrichment": 0})
        self.assertEqual(SingleCellData.objects.count(), 2)

    def test_cell_queries_are_bounded_and_later_conflict_rolls_back(self):
        self.full_cells = [dict(self.cells[0], cell_id=f"CELL_{i:05}") for i in range(1001)]
        self.seal()
        SingleCellData.objects.create(**dict(self.full_cells[-1], age="41"))
        cell_select_sizes = []
        def observe(execute, sql, params, many, context):
            if sql.startswith("SELECT") and "single_cell_data" in sql and " IN " in sql:
                cell_select_sizes.append(len(params))
            return execute(sql, params, many, context)
        with connection.execute_wrapper(observe):
            with self.assertRaisesRegex(CommandError, "no overwrite"):
                call_command("import_website_package", str(self.root), cells="full", apply=True, stdout=io.StringIO())
        self.assertEqual(cell_select_sizes, [1000, 1])
        self.assertEqual(SingleCellData.objects.count(), 1)
        self.assertEqual(SingleCellData.objects.get().age, "41")
        self.assertEqual(AgingNcRNACandidate.objects.count(), 0)

    def test_full_stream_rejects_changed_file_after_validation(self):
        batch = load_preview_package(self.root, cells="full")
        self.assertNotIsInstance(batch["rows"]["cells"], list)
        path = self.root / "tables/single_cell_data.csv"
        path.write_text(path.read_text(encoding="utf-8").replace("TEST_DONOR", "OTHER_DONOR"), encoding="utf-8")
        with self.assertRaisesRegex(ValueError, "checksum"):
            apply_preview_package(batch)
        self.assertEqual(SingleCellData.objects.count(), 0)

    def test_full_cells_reject_duplicate_ids_across_batch_boundary(self):
        self.full_cells = [dict(self.cells[0], cell_id=f"CELL_{i:05}") for i in range(1000)] + [dict(self.cells[0], cell_id="CELL_00000")]
        self.seal()
        with self.assertRaisesRegex(ValueError, "Duplicate source IDs"):
            load_preview_package(self.root, cells="full")
        self.assertEqual(SingleCellData.objects.count(), 0)

    def test_apply_remaps_release_ids_and_repeat_is_a_noop(self):
        AgingNcRNACandidate.objects.create(id=200, candidate_key="unrelated", analysis_unit="Other", gene="OTHER", ncrna_biotype="lincRNA", fdr_ncrna_subset=.02, logfc_per_year=.1, direction="up", confidence_tier="high_confidence", source_release="other", age_trend_image="other.png", correlation_histogram_image="other2.png")
        batch = load_preview_package(self.root)
        first = apply_preview_package(batch)
        parent = AgingNcRNACandidate.objects.get(candidate_key=self.key)
        self.assertNotEqual(parent.id, 71)
        self.assertEqual(parent.partners.count(), 200)
        self.assertTrue(parent.partners.filter(spearman_r__lt=0).exists())
        self.assertIsNone(parent.enrichment_terms.get().q_value)
        second = apply_preview_package(batch)
        self.assertEqual(second["created"], {"cells": 0, "candidates": 0, "partners": 0, "enrichment": 0})
        self.assertEqual(SingleCellData.objects.count(), 1)
        self.assertEqual(AgingNcRNACandidate.objects.count(), 2)
        self.assertEqual(first["created"]["partners"], 200)

    def test_tampered_package_rejected_before_writes(self):
        with (self.root / "tables/ncrna_partner_genes.csv").open("a") as stream:
            stream.write("tampered\n")
        with self.assertRaisesRegex(ValueError, "checksum"):
            load_preview_package(self.root)
        self.assertEqual(SingleCellData.objects.count(), 0)

    def test_orphan_release_fk_rejected(self):
        self.partners[0]["candidate_id"] = 999
        self.seal()
        with self.assertRaisesRegex(ValueError, "candidate"):
            load_preview_package(self.root)

    def test_existing_conflicting_cell_is_not_overwritten(self):
        original = dict(self.cells[0], age="41")
        SingleCellData.objects.create(**original)
        with self.assertRaises(ImportConflict):
            apply_preview_package(load_preview_package(self.root))
        self.assertEqual(SingleCellData.objects.get().age, "41")
        self.assertEqual(AgingNcRNACandidate.objects.count(), 0)

    def test_database_failure_rolls_back_earlier_tables(self):
        batch = load_preview_package(self.root)
        with patch.object(NcRNAEnrichmentTerm.objects, "bulk_create", side_effect=IntegrityError("simulated database failure")):
            with self.assertRaises(IntegrityError):
                apply_preview_package(batch)
        for model in [SingleCellData, AgingNcRNACandidate, NcRNAPartnerGene, NcRNAEnrichmentTerm]:
            self.assertEqual(model.objects.count(), 0)

    def test_database_enforces_partner_correlation_bound(self):
        apply_preview_package(load_preview_package(self.root))
        partner = NcRNAPartnerGene.objects.first()
        with self.assertRaises(IntegrityError), transaction.atomic():
            NcRNAPartnerGene.objects.filter(pk=partner.pk).update(spearman_r=1.5)

    def test_command_refuses_an_unapproved_database(self):
        with override_settings(WEBSITE_IMPORT_DATABASE_NAMES=("not_this_database",)):
            with self.assertRaises(CommandError):
                call_command("import_website_package", str(self.root), apply=True, stdout=io.StringIO())
        self.assertEqual(SingleCellData.objects.count(), 0)

    def test_receipt_failure_is_not_misreported_as_database_rollback(self):
        with patch("app02.management.commands.import_website_package.Path.write_text", side_effect=OSError("receipt unavailable")):
            with self.assertRaisesRegex(CommandError, "Database write completed"):
                call_command("import_website_package", str(self.root), apply=True, stdout=io.StringIO())
        self.assertEqual(SingleCellData.objects.count(), 1)
        self.assertEqual(NcRNAPartnerGene.objects.count(), 200)

    def test_checksum_paths_cannot_escape_the_package(self):
        with (self.root / "checksums.sha256").open("a", encoding="utf-8") as stream:
            stream.write("0" * 64 + "  ../outside.txt\n")
        with self.assertRaisesRegex(ValueError, "package-relative path"):
            load_preview_package(self.root)

    def test_database_enforces_enrichment_threshold_and_candidate_uniqueness(self):
        apply_preview_package(load_preview_package(self.root))
        with self.assertRaises(IntegrityError), transaction.atomic():
            NcRNAEnrichmentTerm.objects.update(p_adjust=.25, significant_fdr025=True)
        parent = AgingNcRNACandidate.objects.get(candidate_key=self.key)
        parent.pk = None
        with self.assertRaises(IntegrityError), transaction.atomic():
            parent.save(force_insert=True)

    def test_post_commit_log_failure_still_reports_database_outcome(self):
        with patch("app02.management.commands.import_website_package.audit", side_effect=[None, OSError("log unavailable"), OSError("log still unavailable")]):
            with self.assertRaisesRegex(CommandError, "Database write completed"):
                call_command("import_website_package", str(self.root), apply=True, stdout=io.StringIO())
        self.assertEqual(AgingNcRNACandidate.objects.count(), 1)
        self.assertEqual(NcRNAPartnerGene.objects.count(), 200)
