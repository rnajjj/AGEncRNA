"""Builder conversion/batching tests on real migrations in an in-memory SQLite DB."""
import os
from pathlib import Path
import sys
import tempfile
import unittest

sys.dont_write_bytecode = True
ROOT = Path(os.environ["AGENCRNA_ROOT"]).resolve()
sys.path.insert(0, str(ROOT / "ncRNAdatabase"))

from django.conf import settings
settings.configure(
    SECRET_KEY="synthetic-builder-test-key",
    INSTALLED_APPS=["django.contrib.contenttypes", "app02.apps.App02Config"],
    DATABASES={"default": {"ENGINE": "django.db.backends.sqlite3", "NAME": ":memory:"}},
    DEFAULT_AUTO_FIELD="django.db.models.BigAutoField",
)
import django
django.setup()
from django.core.management import call_command
from django.db import connection, models, transaction
from app02.models import AgingNcRNACandidate, ClusterMarker, SingleCellData
from build_database import MARKER_HEADERS, SOURCE_RELEASE, build_database, insert_rows, publish_database, typed_field


class DatabaseBuilderTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        call_command("migrate", interactive=False, verbosity=0)

    def tearDown(self):
        ClusterMarker.objects.all().delete()
        AgingNcRNACandidate.objects.all().delete()
        SingleCellData.objects.all().delete()

    def marker(self, gene="GENE_A"):
        return dict(zip(MARKER_HEADERS, ["1e-8", ".5", ".3", ".1", ".00043459", "Test type", gene]))

    def test_field_types_reject_silent_sqlite_coercion(self):
        fields = {
            "text": models.CharField(max_length=3), "integer": models.IntegerField(),
            "number": models.FloatField(), "boolean": models.BooleanField(),
            "nullable": models.FloatField(null=True),
        }
        for name, field in fields.items():
            field.set_attributes_from_name(name)
        self.assertEqual(typed_field("001", fields["text"]), "001")
        self.assertEqual(typed_field("-.125", fields["number"]), -.125)
        self.assertEqual(typed_field("", fields["nullable"]), None)
        for value, name in [("LONG", "text"), ("x\x00", "text"), ("", "text"),
                            ("nan", "number"), ("inf", "number"), ("2", "boolean"),
                            ("1.5", "integer"), (str(2 ** 63), "integer")]:
            with self.subTest(value=value, field=name), self.assertRaises(ValueError):
                typed_field(value, fields[name])

    def test_historical_migrations_create_final_schema(self):
        with connection.cursor() as cursor:
            cursor.execute("SELECT name FROM django_migrations WHERE app='app02' ORDER BY name")
            migrations = [row[0] for row in cursor.fetchall()]
            cursor.execute("PRAGMA foreign_key_check")
            self.assertEqual(cursor.fetchall(), [])
        self.assertEqual(migrations[-1], "0010_atlas_query_indexes")
        self.assertEqual(len(migrations), 10)

    def test_db_column_mapping_and_bounded_batches(self):
        sizes = []
        with transaction.atomic(), connection.cursor() as cursor:
            class Capture:
                def executemany(self, sql, rows):
                    sizes.append(len(rows))
                    return cursor.executemany(sql, rows)
            count = insert_rows(Capture(), ClusterMarker, MARKER_HEADERS,
                                (self.marker(f"GENE_{i}") for i in range(1001)), 1001)
        self.assertEqual(count, 1001)
        self.assertEqual(sizes, [1000, 1])
        self.assertEqual(ClusterMarker.objects.get(gene="GENE_0").pct1, .3)

    def test_incomplete_batch_rolls_back(self):
        with self.assertRaisesRegex(ValueError, "Row count mismatch"):
            with transaction.atomic(), connection.cursor() as cursor:
                insert_rows(cursor, ClusterMarker, MARKER_HEADERS, [self.marker()], 2)
        self.assertEqual(ClusterMarker.objects.count(), 0)

    def test_later_invalid_field_rolls_back_first_thousand_rows(self):
        rows = [self.marker(f"GENE_{i}") for i in range(1000)] + [self.marker("X" * 101)]
        with self.assertRaisesRegex(ValueError, "max_length"):
            with transaction.atomic(), connection.cursor() as cursor:
                insert_rows(cursor, ClusterMarker, MARKER_HEADERS, rows, 1001)
        self.assertEqual(ClusterMarker.objects.count(), 0)

    def test_candidate_source_ids_and_release_are_preserved(self):
        raw = {"id": "71", "candidate_key": "nc_test", "analysis_unit": "Test type", "gene": "TEST",
               "ncRNA_biotype": "lincRNA", "fdr_ncrna_subset": ".01", "logfc_per_year": "-.2",
               "direction": "down", "confidence_tier": "high_confidence",
               "age_trend_image": "test/age.png", "correlation_histogram_image": "test/correlation.png"}
        with transaction.atomic(), connection.cursor() as cursor:
            insert_rows(cursor, AgingNcRNACandidate, list(raw), [raw], 1)
        row = AgingNcRNACandidate.objects.get(pk=71)
        self.assertEqual(row.source_release, SOURCE_RELEASE)
        self.assertEqual(row.ncrna_biotype, "lincRNA")
        self.assertEqual(row.logfc_per_year, -.2)

    def test_publication_is_complete_and_never_overwrites(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            build, final = root / "atlas.build.sqlite3", root / "atlas.sqlite3"
            build.write_bytes(b"complete first database")
            publish_database(build, final)
            self.assertFalse(build.exists())
            self.assertEqual(final.read_bytes(), b"complete first database")
            build.write_bytes(b"second database")
            with self.assertRaises(FileExistsError):
                publish_database(build, final)
            self.assertEqual(final.read_bytes(), b"complete first database")
            self.assertEqual(build.read_bytes(), b"second database")

    def test_existing_build_or_database_is_rejected_before_import_setup(self):
        for filename in ("atlas.build.sqlite3", "atlas.sqlite3"):
            with self.subTest(filename=filename), tempfile.TemporaryDirectory() as directory:
                release = Path(directory)
                (release / "data").mkdir()
                path = release / "data" / filename
                path.write_bytes(b"existing file")
                with self.assertRaises(FileExistsError):
                    build_database(release)
                self.assertEqual(path.read_bytes(), b"existing file")


if __name__ == "__main__":
    unittest.main()
