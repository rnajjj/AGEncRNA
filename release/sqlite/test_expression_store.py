"""Scientific data and input-boundary tests for the portable expression store."""
import math
from pathlib import Path
import sqlite3
import tempfile
import unittest

from expression_store import create_schema, insert_gene, query_gene, validate_store


class ExpressionStoreTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.path = Path(self.tmp.name) / 'test.sqlite3'
        self.db = sqlite3.connect(self.path)
        create_schema(self.db, ['cell-B', 'cell-A', 'cell-C'])
        insert_gene(self.db, 'GENE1', [0, 2], [math.log1p(2), 0.125])
        insert_gene(self.db, 'ZERO', [], [])
        self.db.commit()

    def tearDown(self):
        self.db.close()
        self.tmp.cleanup()

    def test_exact_values_order_and_implicit_zeros(self):
        rows = query_gene(self.path, 'GENE1', ['cell-C', 'cell-A', 'cell-B', 'cell-C'])
        self.assertEqual(rows, [('cell-C', 0.125), ('cell-A', 0.0), ('cell-B', math.log1p(2))])

    def test_zero_gene_differs_from_missing_gene(self):
        self.assertEqual(query_gene(self.path, 'ZERO', ['cell-A']), [('cell-A', 0.0)])
        with self.assertRaises(KeyError):
            query_gene(self.path, 'MISSING', ['cell-A'])

    def test_unknown_cell_is_not_silently_zero(self):
        with self.assertRaises(ValueError):
            query_gene(self.path, 'GENE1', ['not-a-cell'])

    def test_sql_metacharacters_are_literal(self):
        with self.assertRaises(KeyError):
            query_gene(self.path, "' OR 1=1 --", ['cell-A'])

    def test_reject_corrupt_scientific_data(self):
        for indices, values in [([1, 1], [1., 2.]), ([3], [1.]), ([0], [float('nan')]), ([0], [-1.])]:
            with self.assertRaises(ValueError):
                insert_gene(self.db, 'BAD', indices, values)

    def test_validation_counts_and_corruption(self):
        self.assertEqual(validate_store(self.path), {'cells': 3, 'genes': 2, 'nonzero': 2})
        self.db.execute("UPDATE expression_gene SET payload=x'1234' WHERE name='GENE1'")
        self.db.commit()
        with self.assertRaises(ValueError):
            query_gene(self.path, 'GENE1', ['cell-A'])


if __name__ == '__main__':
    unittest.main()
