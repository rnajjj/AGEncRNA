"""Narrow checks for migration transformations that can silently change data."""
import unittest

import pandas as pd

from data_contracts import age_group, candidate_key, display_cell_type, join_unique_cells, plot_tag


class DataContracts(unittest.TestCase):
    def test_age_bins_are_left_closed_at_every_legacy_boundary(self):
        for age, expected in [(0, 1), (9, 1), (10, 2), (20, 3), (30, 4), (40, 5), (50, 6), (60, 7), (65, 7), (66, 8), (69, 8), (70, 9), (75, 9), (76, 10), (79, 10), (80, 11), (87, 11)]:
            self.assertEqual(age_group(age), str(expected))
        for value in [-1, float('nan'), float('inf')]:
            with self.assertRaises(ValueError):
                age_group(value)

    def test_missing_subtype_falls_back_without_inventing_a_label(self):
        self.assertEqual(display_cell_type('pDC', 'NA'), 'pDC')
        self.assertEqual(display_cell_type('Platelet', ''), 'Platelet')
        self.assertEqual(display_cell_type('T cell', 'Naive CD4 T cell'), 'Naive CD4 T cell')

    def test_coordinates_join_by_barcode_not_input_order(self):
        cells = pd.DataFrame({'cell_id': ['B', 'A']})
        points = pd.DataFrame({'cell_id': ['A', 'B', 'excluded'], 'x': [12, 34, 99]})
        self.assertEqual(join_unique_cells(cells, points).x.tolist(), [34, 12])
        with self.assertRaises(ValueError):
            join_unique_cells(cells, points.iloc[:1])
        with self.assertRaises(ValueError):
            join_unique_cells(cells, pd.concat([points, points.iloc[:1]]))

    def test_candidate_key_distinguishes_same_gene_in_different_units(self):
        self.assertNotEqual(candidate_key('Whole_PBMC', 'XIST'), candidate_key('CD14 monocyte', 'XIST'))
        self.assertEqual(candidate_key('Whole_PBMC', 'XIST'), candidate_key('Whole_PBMC', 'XIST'))

    def test_plot_filename_matches_the_existing_r_export_convention(self):
        self.assertEqual(plot_tag('CD56dim NK cell (FCGR3A+KLRD1+)', 'SNORD3B-1'), 'CD56dim_NK_cell_FCGR3A_KLRD1__SNORD3B-1')


if __name__ == '__main__':
    unittest.main()
