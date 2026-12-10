import json

from django.test import TestCase
from django.test.utils import CaptureQueriesContext
from django.db import connection
from django.urls import reverse

from .atlas_summary import atlas_context
from .models import SingleCellData, ClusterMarker


class AtlasTests(TestCase):
    @classmethod
    def setUpTestData(cls):
        for i, (person, age, group) in enumerate([
            ('donor-a', '5', 'Naive B cell'),
            ('donor-a', '5', 'Naive B cell'),
            ('donor-b', '87', 'CD14 monocyte'),
        ]):
            SingleCellData.objects.create(
                cell_id=f'cell-{i}', personid=person, age=age,
                cell_type=group, sample_source='PRJNA123', sample_id=person,
                gender='Unknown', nfeature_rna=500, ncount_rna=1000,
                percent_mt=2, log10_genes_per_umi=-.30103,
                seurat_cluster='1', age_group='1' if age == '5' else '11',
                umap_1=i, umap_2=-i,
            )
        for gene, fc in [('ZZZ', 1), ('AAA', 2)]:
            ClusterMarker.objects.create(gene=gene, cluster='Naive B cell',
                avg_log2FC=fc, p_val=.001, p_val_adj=.02, pct1=.5, pct2=.1)

    def test_pages_receive_current_database_counts(self):
        for name in ('homepage', 'allcells', 'about', 'catalog'):
            response = self.client.get(reverse(name))
            self.assertEqual(response.status_code, 200)
            self.assertEqual(response.context['atlas']['cell_count'], 3)
            self.assertEqual(response.context['atlas']['donor_count'], 2)
        self.assertEqual(atlas_context()['atlas']['age_range'], '5\u201387')

    def test_person_scope_and_selection_route(self):
        response = self.client.get(reverse('person-detail', args=['donor-a']))
        self.assertEqual(response.context['atlas']['cell_count'], 2)
        self.assertEqual(self.client.get(reverse('person-detail', args=['absent'])).status_code, 404)
        self.assertRedirects(self.client.get(reverse('cells1person')), reverse('catalog'))

    def test_full_and_person_stream_preserve_numeric_fields(self):
        response = self.client.get(reverse('full_dataset'), {'sample': 1})
        rows = [json.loads(x) for x in response.streaming_content]
        self.assertEqual(len(rows), 3)
        self.assertEqual(response['X-Total-Cells'], '3')
        self.assertIsInstance(rows[0]['umap_1'], float)
        response = self.client.get(reverse('person_dataset'), {'person_id': 'donor-a'})
        self.assertEqual(len(list(response.streaming_content)), 2)
        for invalid in ('nan', '0', '-1', '2', 'abc'):
            self.assertEqual(self.client.get(reverse('full_dataset'), {'sample': invalid}).status_code, 400)

    def test_marker_datatables_sort_and_invalid_parameters(self):
        response = self.client.post(reverse('markers'), {
            'order[0][column]': '2', 'order[0][dir]': 'desc', 'length': 1,
        })
        self.assertEqual(response.json()['data'][0]['gene'], 'AAA')
        self.assertEqual(response.json()['recordsTotal'], 2)
        for params in ({'start': -1}, {'order[0][column]': 99}, {'length': 'oops'}):
            self.assertEqual(self.client.post(reverse('markers'), params).status_code, 400)

    def test_full_stream_crosses_sql_batch_boundary_without_duplicates(self):
        values = SingleCellData.objects.values().first()
        values.pop('cell_id')
        SingleCellData.objects.bulk_create([
            SingleCellData(cell_id=f'batch-{i:05d}', **values) for i in range(2001)
        ])
        response = self.client.get(reverse('full_dataset'))
        with CaptureQueriesContext(connection) as queries:
            rows = [json.loads(row) for row in response.streaming_content]
        self.assertEqual(len(rows), 2004)
        self.assertEqual(len({row['cell_id'] for row in rows}), 2004)
        sql = [row['sql'] for row in queries.captured_queries if row['sql'].startswith('SELECT')]
        self.assertGreaterEqual(len(sql), 2)
        self.assertTrue(all('LIMIT 2000' in statement for statement in sql))

    def test_expression_unavailable_is_distinct_from_zero_or_unknown_gene(self):
        response = self.client.post(reverse('expression'),
            data=json.dumps({'geneName': 'CD4', 'cells': ['cell-0']}),
            content_type='application/json')
        self.assertEqual(response.status_code, 503)
        self.assertEqual(response.json()['code'], 'expression_not_loaded')
