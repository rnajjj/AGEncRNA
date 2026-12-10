"""Atlas pages and bounded, read-only data endpoints."""
import json
import math

from django.db.models import Q
from django.db.models.functions import Random
from django.http import Http404, JsonResponse, StreamingHttpResponse
from django.shortcuts import redirect, render
from django.views.decorators.csrf import csrf_exempt
from django.views.decorators.http import require_GET, require_POST

from .atlas_summary import atlas_context, catalog_context
from .models import SingleCellData, ClusterMarker, Expression, Gene


def allcells(request):
    return render(request, 'allcells.html', atlas_context())


def catalog(request):
    return render(request, 'catalog.html', catalog_context())


def cells1person(request):
    return redirect('catalog')


def homepage(request):
    return render(request, 'homepage.html', atlas_context())


def person_view(request, person_id):
    context = atlas_context(person_id)
    if not context['atlas']['cell_count']:
        raise Http404('Donor not found')
    return render(request, 'cells1person.html', dict(context, person_id=person_id))


def enrichment(request):
    return redirect('aging_candidates')


def about(request):
    return render(request, 'about.html', dict(atlas_context(), active_nav='about'))


CELL_FIELDS = ('cell_id', 'cell_type', 'sample_source', 'sample_id', 'personid',
               'gender', 'age', 'nfeature_rna', 'ncount_rna', 'percent_mt',
               'log10_genes_per_umi', 'seurat_cluster', 'age_group', 'umap_1', 'umap_2')


def _cell_stream(request, queryset):
    try:
        sample = float(request.GET.get('sample', '1'))
        if not math.isfinite(sample) or not 0 < sample <= 1:
            raise ValueError
    except (ValueError, TypeError):
        return JsonResponse({'error': 'Sample must be greater than 0 and at most 1.'}, status=400)
    total = queryset.count()
    if sample < 1:
        # Bernoulli sampling happens in SQL so only sampled rows cross the connection.
        queryset = queryset.alias(sample_draw=Random()).filter(sample_draw__lt=sample)

    def rows():
        last_id = None
        while True:
            batch_query = queryset if last_id is None else queryset.filter(pk__gt=last_id)
            # MySQLdb buffers a result set, so bound it with SQL LIMIT rather
            # than relying on Django iterator(chunk_size) to limit memory.
            batch = list(batch_query.order_by('pk').values(*CELL_FIELDS)[:2000])
            if not batch:
                break
            for row in batch:
                yield json.dumps(row, ensure_ascii=False, allow_nan=False) + '\n'
            last_id = batch[-1]['cell_id']

    return StreamingHttpResponse(rows(), content_type='application/x-ndjson', headers={
        'X-Accel-Buffering': 'no', 'X-Total-Cells': str(total), 'X-Sample-Rate': str(sample),
    })


@require_GET
def get_full_dataset(request):
    return _cell_stream(request, SingleCellData.objects.all())


@require_GET
def get_person_dataset(request):
    person_id = request.GET.get('person_id', '')
    if not person_id:
        return JsonResponse({'error': 'Missing required person_id parameter'}, status=400)
    cells = SingleCellData.objects.filter(personid=person_id)
    if not cells.exists():
        return JsonResponse({'error': 'Donor not found'}, status=404)
    return _cell_stream(request, cells)


@csrf_exempt
@require_POST
def get_markers(request):
    columns = ['gene', 'cluster', 'avg_log2FC', 'p_val', 'p_val_adj', 'pct1', 'pct2']
    try:
        draw = int(request.POST.get('draw', 1))
        start = int(request.POST.get('start', 0))
        length = int(request.POST.get('length', 10))
        column = int(request.POST.get('order[0][column]', request.POST.get('order[column]', 0)))
        if draw < 0 or start < 0 or not 1 <= length <= 1000 or not 0 <= column < len(columns):
            raise ValueError
    except (ValueError, TypeError):
        return JsonResponse({'error': 'Invalid table pagination or sorting parameters'}, status=400)
    direction = request.POST.get('order[0][dir]', request.POST.get('order[dir]', 'asc'))
    field = ('-' if direction == 'desc' else '') + columns[column]
    query = ClusterMarker.objects.all()
    total = query.count()
    search = request.POST.get('search[value]', '').strip()[:200]
    if search:
        query = query.filter(Q(gene__icontains=search) | Q(cluster__icontains=search))
    count = query.count()
    data = list(query.order_by(field, 'pk').values(*columns)[start:start + length])
    return JsonResponse({'draw': draw, 'recordsTotal': total, 'recordsFiltered': count, 'data': data})


@csrf_exempt
@require_POST
def get_gene_expression(request):
    if not Expression.objects.exists():
        return JsonResponse({'code': 'expression_not_loaded',
            'error': 'Cell-level expression data are not available in this release.'}, status=503)
    try:
        data = json.loads(request.body)
        gene_name, cell_ids = data['geneName'], data['cells']
        if not isinstance(gene_name, str) or not isinstance(cell_ids, list):
            raise ValueError
        if len(cell_ids) > 100000 or any(not isinstance(cell, str) for cell in cell_ids):
            raise ValueError
    except (ValueError, TypeError, KeyError):
        return JsonResponse({'error': 'Expected geneName and a list of at most 100000 cell IDs.'}, status=400)
    try:
        gene = Gene.objects.only('pk').get(name=gene_name)
    except Gene.DoesNotExist:
        return JsonResponse({'error': 'Gene not found'}, status=404)

    def rows():
        unique_ids = list(dict.fromkeys(cell_ids))
        for start in range(0, len(unique_ids), 500):
            query = Expression.objects.filter(gene=gene, cell__cell_id__in=unique_ids[start:start + 500])
            for cell_id, value in query.values_list('cell__cell_id', 'value').iterator(chunk_size=500):
                yield json.dumps({'cell_id': cell_id, 'value': value}, allow_nan=False) + '\n'

    return StreamingHttpResponse(rows(), content_type='application/x-ndjson')
