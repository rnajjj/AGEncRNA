"""Validated expression endpoint for the portable release."""
import json
from pathlib import Path
from django.conf import settings
from django.http import JsonResponse, StreamingHttpResponse
from django.views.decorators.csrf import csrf_exempt
from django.views.decorators.http import require_POST
from .expression_store import query_gene


def expression_chunks(rows):
    # Bound each write while avoiding one WSGI/socket chunk per individual cell.
    for start in range(0,len(rows),512):
        yield ''.join(json.dumps({'cell_id':c,'value':v},allow_nan=False)+'\n'
                      for c,v in rows[start:start+512])


@csrf_exempt
@require_POST
def get_gene_expression(request):
    try:
        data = json.loads(request.body)
        gene, cells = data['geneName'], data['cells']
        if not isinstance(gene, str) or not 1 <= len(gene.strip()) <= 100:
            raise ValueError
        if not isinstance(cells, list) or not 1 <= len(cells) <= 50000:
            raise ValueError
        if any(not isinstance(c, str) or not 1 <= len(c) <= 255 for c in cells):
            raise ValueError
    except (ValueError, TypeError, KeyError):
        return JsonResponse({'error': 'Provide a gene symbol and 1–50000 cell IDs.'}, status=400)
    try:
        rows = query_gene(Path(settings.RELEASE_ROOT) / 'data/atlas.sqlite3', gene.strip(), cells)
    except KeyError:
        return JsonResponse({'error': 'Gene not found. Use the exact gene symbol (case-sensitive).'}, status=404)
    except ValueError:
        return JsonResponse({'error': 'Cell IDs do not match this expression release, or data failed validation.'}, status=400)
    return StreamingHttpResponse(
        expression_chunks(rows),
        content_type='application/x-ndjson',
        headers={'X-Expression-Layer': 'RNA/data', 'X-Expression-Normalization': 'log1p(count/total*10000)'})
