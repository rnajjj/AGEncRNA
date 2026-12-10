from django.http import JsonResponse
from django.urls import path
from django.views.generic import RedirectView

from app02 import candidate_views, views


def healthz(request):
    from django.db import connection
    with connection.cursor() as cursor:
        cursor.execute('SELECT 1')
        cursor.fetchone()
    return JsonResponse({'status': 'ok', 'backend': 'sqlite', 'read_only': True})


urlpatterns = [
    path('', RedirectView.as_view(pattern_name='homepage', permanent=False)),
    path('healthz/', healthz, name='healthz'),
    path('agencrna/homepage/', views.homepage, name='homepage'),
    path('agencrna/allcells/', views.allcells, name='allcells'),
    path('agencrna/cells1person/', views.cells1person, name='cells1person'),
    path('agencrna/catalog/', views.catalog, name='catalog'),
    path('agencrna/api/full-dataset/', views.get_full_dataset, name='full_dataset'),
    path('agencrna/api/person-dataset/', views.get_person_dataset, name='person_dataset'),
    path('agencrna/api/markers/', views.get_markers, name='markers'),
    path('agencrna/api/expression/', views.get_gene_expression, name='expression'),
    path('agencrna/person/<str:person_id>/', views.person_view, name='person-detail'),
    path('agencrna/enrichment/', views.enrichment, name='enrichment'),
    path('agencrna/aging-ncrna/', candidate_views.candidate_list, name='aging_candidates'),
    path('agencrna/aging-ncrna/<slug:candidate_key>/', candidate_views.candidate_detail, name='aging_candidate_detail'),
    path('agencrna/aging-ncrna/<slug:candidate_key>/partners.csv', candidate_views.partners_csv, name='candidate_partners_csv'),
    path('agencrna/aging-ncrna/<slug:candidate_key>/enrichment.csv', candidate_views.terms_csv, name='candidate_terms_csv'),
    path('agencrna/about/', views.about, name='about'),
]
