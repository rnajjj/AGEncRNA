"""
URL configuration for ncRNAdatabase project.

The `urlpatterns` list routes URLs to views. For more information please see:
    https://docs.djangoproject.com/en/5.1/topics/http/urls/
Examples:
Function views
    1. Add an import:  from my_app import views
    2. Add a URL to urlpatterns:  path('', views.home, name='home')
Class-based views
    1. Add an import:  from other_app.views import Home
    2. Add a URL to urlpatterns:  path('', Home.as_view(), name='home')
Including another URLconf
    1. Import the include() function: from django.urls import include, path
    2. Add a URL to urlpatterns:  path('blog/', include('blog.urls'))
"""
from django.contrib import admin
from django.urls import path
from django.conf import settings
from django.conf.urls.static import static

#urlpatterns = [
#    path('admin/', admin.site.urls),
#]
# urls.py
from django.urls import path
from app02 import views
from app02 import candidate_views


urlpatterns = [

    path('agencrna/homepage/', views.homepage, name='homepage'),

    path('agencrna/allcells/',views.allcells,name='allcells'),

    path('agencrna/cells1person/',views.cells1person,name='cells1person'),

    path('agencrna/catalog/',views.catalog,name='catalog'),

    path('agencrna/api/full-dataset/', views.get_full_dataset, name='full_dataset'),

    path('agencrna/api/person-dataset/', views.get_person_dataset, name='person_dataset'),

    path('agencrna/api/markers/', views.get_markers, name='markers'),

    path('agencrna/api/expression/', views.get_gene_expression, name='expression'),

    path('agencrna/person/<str:person_id>/', views.person_view, name='person-detail'),

    path('agencrna/enrichment/',views.enrichment,name='enrichment'),

    path('agencrna/aging-ncrna/', candidate_views.candidate_list, name='aging_candidates'),
    path('agencrna/aging-ncrna/<slug:candidate_key>/', candidate_views.candidate_detail, name='aging_candidate_detail'),
    path('agencrna/aging-ncrna/<slug:candidate_key>/partners.csv', candidate_views.partners_csv, name='candidate_partners_csv'),
    path('agencrna/aging-ncrna/<slug:candidate_key>/enrichment.csv', candidate_views.terms_csv, name='candidate_terms_csv'),

    path('agencrna/about/',views.about,name='about'),
]

# Serve static files
urlpatterns += static(settings.STATIC_URL, document_root=settings.STATICFILES_DIRS[0])

