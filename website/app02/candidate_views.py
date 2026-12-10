"""Read-only candidate browsing; every child query is scoped to its parent."""
import csv

from django.core.paginator import Paginator
from django.db.models import Count, Q
from django.http import HttpResponse
from django.shortcuts import get_object_or_404, render
from django.urls import reverse
from django.views.decorators.http import require_GET

from .models import AgingNcRNACandidate


def public_candidates():
    return AgingNcRNACandidate.objects.filter(confidence_tier="high_confidence", fdr_ncrna_subset__lt=.05)


def text_filter(request, name):
    return request.GET.get(name, "").strip()[:200]


def partner_query(request, candidate):
    search = text_filter(request, "partner_q")
    query = candidate.partners.all()
    if search:
        query = query.filter(mrna_gene__icontains=search)
    return query.order_by("rank"), search


def term_query(request, candidate):
    search = text_filter(request, "term_q")
    database = request.GET.get("database", "")
    if database not in ("GO_BP", "KEGG"):
        database = ""
    significance = "all" if request.GET.get("significance") == "all" else "reported"
    query = candidate.enrichment_terms.all()
    if significance == "reported":
        query = query.filter(significant_fdr025=True)
    if database:
        query = query.filter(database=database)
    if search:
        query = query.filter(Q(term_id__icontains=search) | Q(description__icontains=search))
    return query.order_by("p_adjust", "database", "term_id"), {"term_q": search, "database": database, "significance": significance}


def page_link(request, parameter, number, anchor):
    query = request.GET.copy()
    query[parameter] = str(number)
    return "?" + query.urlencode() + "#" + anchor


@require_GET
def candidate_list(request):
    base = public_candidates()
    summary = base.aggregate(associations=Count("id"), genes=Count("gene", distinct=True), units=Count("analysis_unit", distinct=True))
    units = list(base.order_by("analysis_unit").values_list("analysis_unit", flat=True).distinct())
    search = text_filter(request, "q")
    unit = request.GET.get("unit", "")
    unit = unit if unit in units else ""
    direction = request.GET.get("direction", "")
    direction = direction if direction in ("up", "down") else ""
    sort = request.GET.get("sort", "fdr")
    orders = {"fdr": ("fdr_ncrna_subset", "gene", "analysis_unit"), "gene": ("gene", "analysis_unit"), "unit": ("analysis_unit", "gene"), "effect": ("-logfc_per_year", "gene")}
    sort = sort if sort in orders else "fdr"
    query = base
    if search:
        query = query.filter(gene__icontains=search)
    if unit:
        query = query.filter(analysis_unit=unit)
    if direction:
        query = query.filter(direction=direction)
    query = query.annotate(partner_count=Count("partners")).order_by(*orders[sort])
    return render(request, "aging_candidates.html", {"candidates": list(query), "summary": summary, "units": units, "q": search, "unit": unit, "direction": direction, "sort": sort})


@require_GET
def candidate_detail(request, candidate_key):
    candidate = get_object_or_404(public_candidates(), candidate_key=candidate_key)
    partner_rows, partner_q = partner_query(request, candidate)
    term_rows, filters = term_query(request, candidate)
    partners = Paginator(partner_rows, 25).get_page(request.GET.get("partner_page"))
    terms = Paginator(term_rows, 25).get_page(request.GET.get("term_page"))
    context = {"candidate": candidate, "partners": partners, "terms": terms, "partner_q": partner_q, "partner_total": candidate.partners.count(), "term_total": candidate.enrichment_terms.count(), **filters}
    for name, page, parameter, anchor in [("partner", partners, "partner_page", "partner-genes"), ("term", terms, "term_page", "enrichment")]:
        context[name + "_previous"] = page_link(request, parameter, page.previous_page_number(), anchor) if page.has_previous() else ""
        context[name + "_next"] = page_link(request, parameter, page.next_page_number(), anchor) if page.has_next() else ""
    suffix = "?" + request.GET.urlencode() if request.GET else ""
    context["partners_csv"] = reverse("candidate_partners_csv", args=[candidate_key]) + suffix
    context["terms_csv"] = reverse("candidate_terms_csv", args=[candidate_key]) + suffix
    return render(request, "aging_candidate_detail.html", context)


def csv_response(filename, columns, records):
    response = HttpResponse(content_type="text/csv; charset=utf-8")
    response["Content-Disposition"] = f'attachment; filename="{filename}"'
    writer = csv.writer(response, lineterminator="\n")
    writer.writerow(columns)
    for record in records:
        # Preserve signed numeric values while neutralizing spreadsheet formulas
        # in text fields originating from annotations.
        writer.writerow(["'" + value if isinstance(value, str) and value.startswith(("=", "+", "-", "@", "\t", "\r")) else "" if value is None else value for value in record])
    return response


@require_GET
def partners_csv(request, candidate_key):
    candidate = get_object_or_404(public_candidates(), candidate_key=candidate_key)
    query, _ = partner_query(request, candidate)
    columns = ["gene", "analysis_unit", "mrna_gene", "spearman_r", "rank"]
    records = ((candidate.gene, candidate.analysis_unit, row.mrna_gene, row.spearman_r, row.rank) for row in query.iterator())
    return csv_response(candidate.candidate_key + "_partners.csv", columns, records)


@require_GET
def terms_csv(request, candidate_key):
    candidate = get_object_or_404(public_candidates(), candidate_key=candidate_key)
    query, _ = term_query(request, candidate)
    fields = ["database", "term_id", "description", "gene_ratio", "background_ratio", "p_value", "p_adjust", "q_value", "gene_ids", "gene_count", "rich_factor", "fold_enrichment", "z_score", "significant_fdr025"]
    records = ((candidate.gene, candidate.analysis_unit, *(int(getattr(row, name)) if name=="significant_fdr025" else getattr(row, name) for name in fields)) for row in query.iterator())
    return csv_response(candidate.candidate_key + "_enrichment.csv", ["gene", "analysis_unit", *fields], records)
