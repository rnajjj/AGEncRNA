import csv
import io

from django.test import TestCase
from django.urls import reverse

from .models import AgingNcRNACandidate, NcRNAEnrichmentTerm, NcRNAPartnerGene


class CandidatePageTests(TestCase):
    @classmethod
    def setUpTestData(cls):
        def make(key, unit, gene, fdr=.01, coefficient=.1):
            return AgingNcRNACandidate.objects.create(candidate_key="nc_" + key * 20, analysis_unit=unit, gene=gene, ncrna_biotype="lincRNA", fdr_ncrna_subset=fdr, logfc_per_year=coefficient, direction="up" if coefficient > 0 else "down", confidence_tier="high_confidence", age_trend_image=f"aging_ncrna/test/{key}_age.png", correlation_histogram_image=f"aging_ncrna/test/{key}_correlation.png", source_release="test")
        cls.first = make("a", "CD14 monocyte", "XIST", .00001)
        cls.sibling = make("b", "Whole_PBMC", "XIST", .02, -.2)
        cls.empty = make("c", "Naive B cell", "TTTY14", .04)
        cls.excluded = make("d", "Other", "EXCLUDED", .1)
        NcRNAPartnerGene.objects.bulk_create([NcRNAPartnerGene(candidate=cls.first, mrna_gene=f"PARTNER_{n:03}", rank=n, spearman_r=-.5 if n==1 else .4) for n in range(1, 61)])
        NcRNAPartnerGene.objects.create(candidate=cls.sibling, mrna_gene="SIBLING_ONLY", rank=1, spearman_r=.2)
        NcRNAEnrichmentTerm.objects.bulk_create([NcRNAEnrichmentTerm(candidate=cls.first, database="GO_BP", term_id=f"GO:{n:07}", description=f"Selected process {n}", gene_ratio="1/200", background_ratio="1/1000", p_value=.01, p_adjust=.1, q_value=None, gene_ids="1234", gene_count=1, significant_fdr025=True) for n in range(1, 31)])
        NcRNAEnrichmentTerm.objects.create(candidate=cls.first, database="KEGG", term_id="hsaTEST", description="Unreported pathway", gene_ratio="1/200", background_ratio="1/1000", p_value=.1, p_adjust=.25, gene_ids="5678", gene_count=1, significant_fdr025=False)
        NcRNAEnrichmentTerm.objects.create(candidate=cls.sibling, database="GO_BP", term_id="GO:SIBLING", description="Sibling result", gene_ratio="1/200", background_ratio="1/1000", p_value=.01, p_adjust=.1, gene_ids="5555", gene_count=1, significant_fdr025=True)

    def detail(self, candidate=None):
        return reverse("aging_candidate_detail", args=[(candidate or self.first).candidate_key])

    def test_list_filters_by_gene_unit_and_direction_without_merging_gene(self):
        response = self.client.get(reverse("aging_candidates"), {"q": "XIST"})
        self.assertEqual(response.status_code, 200)
        self.assertEqual(len(response.context["candidates"]), 2)
        response = self.client.get(reverse("aging_candidates"), {"q": "XIST", "unit": "Whole_PBMC", "direction": "down"})
        self.assertEqual([x.pk for x in response.context["candidates"]], [self.sibling.pk])
        self.assertNotContains(response, "EXCLUDED")

    def test_detail_is_scoped_to_one_candidate_and_uses_correct_threshold(self):
        response = self.client.get(self.detail())
        self.assertEqual(response.context["partners"].paginator.count, 60)
        self.assertEqual(response.context["terms"].paginator.count, 30)
        self.assertContains(response, "PARTNER_001")
        self.assertNotContains(response, "SIBLING_ONLY")
        self.assertNotContains(response, "Sibling result")
        self.assertNotContains(response, "Unreported pathway")
        self.assertContains(response, "1e-05")
        self.assertContains(response, "aging_ncrna/test/a_age.png")

    def test_all_terms_and_database_filter_include_boundary_term(self):
        response = self.client.get(self.detail(), {"significance": "all", "database": "KEGG"})
        self.assertEqual(response.context["terms"].paginator.count, 1)
        self.assertContains(response, "Unreported pathway")

    def test_partner_and_term_pagination_preserve_filter_query(self):
        response = self.client.get(self.detail(), {"partner_page": 2, "term_page": 2, "term_q": "Selected", "database": "GO_BP", "significance": "all"})
        self.assertEqual(response.context["partners"].number, 2)
        self.assertEqual(response.context["terms"].number, 2)
        self.assertContains(response, "PARTNER_026")
        self.assertNotContains(response, "PARTNER_001")
        self.assertIn("term_q=Selected", response.context["partner_next"])
        self.assertIn("database=GO_BP", response.context["partner_next"])

    def test_csv_download_matches_filters_and_preserves_negative_correlation(self):
        response = self.client.get(reverse("candidate_partners_csv", args=[self.first.candidate_key]), {"partner_q": "PARTNER_001"})
        self.assertEqual(response.status_code, 200)
        data = list(csv.DictReader(io.StringIO(response.content.decode("utf-8-sig"))))
        self.assertEqual(len(data), 1)
        self.assertEqual(float(data[0]["spearman_r"]), -.5)
        response = self.client.get(reverse("candidate_terms_csv", args=[self.first.candidate_key]), {"significance": "all", "database": "KEGG"})
        data = list(csv.DictReader(io.StringIO(response.content.decode("utf-8-sig"))))
        self.assertEqual([row["term_id"] for row in data], ["hsaTEST"])

    def test_empty_results_and_invalid_pages_do_not_error(self):
        response = self.client.get(self.detail(self.empty), {"partner_page": "invalid", "term_page": "999999999"})
        self.assertEqual(response.status_code, 200)
        self.assertContains(response, "No terms match these filters.")
        self.assertContains(response, "No partner genes match this search.")

    def test_unknown_or_out_of_scope_candidate_is_404(self):
        self.assertEqual(self.client.get(reverse("aging_candidate_detail", args=["missing"])).status_code, 404)
        self.assertEqual(self.client.get(self.detail(self.excluded)).status_code, 404)

    def test_legacy_trend_route_redirects_to_current_candidates(self):
        self.assertRedirects(self.client.get(reverse("enrichment")), reverse("aging_candidates"))

    def test_search_input_is_escaped(self):
        response = self.client.get(reverse("aging_candidates"), {"q": '<script>alert("x")</script>'})
        self.assertNotContains(response, '<script>alert("x")</script>')
        self.assertContains(response, "&lt;script&gt;")
