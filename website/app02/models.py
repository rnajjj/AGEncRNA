from django.db import models


# Seurat project model, storing metadata for Seurat projects
class SingleCellData(models.Model):
    cell_id = models.CharField(primary_key=True, max_length=255)
    cell_type = models.CharField(max_length=50)
    sample_source = models.CharField(max_length=50)
    sample_id = models.CharField(max_length=50)
    personid = models.CharField(max_length=50, default='unknown_person')
    gender = models.CharField(max_length=10)
    age = models.CharField(max_length=10)
    nfeature_rna = models.IntegerField()
    ncount_rna = models.FloatField()
    percent_mt = models.FloatField()
    log10_genes_per_umi = models.FloatField()
    seurat_cluster = models.CharField(max_length=20)
    age_group = models.CharField(max_length=20)
    umap_1 = models.FloatField()
    umap_2 = models.FloatField()

    class Meta:
        db_table = 'single_cell_data'  # specify the MySQL table name
        indexes = [
            models.Index(fields=["personid"], name="cell_person_idx"),
            models.Index(fields=["cell_type"], name="cell_type_idx"),
            models.Index(fields=["sample_source"], name="cell_source_idx"),
        ]

# Differential expression records
class ClusterMarker(models.Model):
    p_val = models.FloatField(verbose_name="p_val")
    avg_log2FC = models.FloatField(verbose_name="avg_log2FC")
    pct1 = models.FloatField(db_column="pct.1", verbose_name="pct.1")  # "pct.1" in the CSV
    pct2 = models.FloatField(db_column="pct.2", verbose_name="pct.2")  # "pct.2" in the CSV
    p_val_adj = models.FloatField(verbose_name="p_val_adj")
    gene = models.CharField(max_length=100, verbose_name="gene")
    cluster = models.CharField(max_length=200, verbose_name="cluster", default='1000')

    class Meta:
        db_table = "processed_cluster_markers"  # Optional: keep consistent with the CSV file name
        indexes = [models.Index(fields=["cluster", "gene"], name="marker_group_gene_idx")]



# Expression matrix - not yet migrated
class Gene(models.Model):
    name = models.CharField(max_length=100, unique=True, db_index=True)

    class Meta:
        db_table = "gene"  # Optional: keep consistent with the CSV file name

class Cell(models.Model):
    cell_id = models.CharField(max_length=100, unique=True, db_index=True)

    class Meta:
        db_table = "cellid"  # Optional: keep consistent with the CSV file name

class Expression(models.Model):
    gene = models.ForeignKey(Gene, on_delete=models.CASCADE, db_index=True)
    cell = models.ForeignKey(Cell, on_delete=models.CASCADE, db_index=True)
    value = models.FloatField()

    class Meta:
        db_table = "expression"  # Optional: keep consistent with the CSV file name
        unique_together = [['gene', 'cell']]


class AgingNcRNACandidate(models.Model):
    candidate_key = models.CharField(max_length=32, unique=True)
    analysis_unit = models.CharField(max_length=128)
    gene = models.CharField(max_length=100, db_index=True)
    ncrna_biotype = models.CharField(max_length=64, db_column="ncRNA_biotype")
    fdr_ncrna_subset = models.FloatField()
    logfc_per_year = models.FloatField()
    direction = models.CharField(max_length=8, choices=[("up", "Up with age"), ("down", "Down with age")])
    confidence_tier = models.CharField(max_length=32, choices=[("high_confidence", "Source FDR < 0.05")])
    age_trend_image = models.CharField(max_length=255)
    correlation_histogram_image = models.CharField(max_length=255)
    source_release = models.CharField(max_length=64, db_index=True)

    class Meta:
        db_table = "aging_ncrna_candidate"
        constraints = [
            models.UniqueConstraint(fields=["analysis_unit", "gene"], name="aging_unit_gene_uniq"),
            models.CheckConstraint(condition=models.Q(fdr_ncrna_subset__gte=0, fdr_ncrna_subset__lte=1), name="aging_fdr_range"),
            models.CheckConstraint(condition=models.Q(direction="up", logfc_per_year__gt=0) | models.Q(direction="down", logfc_per_year__lt=0), name="aging_direction_sign"),
        ]
        indexes = [models.Index(fields=["analysis_unit", "fdr_ncrna_subset"], name="aging_unit_fdr_idx")]


class NcRNAPartnerGene(models.Model):
    candidate = models.ForeignKey(AgingNcRNACandidate, on_delete=models.CASCADE, related_name="partners")
    mrna_gene = models.CharField(max_length=100)
    spearman_r = models.FloatField()
    rank = models.PositiveIntegerField()

    class Meta:
        db_table = "ncrna_partner_gene"
        constraints = [
            models.UniqueConstraint(fields=["candidate", "mrna_gene"], name="ncrna_partner_gene_uniq"),
            models.UniqueConstraint(fields=["candidate", "rank"], name="ncrna_partner_rank_uniq"),
            models.CheckConstraint(condition=models.Q(spearman_r__gte=-1, spearman_r__lte=1), name="ncrna_partner_r_range"),
            models.CheckConstraint(condition=models.Q(rank__gte=1, rank__lte=200), name="ncrna_partner_rank_range"),
        ]


class NcRNAEnrichmentTerm(models.Model):
    candidate = models.ForeignKey(AgingNcRNACandidate, on_delete=models.CASCADE, related_name="enrichment_terms")
    database = models.CharField(max_length=16, choices=[("GO_BP", "GO biological process"), ("KEGG", "KEGG")])
    term_id = models.CharField(max_length=32)
    description = models.TextField()
    gene_ratio = models.CharField(max_length=32)
    background_ratio = models.CharField(max_length=32)
    p_value = models.FloatField()
    p_adjust = models.FloatField()
    q_value = models.FloatField(null=True, blank=True)
    gene_ids = models.TextField()
    gene_count = models.PositiveIntegerField()
    rich_factor = models.FloatField(null=True, blank=True)
    fold_enrichment = models.FloatField(null=True, blank=True)
    z_score = models.FloatField(null=True, blank=True)
    significant_fdr025 = models.BooleanField()

    class Meta:
        db_table = "ncrna_enrichment_term"
        constraints = [
            models.UniqueConstraint(fields=["candidate", "database", "term_id"], name="ncrna_term_identity_uniq"),
            models.CheckConstraint(condition=models.Q(p_value__gte=0, p_value__lte=1, p_adjust__gte=0, p_adjust__lte=1), name="ncrna_term_p_range"),
            models.CheckConstraint(condition=models.Q(q_value__isnull=True) | models.Q(q_value__gte=0, q_value__lte=1), name="ncrna_term_q_range"),
            models.CheckConstraint(condition=models.Q(significant_fdr025=True, p_adjust__lt=0.25) | models.Q(significant_fdr025=False, p_adjust__gte=0.25), name="ncrna_term_report_threshold"),
        ]
        indexes = [models.Index(fields=["candidate", "database", "p_adjust"], name="ncrna_term_lookup_idx")]





