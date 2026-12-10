# Data root (original workspace with the rds files and results/) is set by the AGENCRNA_ROOT environment variable; see configs/paths.example.env
PROJECT_ROOT <- Sys.getenv("AGENCRNA_ROOT")
if (!nzchar(PROJECT_ROOT)) stop("Please set the AGENCRNA_ROOT environment variable first")

a <- read.csv(file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/AB_pathway_agreement/Naive_B_cell_GO_A.csv"))
b <- read.csv(file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/AB_pathway_agreement/Naive_B_cell_GO_B.csv"))
sigA <- a[a$p.adjust < 0.1, ]
sigB <- b[b$p.adjust < 0.1, ]
common <- intersect(sigA$ID, sigB$ID)
cat("Number of overlapping GO terms:", length(common), "\n\n")
merged <- merge(sigA[sigA$ID %in% common, c("ID","Description","p.adjust","Count","geneID")],
                 sigB[sigB$ID %in% common, c("ID","Description","p.adjust","Count","geneID")],
                 by=c("ID","Description"), suffixes=c("_A","_B"))
merged <- merged[order(merged$p.adjust_A),]
write.csv(merged, file.path(PROJECT_ROOT, "rerun/09_aging_ncRNA/results/AB_pathway_agreement/Naive_B_cell_overlap_terms_detail.csv"), row.names=FALSE)
print(merged[, c("ID","Description","p.adjust_A","Count_A","p.adjust_B","Count_B")], row.names=FALSE)
