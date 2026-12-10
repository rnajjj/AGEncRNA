#################### 0. Load packages ####################
library(Seurat)

library(SCENIC)
library(GENIE3)
library(AUCell)
library(RcisTarget)
library(data.table)
library(dplyr)

library(future)
library(AnnotationDbi)
library(org.Hs.eg.db)

plan("multicore", workers = 4)

#################### 1. Data preparation ####################
# (1) Read and filter B cells
seurat_obj <- readRDS("/root/union2/tezheng/objzhushiwanbi_geneanno1_50new.rds")
seurat_obj <- subset(seurat_obj, subset = celltype2 == "B cell")

# (2) Extract the expression matrix
exprMat <- GetAssayData(seurat_obj, layer="counts", assay="RNA")

# (3) Force-retain the target non-coding RNAs
target_ncRNA_ENSG <- c(
  "ENSG00000274262", "ENSG00000280441", "ENSG00000278996", "ENSG00000257322",
  "ENSG00000289100", "ENSG00000272256", "ENSG00000272211", "ENSG00000272888",
  "ENSG00000289474", "ENSG00000287351", "ENSG00000293109", "ENSG00000265987",
  "ENSG00000289740", "ENSG00000289380"
)

# Gene filtering with forced retention of target genes
genesKept <- geneFiltering(exprMat, minCountsPerGene=3, minSamples=50)
genesKept <- union(genesKept, intersect(target_ncRNA_ENSG, rownames(exprMat)))
exprMat_filtered <- exprMat[genesKept, ]

# (4) Convert row names to gene symbols
gene_symbols <- mapIds(org.Hs.eg.db, keys=rownames(exprMat_filtered), 
                       column="SYMBOL", keytype="ENSEMBL", multiVals="first")
gene_symbols <- as.character(gene_symbols)
gene_symbols[is.na(gene_symbols)] <- rownames(exprMat_filtered)[is.na(gene_symbols)]
keep_rows <- !duplicated(gene_symbols)
exprMat_filtered <- exprMat_filtered[keep_rows, ]
rownames(exprMat_filtered) <- gene_symbols[keep_rows]

#################### 2. Initialize SCENIC ####################
scenicOptions <- initializeScenic(
  org="hgnc",
  dbDir="cisTarget_databases",
  dbs = c("hg38__refseq-r80__500bp_up_and_100bp_down_tss.mc9nr.feather",
          "hg38__refseq-r80__10kb_up_and_down_tss.mc9nr.feather"),
  datasetTitle="SCENIC_B_cell_ncRNA",
  nCores=4
)

#################### 3. Custom regulators (including non-coding RNAs) ####################
# Get the symbols of the target ncRNAs (must be present in the expression matrix)
target_ncRNA_symbols <- rownames(exprMat_filtered)[rownames(exprMat_filtered) %in% 
                                                     gene_symbols[match(target_ncRNA_ENSG, names(gene_symbols))]]

# Merge into the regulator list
default_TFs <- getDbTfs(scenicOptions)
custom_regulators <- unique(c(default_TFs, target_ncRNA_symbols))

#################### 4. Co-expression network construction ####################
# 4.1 GENIE3 (with non-coding RNAs as regulators)
scenicOptions <- runSCENIC_1_coexNetwork2modules(
  exprMat_filtered,
  scenicOptions,
  genie3Args = list(regulators = custom_regulators)  # key modification
)

# 4.2 Standard motif analysis
scenicOptions <- runSCENIC_2_createRegulons(scenicOptions)

# 4.3 Cell scoring
scenicOptions <- runSCENIC_3_scoreCells(exprMat_filtered, scenicOptions)

#################### 5. Extract the non-coding RNA co-expression network ####################
# Get the raw GENIE3 results
genie3_ll <- getInt(scenicOptions, "genie3ll")

# Extract interactions involving non-coding RNAs
ncRNA_edges <- genie3_ll[TF %in% target_ncRNA_symbols, ]
if(nrow(ncRNA_edges) > 0){
  ncRNA_edges <- data.frame(
    TF = ncRNA_edges$TF,
    target = ncRNA_edges$Target,
    weight = ncRNA_edges$weight
  )
}

# Get SCENIC regulons
regulons <- loadInt(scenicOptions, "regulons")
scenic_edges <- do.call(rbind, lapply(names(regulons), function(tf){
  data.frame(TF=tf, target=regulons[[tf]], weight=1)
}))

# Merge networks
combined_edges <- rbind(
  scenic_edges[, c("TF", "target", "weight")],
  ncRNA_edges[, c("TF", "target", "weight")]
)

#################### 6. Network analysis and visualization ####################
# Build the igraph object
library(igraph)
g <- graph_from_data_frame(combined_edges, directed=TRUE)

# Simplify the network (remove duplicate edges)
g <- simplify(g, edge.attr.comb = "max")

# Compute centrality metrics
degree_values <- degree(g, mode="out")
betweenness_values <- betweenness(g)
hub_genes <- names(sort(degree_values, decreasing=TRUE)[1:10])

# Visualization
plot(g, vertex.size=3, vertex.label=NA, edge.arrow.size=0.3,
     main="Combined Regulatory Network")

# View connections of the non-coding RNAs
ncRNA_connections <- combined_edges[combined_edges$TF %in% target_ncRNA_symbols, ]









































