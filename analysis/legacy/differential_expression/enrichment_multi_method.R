

#   Environment RC1
# Load required packages -------------------------------------------------------------
library(Seurat)        # single-cell analysis
library(clusterProfiler) # enrichment analysis
library(org.Hs.eg.db)  # human gene database
library(biomaRt)    
library(dplyr)

# Differential expression analysis -----------------------------------------------------------

# 1. Manually extract the target differentially expressed non-coding RNA genes and convert gene IDs (SYMBOL/ENSEMBL to ENTREZID) ---------------------------

# Read the target gene list (Ensembl IDs)
# target_ensembl <- readLines("/root/union2/cellmarker/B/mubiaogene.txt")
# Extract the target genes
python3 -c "import csv; print(','.join(['\"{}\"'.format(row['gene']) for row in csv.DictReader(open('filename')) if row['ncRNA'] == 'MIR503HG']))"

target_ensembl <- c("ENSG00000235271","ENSG00000279617","ENSG00000284735","ENSG00000235021","ENSG00000266527","RN7SL521P","ADAMTS7","LRRC74B","SHLD2P3",
                    "ANKRD65","ENSG00000289216","ENSG00000236572","ENSG00000230637","ENSG00000271427","DIO1","RN7SL827P","ENSG00000270956","ENSG00000279742",
                    "RPL29P14","ENSG00000251330","METTL21C","TMEM121B","GRM5","DCST1-AS1","POTEKP","CAP1P2","ENSG00000285502","RPS3AP11","ENSG00000218048",
                    "ENSG00000285741","ENSG00000280441","GLI3","FAHD2A.1","FCGR1BP","MTCO1P11","KCNAB1","ENSG00000254373","ENSG00000268027","HNRNPUL2",
                    "CLDN2","SNRPGP5","ENSG00000226918","WNT3A","ENSG00000230199","ENSG00000273007","ENSG00000269110","TUBB3","MME-AS1","YWHABP2",
                    "BTBD18","ENSG00000287979","ATG12P1","LUNAR1","CNOT3.1","ENSG00000254222","HTR2C","LARP4B-DT","MRC2","ENSG00000272084","DNAJC19P5",
                    "ENSG00000260121","ENSG00000276564","RPS17P5","ENSG00000251185","SLC8A1-AS1","ENSG00000231760","ENSG00000266928","ENSG00000226706",
                    "MME","RTKN","ANGPTL7","ENSG00000237359","PCYT1B","LINC00506","ENSG00000257298","DOK7","PEAR1","ENSG00000235806","ENSG00000273302",
                    "DDX55P1","NCAPGP1","ENSG00000285736","ENSG00000262514","RN7SL827P","LDHAP3","ENSG00000285269","ENSG00000273628","ENSG00000254631",
                    "CLEC2L","LINC01269","RPL12P10","A4GALT","MAPK8IP1P1.1","ENSG00000290023","ENSG00000275228","HLA-DQA1.5","TMEM42.1","PRKG1-AS1",
                    "ENSG00000251391","ENSG00000229312","MTCL1","RET","GNL1.5","TACSTD2","IFNAR2-IL10RB","ENSG00000286338","ELP5.1","ESRRB","ENSG00000245869",
                    "ETV1","ENSG00000277782","NTM","EMP2P1","ENSG00000287917","C3orf86P","ENSG00000261864","Y-RNA.666","LINC01591","RPL21P69",
                    "ENSG00000280011","ENSG00000269954","ARMC10P1","ENSG00000260733","ENSG00000259659","ENSG00000224016","MAP2","SGK2","ENSG00000225187",
                    "NAV3","ENSG00000287626","ZNF780B.1","ENSG00000260920","ENSG00000231024","TMPRSS11CP","EDA2R","NKAPP1","LRRC9","TOMM20L","SERPINE3",
                    "FKBP6","ZNF473CR","Metazoa-SRP.97","C10orf90","ENSG00000216548","RPL7P26","RAB43P1","ENSG00000273367","FAM81A","OR7E38P","TMEM256.1",
                    "ITPR2-AS1","ENSG00000277675","MT-TD","ENSG00000287789","ENSG00000226438","ZNF217-AS1","TLR6","USP46-DT","RGS17","MGC16275",
                    "ENSG00000290065","ESRP2","FRAS1","PLCH1","ENSG00000235837","EXTL3-AS1","MTAPP2","RNVU1-7","TRBJ1-6","ENSG00000275854","GNA14",
                    "ENSG00000288849","RCOR2","B3GAT1-DT","ENSG00000286802","VWCE","ENSG00000245768","ENSG00000280244","PXDN","MAN2A1-DT","B4GALNT4",
                    "ENSG00000254988","ENSG00000256947","ENSG00000288832","C15orf62","RNF128","ITPR1-DT","ENSG00000260894","RPS26P13","ENSG00000203325",
                    "DNAJA3","NOL3","WDR62","BAIAP2-DT","TRBV25-1.1","ENSG00000289997","MARF1.1","ENSG00000289296","ENSG00000267152","NRN1","UBE2E2-DT",
                    "ENOX1","ENSG00000272908","ENSG00000289514","ENSG00000273797","LINC00469","LINC02285","MME-AS1","ENSG00000269867","ENSG00000258843",
                    "MCPH1-AS1.1","TRGV11","BOK","ENSG00000267601","TNF.4","SEMA3B","ENSG00000289993","NR1I2","ENSG00000234584","ABRA","TTLL8","SLC25A10",
                    "ENSG00000257086","ENSG00000289504","MTDHP3","ENSG00000264044","ENSG00000285572","SYNM-AS1","TMEM256.1","GPS2","ENSG00000248994",
                    "RPL21P45","ENSG00000254595","THOC7-AS1","HHAT","HYOU1.1","CHD5","RN7SL239P","ENSG00000267048","PSMA6P2","ENSG00000271996",
                    "ENSG00000286591","ENSG00000248646","ENSG00000281772","ENSG00000292171","ENSG00000230637","OFD1P17","NXPE1","LPAL2","ENSG00000287390"
                    )


# Select the Ensembl human dataset (usually the latest version)
ensembl <- useMart("ensembl", dataset = "hsapiens_gene_ensembl")

# Extract items in the original list that are clearly ENSEMBL IDs (starting with ENSG)
ensembl_ids <- grep("^ENSG", target_ensembl, value = TRUE)

# Extract gene symbols (items not starting with ENSG)
gene_symbols <- setdiff(target_ensembl, ensembl_ids)
# Output: gene_symbols contains "RN7SL521P", "LRRC74B", "DIO1", etc.

# Batch query with the getBM function
symbol_to_ensembl <- getBM(
  attributes = c("hgnc_symbol", "ensembl_gene_id"), 
  filters = "hgnc_symbol", 
  values = gene_symbols, 
  mart = ensembl
)

# Merge the original ENSEMBL IDs with the converted results
final_ensembl <- unique(c(
  ensembl_ids, 
  symbol_to_ensembl$ensembl_gene_id
))



# Convert the target gene IDs
target_id_map <- bitr(final_ensembl,
                      fromType = "ENSEMBL",
                      toType = c("ENTREZID", "SYMBOL"),
                      OrgDb = org.Hs.eg.db)


# 2. Prepare the background genes, i.e. all genes detected in the analysis
# Create the background genes

seurat_obj <- readRDS("/root/union2/tezheng/objzhushiwanbi_geneanno1_50new11.rds")
#############################################################################################################################
cd4_cells <- subset(seurat_obj, subset = celltype2 == "CD4+ T cell")

# Select the Ensembl human dataset (usually the latest version)
ensembl <- useMart("ensembl", dataset = "hsapiens_gene_ensembl")

# Extract the current gene names (may mix ENSG IDs and symbols)
original_genes <- rownames(cd4_cells[["RNA"]])

# Separate existing ENSEMBL IDs from gene symbols that need conversion
ensembl_ids <- grep("^ENSG", original_genes, value = TRUE)  # identify IDs starting with ENSG
symbols_to_convert <- setdiff(original_genes, ensembl_ids)  # the rest are symbols to be converted

# Batch conversion with getBM (up to 50,000 queries allowed)
symbol_mapping <- getBM(
  attributes = c("hgnc_symbol", "ensembl_gene_id"),
  filters = "hgnc_symbol",
  values = symbols_to_convert,
  mart = ensembl
)

# Merge existing ENSG IDs with the conversion results
converted_ensembl <- c(
  ensembl_ids,
  symbol_mapping$ensembl_gene_id
)

# Remove duplicates and sort
final_ensembl <- unique(converted_ensembl)

# Save as a TXT file
write.table(final_ensembl, 
            file = "/root/union2/xianzhugene/CD4/background_genes_CD4.txt",
            row.names = FALSE,
            col.names = FALSE,
            quote = FALSE,
            sep = "\n")




####################################################################################################################################################
# Once created, the background genes can be used directly

# Convert the background gene IDs (watch for duplicates and missing values)
background_ensembl <- readLines("/root/union2/cellmarker/B/B_cell_ENSG_ids.txt")

background_ensembl <- readLines("/root/union2/xianzhugene/CD4/background_genes_CD4.txt")

bg_id_map <- bitr(background_ensembl,
                  fromType = "ENSEMBL",
                  toType = c("ENTREZID", "SYMBOL"),
                  OrgDb = org.Hs.eg.db)

# Correctly extract the ENTREZID column and convert it to a character vector
background_entrez <- as.character(bg_id_map$ENTREZID)

# Remove duplicates and NA values (critical!)
background_entrez <- unique(background_entrez[!is.na(background_entrez)])

#############################################################################################################################
# Step 3: GO enrichment analysis, including BP,MF,CC -------------------------------------------------------
go_enrich_BP <- enrichGO(
  gene          = target_id_map$ENTREZID,  # target gene Entrez IDs
  universe      = background_entrez,               # background gene Entrez IDs
  OrgDb         = org.Hs.eg.db,
  ont           = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff  = 0.05,
  qvalueCutoff  = 0.2,
  readable      = TRUE                     # show Symbols in the results
)

# View a brief summary of the results
head(go_enrich_BP@result, 100)

# Save as CSV
write.csv(go_enrich_BP@result, "/root/union2/xianzhugene/CD4/GO_enrich_results_upinold_BP.csv", row.names = FALSE)
saveRDS(go_enrich_BP,"/root/union2/xianzhugene/CD4/Go_enrich_upinold_BP.rds")

go_enrich_MF <- enrichGO(
  gene          = target_id_map$ENTREZID,  # target gene Entrez IDs
  universe      = background_entrez,               # background gene Entrez IDs
  OrgDb         = org.Hs.eg.db,
  ont           = "MF",
  pAdjustMethod = "BH",
  pvalueCutoff  = 0.05,
  qvalueCutoff  = 0.2,
  readable      = TRUE                     # show Symbols in the results
)

# View a brief summary of the results
head(go_enrich_MF@result, 100)

# Save as CSV
write.csv(go_enrich_MF@result, "/root/union2/xianzhugene/CD4/GO_enrich_upinold_MF.csv", row.names = FALSE)
saveRDS(go_enrich_MF,"/root/union2/xianzhugene/CD4/Go_enrich_upinold_MF.rds")

go_enrich_CC <- enrichGO(
  gene          = target_id_map$ENTREZID,  # target gene Entrez IDs
  universe      = background_entrez,               # background gene Entrez IDs
  OrgDb         = org.Hs.eg.db,
  ont           = "CC",
  pAdjustMethod = "BH",
  pvalueCutoff  = 0.05,
  qvalueCutoff  = 0.2,
  readable      = TRUE                     # show Symbols in the results
)

# View results
head(go_enrich_CC@result, 100)

# Save as CSV
write.csv(go_enrich_CC@result, "/root/union2/xianzhugene/CD4/GO_enrich_results_upinold_CC.csv", row.names = FALSE)
saveRDS(go_enrich_CC,"/root/union2/xianzhugene/CD4/Go_enrich_upinold_CC.rds")



# Step 4: Result processing and saving ----------------------------------------------------

###########################################################################################################################################
# KEGG only needs a different function
kegg_enrich <- enrichKEGG(
  gene          = target_id_map$ENTREZID,
  universe      = background_entrez,  # Important: the background genes must be specified explicitly
  organism      = "hsa",              # human
  pvalueCutoff  = 0.05,
  pAdjustMethod = "BH",
  qvalueCutoff  = 0.2
)

# View a brief summary of the results
head(kegg_enrich@result, 100)


saveRDS(kegg_enrich,"/root/union2/xianzhugene/CD4/kegg_enrich_upinold.rds")

write.csv(kegg_enrich@result, "/root/union2/xianzhugene/CD4/KEGG_enrich_results_upinold.csv", row.names = FALSE)






########################################################################################################################################################
########################################################################################################################################################
########################################################################################################################################################
# GO+KEGG data interpretation

go_enrich_BP <- readRDS("/root/union2/xianzhugene/CD4/CD4_go_enrich_MIR503HG_BP.rds")

go_enrich_MF <- readRDS("/root/union2/xianzhugene/CD4/CD4_go_enrich_MIR503HG_MF.rds")

go_enrich_CC <- readRDS("/root/union2/xianzhugene/CD4/CD4_go_enrich_MIR503HG_CC.rds")

kegg_enrich <- readRDS("/root/union2/xianzhugene/CD4/kegg_enrich_CD4.rds")

########################################################################################################################################################
# Filter GO results
significant_terms <- go_enrich_CC@result %>%
  filter(
    p.adjust < 0.45,    # Stricter threshold (standard commonly used in biology) go 0.1    
    Count >= 2,         # avoid false positives from low Count
  ) %>%
  mutate(
    GeneRatio = as.numeric(sub("/.*", "", GeneRatio)) / 
      as.numeric(sub(".*/", "", GeneRatio)),
    BgRatio = as.numeric(sub("/.*", "", BgRatio)) / 
      as.numeric(sub(".*/", "", BgRatio)),
    FoldEnrichment = GeneRatio / BgRatio # more accurate calculation of fold enrichment
  ) %>%
  arrange(p.adjust, desc(FoldEnrichment))

nrow(significant_terms)

# Save the significant GO results as CSV for visual inspection
write.csv(significant_terms, "/root/union2/xianzhugene/CD4/enrich/upinold_BP_GO_enrich_top.csv", row.names = FALSE)

# Save the significant GO results as CSV for visual inspection
write.csv(significant_terms, "/root/union2/xianzhugene/CD4/enrich/upinold_MF_GO_enrich_top.csv", row.names = FALSE)

# Save the significant GO results as CSV for visual inspection
write.csv(significant_terms, "/root/union2/xianzhugene/CD4/enrich/upinold_CC_GO_enrich_top.csv", row.names = FALSE)



library(ggplot2)

# Generate labels containing the full GO ID ----------------------------------------------------
significant_terms$FullLabel <- paste0(
  significant_terms$ID,       # original GO ID (e.g. GO:2000300)
  " - ", 
  gsub("regulation of |positive |negative ", "", significant_terms$Description)  # simplify the description
)
  

# Revised visualization code ----------------------------------------------------------
ggplot(significant_terms, 
       aes(x = FoldEnrichment, 
           y = reorder(FullLabel, FoldEnrichment))) +
  
  # Bar layer: color mapping changed to the raw p-value
  geom_col(aes(fill = p.adjust),  # key change: use p.adjust directly
           width = 0.7, 
           color = "black", 
           linewidth = 0.3) +
  
  # Label layer: show gene count, fold enrichment, and raw p-value
  geom_text(aes(label = sprintf("n=%-2d\np=%.1e", Count, p.adjust)),  # displayed in scientific notation
            hjust = -0.1, 
            size = 2.8, 
            color = "darkred") +
  
  # Color scale adjustment: red indicates low p-values (significant), gray indicates high p-values
  scale_fill_gradient(
    low = "#d73027",    # dark red for significant terms
    high = "#f0f0f0",   # light gray for non-significant terms
    trans = "reverse",  # reverse the color mapping direction
    name = "Adjusted p-value",
    breaks = c(0.05, 0.1),  # mark commonly used thresholds
    labels = function(x) format(x, scientific = TRUE)  # scientific notation labels
  ) +
  
  # Axes and titles--  Molecular Function              Biological Process           Cellular Component
  labs(x = "Fold Enrichment", 
       y = "", 
       title = "GO CC Enrichment") +
  
  # Theme refinement
  theme_minimal(base_size = 12) +
  theme(
    axis.text.y = element_text(face = "bold", color = "black", size = 9),
    panel.grid.major.x = element_line(color = "grey90"),
    legend.position.inside = c(0.88, 0.15), # new syntax (recommended)
    legend.key.height = unit(1.2, "cm"),  # increase the legend height
    plot.margin = margin(r = 4, unit = "cm")  # right margin to prevent labels from being truncated
  ) +
  
  # Axis range control
  coord_cartesian(xlim = c(0, max(significant_terms$FoldEnrichment)*1.15))




########################################################################################################################################################
# Filter KEGG results
# 1.  Filter the enrichment results and sort by degree of enrichment
significant_terms <- kegg_enrich@result %>%
  filter(
    p.adjust < 0.45,    # Stricter threshold (standard commonly used in biology) go 0.1    kegg 0.15
    Count >= 2,         # avoid false positives from low Count
  ) %>%
  mutate(
    GeneRatio = as.numeric(sub("/.*", "", GeneRatio)) / 
      as.numeric(sub(".*/", "", GeneRatio)),
    BgRatio = as.numeric(sub("/.*", "", BgRatio)) / 
      as.numeric(sub(".*/", "", BgRatio)),
    FoldEnrichment = GeneRatio / BgRatio # more accurate calculation of fold enrichment
  ) %>%
  arrange(p.adjust, desc(FoldEnrichment))
nrow(significant_terms)

# Save the significant GO results as CSV for visual inspection
write.csv(significant_terms, "/root/union2/xianzhugene/CD4/enrich/upinold_KEGG_enrich_top.csv", row.names = FALSE)

# Alternative: generate labels containing the full KEGG ID ----------------------------------------------------
significant_terms$FullLabel <- paste0(
  significant_terms$ID,       # original GO ID (e.g. GO:2000300)
  " - ", 
  significant_terms$Description
)


# Revised visualization code ----------------------------------------------------------
ggplot(significant_terms, 
       aes(x = FoldEnrichment, 
           y = reorder(FullLabel, FoldEnrichment))) +
  
  # Bar layer: color mapping changed to the raw p-value
  geom_col(aes(fill = p.adjust),  # key change: use p.adjust directly
           width = 0.7, 
           color = "black", 
           linewidth = 0.3) +
  
  # Label layer: show gene count, fold enrichment, and raw p-value
  geom_text(aes(label = sprintf("n=%-2d\np=%.1e", Count, p.adjust)),  # displayed in scientific notation
            hjust = -0.1, 
            size = 2.8, 
            color = "darkred") +
  
  # Color scale adjustment: red indicates low p-values (significant), gray indicates high p-values
  scale_fill_gradient(
    low = "#d73027",    # dark red for significant terms
    high = "#f0f0f0",   # light gray for non-significant terms
    trans = "reverse",  # reverse the color mapping direction
    name = "Adjusted p-value",
    breaks = c(0.05, 0.1),  # mark commonly used thresholds
    labels = function(x) format(x, scientific = TRUE)  # scientific notation labels
  ) +
  
  # Axes and titles
  labs(x = "Fold Enrichment", 
       y = "", 
       title = "KEGG Enrichment") +
  
  # Theme refinement
  theme_minimal(base_size = 12) +
  theme(
    axis.text.y = element_text(face = "bold", color = "black", size = 9),
    panel.grid.major.x = element_line(color = "grey90"),
    legend.position = c(0.88, 0.15),  # move the legend to the right
    legend.key.height = unit(1.2, "cm"),  # increase the legend height
    plot.margin = margin(r = 4, unit = "cm")  # right margin to prevent labels from being truncated
  ) +
  
  # Axis range control
  coord_cartesian(xlim = c(0, max(significant_terms$FoldEnrichment)*1.15))






# Save as CSV
write.csv(top_terms, "/root/union2/xianzhugene/CD4/CD4_GO_enrich_top_MIR503HG_BP.csv", row.names = FALSE)



# View a brief summary of the results
head(go_enrich_BP@result, 100)


# View all results
print(as.data.frame(go_enrich_BP@result), 
      na.print = "NA",  # explicitly define how NA is displayed
      max = 1e6)        # show all rows
# View all results
print(as.data.frame(go_enrich_MF@result), 
      na.print = "NA",  # explicitly define how NA is displayed
      max = 1e6)        # show all rows
# View all results
print(as.data.frame(go_enrich_CC@result), 
      na.print = "NA",  # explicitly define how NA is displayed
      max = 1e6)        # show all rows


# View all results
print(as.data.frame(kegg_enrich@result), 
      na.print = "NA",  # explicitly define how NA is displayed
      max = 1e6)        # show all rows

































































