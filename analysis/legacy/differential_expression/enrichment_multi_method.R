

#   环境RC1
# 加载必要包 -------------------------------------------------------------
library(Seurat)        # 单细胞分析
library(clusterProfiler) # 富集分析
library(org.Hs.eg.db)  # 人类基因数据库
library(biomaRt)    
library(dplyr)

# 差异表达分析 -----------------------------------------------------------

# 1. 手动提取差异表达的目标非编码RNA基因，基因ID转换（SYMBOL/ENSEMBL → ENTREZID）---------------------------

# 读取目标基因列表（Ensembl ID）
# target_ensembl <- readLines("/root/union2/cellmarker/B/mubiaogene.txt")
# 提取目标基因
python3 -c "import csv; print(','.join(['\"{}\"'.format(row['gene']) for row in csv.DictReader(open('文件名')) if row['ncRNA'] == 'MIR503HG']))"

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


# 选择Ensembl人类数据集（通常使用最新版本）
ensembl <- useMart("ensembl", dataset = "hsapiens_gene_ensembl")

# 提取原始列表中明显是ENSEMBL ID的项（以ENSG开头）
ensembl_ids <- grep("^ENSG", target_ensembl, value = TRUE)

# 提取基因符号（非ENSG开头的项）
gene_symbols <- setdiff(target_ensembl, ensembl_ids)
# 输出：gene_symbols包含 "RN7SL521P", "LRRC74B", "DIO1" 等

# 使用getBM函数批量查询
symbol_to_ensembl <- getBM(
  attributes = c("hgnc_symbol", "ensembl_gene_id"), 
  filters = "hgnc_symbol", 
  values = gene_symbols, 
  mart = ensembl
)

# 合并原始ENSEMBL ID和转换后的结果
final_ensembl <- unique(c(
  ensembl_ids, 
  symbol_to_ensembl$ensembl_gene_id
))



# 转换目标基因ID
target_id_map <- bitr(final_ensembl,
                      fromType = "ENSEMBL",
                      toType = c("ENTREZID", "SYMBOL"),
                      OrgDb = org.Hs.eg.db)


# 2. 准备背景基因，这是分析出来的全部基因
# 制作背景基因

seurat_obj <- readRDS("/root/union2/tezheng/objzhushiwanbi_geneanno1_50new11.rds")
#############################################################################################################################
cd4_cells <- subset(seurat_obj, subset = celltype2 == "CD4+ T cell")

# 选择Ensembl人类数据集（通常使用最新版本）
ensembl <- useMart("ensembl", dataset = "hsapiens_gene_ensembl")

# 提取当前基因名（可能混合ENSG ID和符号）
original_genes <- rownames(cd4_cells[["RNA"]])

# 分离已有ENSEMBL ID和需要转换的基因符号
ensembl_ids <- grep("^ENSG", original_genes, value = TRUE)  # 识别ENSG开头的ID
symbols_to_convert <- setdiff(original_genes, ensembl_ids)  # 剩余为待转换符号

# 使用getBM进行批量转换（最多允许5万次查询）
symbol_mapping <- getBM(
  attributes = c("hgnc_symbol", "ensembl_gene_id"),
  filters = "hgnc_symbol",
  values = symbols_to_convert,
  mart = ensembl
)

# 合并已有ENSG ID和转换结果
converted_ensembl <- c(
  ensembl_ids,
  symbol_mapping$ensembl_gene_id
)

# 去重并排序
final_ensembl <- unique(converted_ensembl)

# 保存为TXT文件
write.table(final_ensembl, 
            file = "/root/union2/xianzhugene/CD4/background_genes_CD4.txt",
            row.names = FALSE,
            col.names = FALSE,
            quote = FALSE,
            sep = "\n")




####################################################################################################################################################
# 制作好之后可以直接使用背景基因

# 转换背景基因ID（注意处理重复和缺失）
background_ensembl <- readLines("/root/union2/cellmarker/B/B_cell_ENSG_ids.txt")

background_ensembl <- readLines("/root/union2/xianzhugene/CD4/background_genes_CD4.txt")

bg_id_map <- bitr(background_ensembl,
                  fromType = "ENSEMBL",
                  toType = c("ENTREZID", "SYMBOL"),
                  OrgDb = org.Hs.eg.db)

# 正确提取ENTREZID列并转为字符向量
background_entrez <- as.character(bg_id_map$ENTREZID)

# 去重并移除NA值（关键！）
background_entrez <- unique(background_entrez[!is.na(background_entrez)])

#############################################################################################################################
# 步骤3：GO富集分析，包括BP,MF,CC -------------------------------------------------------
go_enrich_BP <- enrichGO(
  gene          = target_id_map$ENTREZID,  # 目标基因Entrez ID
  universe      = background_entrez,               # 背景基因Entrez ID
  OrgDb         = org.Hs.eg.db,
  ont           = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff  = 0.05,
  qvalueCutoff  = 0.2,
  readable      = TRUE                     # 结果中显示Symbol
)

# 查看简要结果
head(go_enrich_BP@result, 100)

# 保存为CSV
write.csv(go_enrich_BP@result, "/root/union2/xianzhugene/CD4/GO_enrich_results_upinold_BP.csv", row.names = FALSE)
saveRDS(go_enrich_BP,"/root/union2/xianzhugene/CD4/Go_enrich_upinold_BP.rds")

go_enrich_MF <- enrichGO(
  gene          = target_id_map$ENTREZID,  # 目标基因Entrez ID
  universe      = background_entrez,               # 背景基因Entrez ID
  OrgDb         = org.Hs.eg.db,
  ont           = "MF",
  pAdjustMethod = "BH",
  pvalueCutoff  = 0.05,
  qvalueCutoff  = 0.2,
  readable      = TRUE                     # 结果中显示Symbol
)

# 查看简要结果
head(go_enrich_MF@result, 100)

# 保存为CSV
write.csv(go_enrich_MF@result, "/root/union2/xianzhugene/CD4/GO_enrich_upinold_MF.csv", row.names = FALSE)
saveRDS(go_enrich_MF,"/root/union2/xianzhugene/CD4/Go_enrich_upinold_MF.rds")

go_enrich_CC <- enrichGO(
  gene          = target_id_map$ENTREZID,  # 目标基因Entrez ID
  universe      = background_entrez,               # 背景基因Entrez ID
  OrgDb         = org.Hs.eg.db,
  ont           = "CC",
  pAdjustMethod = "BH",
  pvalueCutoff  = 0.05,
  qvalueCutoff  = 0.2,
  readable      = TRUE                     # 结果中显示Symbol
)

# 查看结果
head(go_enrich_CC@result, 100)

# 保存为CSV
write.csv(go_enrich_CC@result, "/root/union2/xianzhugene/CD4/GO_enrich_results_upinold_CC.csv", row.names = FALSE)
saveRDS(go_enrich_CC,"/root/union2/xianzhugene/CD4/Go_enrich_upinold_CC.rds")



# 步骤4：结果处理与保存 ----------------------------------------------------

###########################################################################################################################################
# KEGG 只需要换一个函数
kegg_enrich <- enrichKEGG(
  gene          = target_id_map$ENTREZID,
  universe      = background_entrez,  # 重要：需明确指定背景基因
  organism      = "hsa",              # 人类
  pvalueCutoff  = 0.05,
  pAdjustMethod = "BH",
  qvalueCutoff  = 0.2
)

# 查看简要结果
head(kegg_enrich@result, 100)


saveRDS(kegg_enrich,"/root/union2/xianzhugene/CD4/kegg_enrich_upinold.rds")

write.csv(kegg_enrich@result, "/root/union2/xianzhugene/CD4/KEGG_enrich_results_upinold.csv", row.names = FALSE)






########################################################################################################################################################
########################################################################################################################################################
########################################################################################################################################################
# GO+KEGG数据解读

go_enrich_BP <- readRDS("/root/union2/xianzhugene/CD4/CD4_go_enrich_MIR503HG_BP.rds")

go_enrich_MF <- readRDS("/root/union2/xianzhugene/CD4/CD4_go_enrich_MIR503HG_MF.rds")

go_enrich_CC <- readRDS("/root/union2/xianzhugene/CD4/CD4_go_enrich_MIR503HG_CC.rds")

kegg_enrich <- readRDS("/root/union2/xianzhugene/CD4/kegg_enrich_CD4.rds")

########################################################################################################################################################
# 筛选GO
significant_terms <- go_enrich_CC@result %>%
  filter(
    p.adjust < 0.45,    # 更严格的阈值（生物学常用标准）go 0.1    
    Count >= 2,         # 避免低Count的假阳性
  ) %>%
  mutate(
    GeneRatio = as.numeric(sub("/.*", "", GeneRatio)) / 
      as.numeric(sub(".*/", "", GeneRatio)),
    BgRatio = as.numeric(sub("/.*", "", BgRatio)) / 
      as.numeric(sub(".*/", "", BgRatio)),
    FoldEnrichment = GeneRatio / BgRatio # 更准确的富集倍数计算
  ) %>%
  arrange(p.adjust, desc(FoldEnrichment))

nrow(significant_terms)

# 保存GO的显著为CSV，便于目视分析
write.csv(significant_terms, "/root/union2/xianzhugene/CD4/enrich/upinold_BP_GO_enrich_top.csv", row.names = FALSE)

# 保存GO的显著为CSV，便于目视分析
write.csv(significant_terms, "/root/union2/xianzhugene/CD4/enrich/upinold_MF_GO_enrich_top.csv", row.names = FALSE)

# 保存GO的显著为CSV，便于目视分析
write.csv(significant_terms, "/root/union2/xianzhugene/CD4/enrich/upinold_CC_GO_enrich_top.csv", row.names = FALSE)



library(ggplot2)

# 生成包含完整GO ID的标签 ----------------------------------------------------
significant_terms$FullLabel <- paste0(
  significant_terms$ID,       # 原始GO ID（如GO:2000300）
  " - ", 
  gsub("regulation of |positive |negative ", "", significant_terms$Description)  # 简化描述
)
  

# 修改后的可视化代码 ----------------------------------------------------------
ggplot(significant_terms, 
       aes(x = FoldEnrichment, 
           y = reorder(FullLabel, FoldEnrichment))) +
  
  # 柱状图层：颜色映射改为原始p值
  geom_col(aes(fill = p.adjust),  # 关键修改点：直接使用p.adjust
           width = 0.7, 
           color = "black", 
           linewidth = 0.3) +
  
  # 标签层：显示基因数、富集倍数和原始p值
  geom_text(aes(label = sprintf("n=%-2d\np=%.1e", Count, p.adjust)),  # 科学计数法显示
            hjust = -0.1, 
            size = 2.8, 
            color = "darkred") +
  
  # 颜色标度调整：红色表示低p值（显著），灰色表示高p值
  scale_fill_gradient(
    low = "#d73027",    # 显著项深红色
    high = "#f0f0f0",   # 不显著项浅灰色
    trans = "reverse",  # 反转颜色映射方向
    name = "Adjusted p-value",
    breaks = c(0.05, 0.1),  # 标记常用阈值
    labels = function(x) format(x, scientific = TRUE)  # 科学计数法标签
  ) +
  
  # 坐标轴与标题--  Molecular Function              Biological Process           Cellular Component
  labs(x = "Fold Enrichment", 
       y = "", 
       title = "GO CC Enrichment") +
  
  # 主题优化
  theme_minimal(base_size = 12) +
  theme(
    axis.text.y = element_text(face = "bold", color = "black", size = 9),
    panel.grid.major.x = element_line(color = "grey90"),
    legend.position.inside = c(0.88, 0.15), # 新写法（推荐）
    legend.key.height = unit(1.2, "cm"),  # 增加图例高度
    plot.margin = margin(r = 4, unit = "cm")  # 右侧边距防止标签截断
  ) +
  
  # 坐标范围控制
  coord_cartesian(xlim = c(0, max(significant_terms$FoldEnrichment)*1.15))




########################################################################################################################################################
# 筛选KEGG
# 1. 筛选富集分析结果，并按照富集程度排序
significant_terms <- kegg_enrich@result %>%
  filter(
    p.adjust < 0.45,    # 更严格的阈值（生物学常用标准）go 0.1    kegg 0.15
    Count >= 2,         # 避免低Count的假阳性
  ) %>%
  mutate(
    GeneRatio = as.numeric(sub("/.*", "", GeneRatio)) / 
      as.numeric(sub(".*/", "", GeneRatio)),
    BgRatio = as.numeric(sub("/.*", "", BgRatio)) / 
      as.numeric(sub(".*/", "", BgRatio)),
    FoldEnrichment = GeneRatio / BgRatio # 更准确的富集倍数计算
  ) %>%
  arrange(p.adjust, desc(FoldEnrichment))
nrow(significant_terms)

# 保存GO的显著为CSV，便于目视分析
write.csv(significant_terms, "/root/union2/xianzhugene/CD4/enrich/upinold_KEGG_enrich_top.csv", row.names = FALSE)

# 替代：生成包含完整KEGG ID的标签 ----------------------------------------------------
significant_terms$FullLabel <- paste0(
  significant_terms$ID,       # 原始GO ID（如GO:2000300）
  " - ", 
  significant_terms$Description
)


# 修改后的可视化代码 ----------------------------------------------------------
ggplot(significant_terms, 
       aes(x = FoldEnrichment, 
           y = reorder(FullLabel, FoldEnrichment))) +
  
  # 柱状图层：颜色映射改为原始p值
  geom_col(aes(fill = p.adjust),  # 关键修改点：直接使用p.adjust
           width = 0.7, 
           color = "black", 
           linewidth = 0.3) +
  
  # 标签层：显示基因数、富集倍数和原始p值
  geom_text(aes(label = sprintf("n=%-2d\np=%.1e", Count, p.adjust)),  # 科学计数法显示
            hjust = -0.1, 
            size = 2.8, 
            color = "darkred") +
  
  # 颜色标度调整：红色表示低p值（显著），灰色表示高p值
  scale_fill_gradient(
    low = "#d73027",    # 显著项深红色
    high = "#f0f0f0",   # 不显著项浅灰色
    trans = "reverse",  # 反转颜色映射方向
    name = "Adjusted p-value",
    breaks = c(0.05, 0.1),  # 标记常用阈值
    labels = function(x) format(x, scientific = TRUE)  # 科学计数法标签
  ) +
  
  # 坐标轴与标题
  labs(x = "Fold Enrichment", 
       y = "", 
       title = "KEGG Enrichment") +
  
  # 主题优化
  theme_minimal(base_size = 12) +
  theme(
    axis.text.y = element_text(face = "bold", color = "black", size = 9),
    panel.grid.major.x = element_line(color = "grey90"),
    legend.position = c(0.88, 0.15),  # 图例右移
    legend.key.height = unit(1.2, "cm"),  # 增加图例高度
    plot.margin = margin(r = 4, unit = "cm")  # 右侧边距防止标签截断
  ) +
  
  # 坐标范围控制
  coord_cartesian(xlim = c(0, max(significant_terms$FoldEnrichment)*1.15))






# 保存为CSV
write.csv(top_terms, "/root/union2/xianzhugene/CD4/CD4_GO_enrich_top_MIR503HG_BP.csv", row.names = FALSE)



# 查看简要结果
head(go_enrich_BP@result, 100)


# 查看所有结果
print(as.data.frame(go_enrich_BP@result), 
      na.print = "NA",  # 显式定义NA的显示方式
      max = 1e6)        # 显示所有行
# 查看所有结果
print(as.data.frame(go_enrich_MF@result), 
      na.print = "NA",  # 显式定义NA的显示方式
      max = 1e6)        # 显示所有行
# 查看所有结果
print(as.data.frame(go_enrich_CC@result), 
      na.print = "NA",  # 显式定义NA的显示方式
      max = 1e6)        # 显示所有行


# 查看所有结果
print(as.data.frame(kegg_enrich@result), 
      na.print = "NA",  # 显式定义NA的显示方式
      max = 1e6)        # 显示所有行

































































