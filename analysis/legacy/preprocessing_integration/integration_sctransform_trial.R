
# 设置变量特征数量
num_features <- 2000  # 选择2000个变量基因（可调整）

for (i in 1:length(scRNAlist_filtered)) {
  scRNAlist_filtered[[i]] <- SCTransform(
    scRNAlist_filtered[[i]],
    vars.to.regress = c("percent.mt", "nCount_RNA","nFeature_RNA"),  # 回归掉线粒体比例和文库大小
    verbose = FALSE
  )
}

# 选择整合特征
integration_features <- SelectIntegrationFeatures(
  object.list = scRNAlist_filtered,
  nfeatures = num_features  # 使用上面定义的变量特征数量
)

# 准备整合
scRNAlist_filtered <- PrepSCTIntegration(
  object.list = scRNAlist_filtered,
  anchor.features = integration_features
)

# 选择参考样本（可以调整为数据中最具代表性的样本）
reference_samples <- c(1, 2)  # 选择第1和第2个样本作为参考

# 查找整合锚点
anchors <- FindIntegrationAnchors(
  object.list = scRNAlist_filtered,
  normalization.method = "SCT",
  anchor.features = integration_features,
  reference = reference_samples
)

###########################______设置参数的版本
anchors <- FindIntegrationAnchors(
  object.list = scRNAlist_filtered,
  normalization.method = "SCT",
  anchor.features = integration_features,
  reference = reference_samples,
  k.anchor = 90  # 根据需要调整， 默认值为5
)


# 整合数据
integrated_data <- IntegrateData(
  anchorset = anchors,
  normalization.method = "SCT",
  k.weight = 70  # 默认值为100
)

# 设置默认 assay 为 "integrated"
DefaultAssay(integrated_data) <- "integrated"

# PCA 降维————————在这之后似乎应该选择主成分个数
integrated_data <- RunPCA(integrated_data, verbose = FALSE)

ElbowPlot(integrated_data, ndims = 50) 

saveRDS(integrated_data,"/root/union2/SCT/integrated_data_forSCT1_50.rds")

# UMAP 可视化
integrated_data <- RunUMAP(integrated_data, dims = 1:20)

# 聚类
integrated_data <- FindNeighbors(integrated_data, dims = 1:20,k.param = 50)
integrated_data <- FindClusters(integrated_data, resolution = 1)

# 查看结果
DimPlot(integrated_data, reduction = "umap", label = TRUE, group.by = "seurat_clusters")
























