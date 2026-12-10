# 分析流程说明

所有脚本从环境变量 `AGENCRNA_ROOT` 读取数据根目录，输入和输出都在 `$AGENCRNA_ROOT` 下，路径与原工作区布局一致（例如 `rerun/09_aging_ncRNA/results/`）。

起点数据是 `20250106harmony_decompressed.rds`：已完成 QC 过滤、DoubletFinder 去双细胞、合并、NormalizeData/ScaleData/PCA 和 RunHarmony，尚未聚类。

## pipeline/：主流程

| 阶段 | 目录 | 内容 |
|---|---|---|
| 1 | `01_harmony_theta_grid` | 在固定 PCA 上测试一组 Harmony theta，用批次混合程度挑选 theta |
| 2 | `02_clisi_theta_selection` | 用 cLISI 正式评估 theta；目录内 01–17 是在选定 theta 上的预演版完整流程（粗聚类、SingleR、谱系拆分、细聚类、技术簇核查） |
| 3 | `03_coarse_clustering` | 粗聚类结果与 CellTypist L1 逐细胞预测做簇级众数投票 |
| 4 | `04_coarse_annotation` | 粗注释定稿 |
| 5 | `05_lineage_subsetting` | 按谱系拆分对象 |
| 6 | `06_fine_clustering` | 各谱系内细聚类 |
| 7 | `07_fine_annotation` | CellTypist L3 投票，NKT、cDC、TEMRA 等疑难簇核查，AddModuleScore 验证 |
| 8 | `08_reassembly` | 重新分配、剔除技术簇与双细胞，汇总最终注释和三级置信度表 |
| 9 | `09_aging_ncrna` | 见下 |

### 09_aging_ncrna 主要步骤

| 脚本 | 内容 |
|---|---|
| 01–07 | 供者覆盖度、队列概览、raw counts 与批次字段核对 |
| 08 | 按“细胞亚型 × 供者”做 pseudobulk 聚合 |
| 09 | TMM 归一化 + edgeR QL 模型：表达 ~ Age + Sex（年龄为连续变量） |
| 10–14 | 批次与年龄混杂诊断；方案 A（dream 混合模型）与方案 B（批次子集）对比 |
| 15–23 | 通路层面一致性、性别阴性对照、批次固定效应模型、免疫衰老阳性对照、汇总表 |
| 24 | camera GSEA（Hallmark） |
| 25–26 | 基因 biotype 注释；在 ncRNA 子集内重新计算 FDR |
| 27–29 | 候选 ncRNA 的 mRNA 共表达伙伴、GO/KEGG 富集 |
| 30–34 | 残差 PCA、置换校准、全局混杂检查、相关性直方图、年龄趋势图 |
| 31a | 导出最终候选 ncRNA 名单及伙伴基因 |
| 35–36 | FDR < 0.05 候选的富集分析；补充 ncRNA biotype 列 |

`check_*.R` 是一次性的字段核对脚本。

## 其他目录

- `celltypist/`：从 R 导出计数矩阵（01），用 CellTypist L1/L2/L3 模型预测（02），分析 L2/L3 结果（03）。阶段 3 和阶段 7 会用到这些结果。
- `correlation_validation/`：lncRNA–mRNA 相关性的稳健性检验，包括共线性诊断、干净残差、cis 阳性对照、SVA、通路水平相关、跨细胞类型复现、丰度混杂和 baseline 预测实验（01–17 按顺序）。
- `diagnostics/`：针对审稿意见 5（young 组独有簇）的诊断，详见该目录 README。
- `legacy/`：早期脚本，原中文文件名已改为英文并按用途分组，对照见根目录 `MIGRATION.md`。部分文件混有 shell 命令和笔记，无法直接运行，仅作存档。
