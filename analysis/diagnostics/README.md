# 诊断工作目录说明

针对审稿人意见5（Fig4b细胞组成随年龄剧烈变化，怀疑Harmony过校正或QC不干净，young组有独有簇）的诊断分析。

背景讨论见与Claude的对话记录（未存档于此，仅记录结论和操作）。

## 起点数据
`<AGENCRNA_ROOT>\20250106harmony.rds.gz`
（QC过滤 + DoubletFinder去双细胞 + merge + NormalizeData/ScaleData/PCA + RunHarmony(group.by.vars="batch", 默认theta) 之后，聚类之前）

## 诊断顺序

### 01_reproduce_original_clustering
按论文实际使用的参数在该对象上原样复现一次聚类：
`FindNeighbors(reduction="harmony", dims=1:10, k.param=50)` + `FindClusters(resolution=1)`
目的：得到一个尽量对应Fig4b中"young独有簇"的聚类结果，作为后续诊断的基准。
注意：最终发表对象经过了后续人工剔除聚类和合并细胞类型，这里复现的聚类编号/边界不会跟发表版本完全一致。

### 02_diagnose_young_cluster
对01得到的候选"young独有簇"做三方面诊断：
1. 批次/研究来源构成（是否集中在1-2个study/exp_names，判断是否为批次残留信号或"批次-年龄混杂"）
2. QC指标分布对比（nFeature_RNA / nCount_RNA / percent.mt，与其余young细胞比较）
3. Marker基因（FindMarkers），判断是应激/线粒体/核糖体主导（技术性）还是有明确生物学意义

### 03_theta_resolution_grid
在同一对象上（利用其中保留的`pca` reduction，重新跑不同theta的RunHarmony；以及不同resolution的FindClusters），
测试该簇在参数变化下是否稳定存在，作为02诊断结论的稳健性佐证。

## 目录结构
每个阶段文件夹下：
- `scripts/`：R脚本
- `results/`：输出的表格、图片、中间rds
- `logs/`：运行日志（stdout/stderr、运行时间记录）

## 环境
conda环境名：见 `00_env/`，创建及安装记录会写入根目录 `change.log`。
