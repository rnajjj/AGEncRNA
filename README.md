# AGEncRNA：人外周血单细胞衰老相关非编码 RNA 图谱

AGEncRNA 基于 67 名不同年龄供者的外周血单个核细胞（PBMC）单细胞转录组数据，系统识别随年龄变化的非编码 RNA（lncRNA 等），并通过网站提供查询与可视化。

本仓库包含三部分代码：

1. **分析流程**：从 Harmony 整合、细胞注释，到 donor 水平 pseudobulk 年龄关联分析和 ncRNA–mRNA 共表达伙伴分析；
2. **AGEncRNA 网站**：基于 Django 的数据库网站，提供细胞图谱、基因表达、Marker、富集结果和衰老相关 ncRNA 候选查询；
3. **发布工具**：把网站数据打包成无需 MySQL 的 SQLite 离线发布包，并做校验。

> 大体积数据（Seurat 对象、表达矩阵、发布包 ZIP 等，共约 80 GB）**不在本仓库中**，见下文“数据说明”。

## 数据概况

| 项目 | 数值 |
|---|---|
| 供者 | 67 名（含年龄、性别信息） |
| 细胞 | 607,079 |
| 基因 | 43,459 |
| 基因注释 | GENCODE v46 |

## 目录结构

```
AGEncRNA/
├── analysis/                    分析代码（R 为主）
│   ├── pipeline/                主流程，按编号顺序运行
│   │   ├── 01_harmony_theta_grid/       Harmony theta 参数网格
│   │   ├── 02_clisi_theta_selection/    cLISI 评估与 theta 选择（含预演版完整流程）
│   │   ├── 03_coarse_clustering/        粗聚类 + CellTypist 簇级投票
│   │   ├── 04_coarse_annotation/        粗注释定稿
│   │   ├── 05_lineage_subsetting/       按谱系拆分
│   │   ├── 06_fine_clustering/          谱系内细聚类
│   │   ├── 07_fine_annotation/          细注释与疑难簇核查
│   │   ├── 08_reassembly/               重组为最终注释对象 + 置信度表
│   │   └── 09_aging_ncrna/              pseudobulk 年龄关联、ncRNA 候选与伙伴基因
│   ├── celltypist/              CellTypist 参考注释（Python）
│   ├── correlation_validation/  lncRNA–mRNA 相关性稳健性验证
│   ├── diagnostics/             针对审稿意见的诊断分析
│   └── legacy/                  早期脚本（仅存档，不保证可直接运行）
├── website/                     Django 网站（项目包 ncRNAdatabase，应用 app02）
├── release/
│   ├── data_package/            从分析结果导出网站数据包并校验
│   └── sqlite/                  构建、验证 SQLite 离线发布包
├── manuscript/                  论文修订用的作图、统计与核对脚本
├── tools/local_env/             本地 MySQL 预览环境的辅助脚本
├── deployment/linux_container/  Linux 容器部署与升级说明
├── configs/                     环境与路径配置
├── docs/                        方法说明与发布说明
└── MIGRATION.md                 与原工作区的文件对照表
```

各分析阶段的详细说明见 [analysis/README.md](analysis/README.md)。

## 快速开始

### 1. 配置数据路径

所有分析脚本通过环境变量 `AGENCRNA_ROOT` 读取数据根目录。该目录即原始工作区，里面有 `20250106harmony_decompressed.rds`、`rerun/<阶段>/results/` 等。

```powershell
# Windows PowerShell
$env:AGENCRNA_ROOT = "D:\path\to\ncRNAdatabase"
```

```bash
# Linux / macOS
export AGENCRNA_ROOT=/path/to/ncRNAdatabase
```

其他可选变量见 [configs/paths.example.env](configs/paths.example.env)。

### 2. 运行分析

R 环境（R ≥ 4.4，Seurat、harmony、edgeR、variancePartition、clusterProfiler 等）可参考 [configs/environment.yml](configs/environment.yml)：

```bash
conda env create -f configs/environment.yml
Rscript analysis/pipeline/01_harmony_theta_grid/01_theta_grid_test.R
```

每个阶段内的脚本按文件名编号顺序运行。同一编号带 `a`/`b` 后缀的两个脚本是同一步骤的并列分支。结果写回 `$AGENCRNA_ROOT/rerun/<阶段>/results/`。

### 3. 运行网站（开发模式）

```bash
cd website
python -m venv .venv && . .venv/bin/activate     # Windows: .venv\Scripts\activate
pip install -r requirements.txt
cp .env.example .env                              # 填写 SECRET_KEY 和数据库信息
python manage.py migrate
python manage.py import_website_package <数据包目录> --apply
python manage.py runserver
```

访问 <http://127.0.0.1:8000/agencrna/homepage/>。

如果不想安装 MySQL，可以使用 SQLite 离线发布包，见 [docs/releases/v1.1.0.md](docs/releases/v1.1.0.md)。

### 4. 测试

```bash
cd website && python manage.py test app02                    # 网站单元测试
python -m unittest discover -s release/sqlite -p "test_*.py"   # 发布工具测试
python -m unittest discover -s release/data_package -p "test_*.py"
```

## 网站页面

| 路径 | 内容 |
|---|---|
| `/agencrna/homepage/` | 首页与图谱概览 |
| `/agencrna/allcells/` | 全部细胞 UMAP 与细胞类型 |
| `/agencrna/cells1person/`、`/agencrna/person/<id>/` | 单个供者视图 |
| `/agencrna/catalog/` | 基因表达查询 |
| `/agencrna/enrichment/` | 富集分析结果 |
| `/agencrna/aging-ncrna/` | 衰老相关 ncRNA 候选列表、详情及伙伴基因下载 |
| `/agencrna/about/` | 关于 |

## 数据说明

以下内容体积较大或涉及未公开数据，**不随仓库提供**：

| 内容 | 原工作区位置 | 大小 |
|---|---|---|
| Harmony 整合后的 Seurat 对象 | `20250106harmony*.rds*` | ~42 GB |
| 各阶段中间结果 | `rerun/*/results/`、`corre_test/results/`、`test/*/results/` | ~63 GB |
| 原始计数与元数据 | `data/raw/`、`data/reference/` | ~14 GB |
| SQLite 发布包 | `releases/*.zip` | ~5.8 GB |
| 网站完整表达矩阵 | `ncRNAdatabase/static/tsv/integrated_expression_matrix.tsv` | 354 MB |

如需获取，请联系作者。<!-- TODO: 数据公开后在此填写 Zenodo/GEO 等链接 -->

## 注意事项

- `analysis/legacy/` 是早期探索脚本，部分文件混有 shell 命令和笔记，无法直接 `source`，其中的路径也未改写，仅作存档。
- `release/`、`manuscript/`、`tools/local_env/` 下的脚本同样通过 `AGENCRNA_ROOT` 定位原工作区中的数据和输出目录。
- 网站的密钥与数据库密码只从环境变量或 `website/.env` 读取，`.env` 已被 `.gitignore` 排除。
- 原文件与本仓库文件的对应关系见 [MIGRATION.md](MIGRATION.md)。

## 引用

论文发表后补充引用信息。<!-- TODO -->

## 许可证

代码以 [MIT 许可证](LICENSE) 发布。该许可证仅适用于本仓库中的代码，不涵盖未随仓库提供的数据。
