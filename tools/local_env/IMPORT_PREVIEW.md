# 本地预览导入

> 历史记录：本文件描述最初的2,621细胞预览阶段。后续已完成全量导入和页面接入；当前状态、命令及证据请阅读 [CURRENT_RELEASE.md](CURRENT_RELEASE.md)。不要用本页旧预览核对脚本检查全量库。

完成日期：2026-09-24。目标库为本地 `127.0.0.1:3307/ncrna_local`，不是正式网站数据库。

## 已完成

- 新增三张表：`aging_ncrna_candidate`、`ncrna_partner_gene`、`ncrna_enrichment_term`，对应 app02 的三个新模型，迁移文件 `0009_aging_ncrna_tables.py`。
- 实际导入：2,621个预览细胞、19条候选关联（16个基因）、3,800条搭档、53,006条富集记录。
- 每候选200条搭档；保留1,584条负相关；富集报告阈值 `p_adjust<0.25` 命中114条，与候选的FDR<0.05分开。
- 重复执行同一导入，四类记录新增数均为0；没有删除或覆盖现有值。
- 12项独立MySQL测试通过，包括NULL转换、约束、事务失败回滚及提交后回执/日志错误的状态报告。实际数据本身没有空q值，不能将测试的NULL案例误称为源数据中的缺失数量。

## 命令

在工作区根目录运行。默认只校验，只有 `--apply` 会写入：

```powershell
.\local_env\.venv\Scripts\python.exe .\local_env\manage.py import_website_package .\data\website_exports\2026-09-23_v1 --dry-run
.\local_env\.venv\Scripts\python.exe .\local_env\manage.py import_website_package .\data\website_exports\2026-09-23_v1 --apply

# 独立SQL/CSV逐字段复核（读取数据库，不写入）
.\local_env\.venv\Scripts\python.exe .\local_env\verify_preview_import.py

# 隔离测试；使用test_ncrna_local，不修改预览库业务数据
.\local_env\.venv\Scripts\python.exe .\local_env\manage.py test app02.tests_import --noinput
```

该命令没有全量导入选项，固定读取 `preview/single_cell_data_preview.csv`，且限制预览最多10,000行。607,079个细胞的全量导入需要后续单独实施。

## 数据关系与重复执行

- CSV中的候选id只在数据包内部有效。导入器通过 `candidate_key` 找到/创建父记录，再将所有子记录映射到真实数据库主键，不假定CSV id等于数据库id。
- 模型属性 `ncrna_biotype` 对应CSV及数据库列 `ncRNA_biotype`；导入时显式映射。`source_release` 记录发布版本。
- 既有同键记录若字段一致则跳过；若不一致、存在额外的候选关联子记录或版本冲突则报错，事务内新增记录回滚。不提供隐式覆盖或删除功能。
- `q_value` 等可空数值按空CSV字段转换为NULL，布尔值只接受0/1，数值必须有限；验证概率范围、排名、符号、外键及图片映射。
- 在事务外报告/日志写入失败时，命令会明确说明数据库写入已经完成，不假称回滚。相同包可以安全重试以恢复回执。

## 范围限制

- 导入入口只在 `local_settings` 显式启用；校验数据库名、本机地址、端口及MySQL实际数据目录，普通部署settings不会自动获得导入权限。
- 同一数据库的导入使用命名锁，所有数据写入放入一个事务；源文件先经过封存校验。
- 源数据包保持逐字节不变。其中 `prepared_not_imported` 和旧验证报告的状态是2026-09-23封存时的历史记录，当前导入状态以本目录回执为准。
- 增加模型是有意的源码变化。因此校验的是封存包本身，不拿它记录的旧models.py指纹去要求当前源码不变。
- 四张旧marker/表达矩阵业务表保持空：processed_cluster_markers、gene、cellid、expression。旧静态marker结果没有被包装成新结果。
- 38张候选图片的文件与映射已校验，但仍在数据包中，尚未复制到网站static。候选列表/详情页面尚未开发。
- 网页模板未修改；现有细胞API现在读取的是2,621条预览记录。旧网页硬编码统计和静态分析内容尚未全面接入新数据，不能把当前页面理解为完整新数据库发布。

## 证据

- `reports/website-import-dry_run-20260924-092702-639044.json`
- `reports/website-import-apply-20260924-092745-449739.json`
- `reports/website-import-apply-20260924-092844-647730.json`（重复导入，新增0）
- `reports/preview-import-validation-20260924.json`（独立逐字段回读）
- `logs/import-tests-final-20260924.log`（12项MySQL测试通过）
- 工作区根目录 `change.log`（全过程记录）
