# 本地数据库使用与复核

工作区：`<AGENCRNA_ROOT>`。网站：[本地首页](http://127.0.0.1:8000/agencrna/homepage/)。数据库：`127.0.0.1:3307/ncrna_local`。MySQL 已安装在项目内，无需另外下载安装。

## 数据与页面

- 全量607,079细胞、67位供者、21个来源项目、85个样本、25个展示细胞群，年龄5–87岁。
- 19条 ncRNA 候选关联，涉及16个基因和6个分析单元；每条候选200个搭档，共3,800条；GO/KEGG全表53,006条。
- 38张年龄趋势/相关分布图按原文件部署，未重画。新首页总览图使用全部保留细胞的既有全局UMAP坐标。
- Marker Dots使用最终25群、38基因、全部607,079细胞的汇总。Marker List共26,634条，来自新的最终分群对其余细胞的Wilcoxon比较；统计方法与结果封存在`data/website_exports/2026-09-24_markers_v1`。
- 全细胞页的UMAP、QC和Cell Meta采用5%随机抽样；总数和组成统计使用全量细胞。个人页显示该供者全部细胞。
- `gene/cellid/expression`逐细胞表达三元组保持未导入。它表示某基因在某细胞中的表达值；与marker汇总和ncRNA候选结果不同。页面明确标注表达查询暂不可用。

## 运行

在工作区根目录的PowerShell执行：

```powershell
.\local_env\.venv\Scripts\python.exe local_env/environment.py start
.\local_env\.venv\Scripts\python.exe local_env/environment.py status
# 修改网页后只重启Django，不中断MySQL
.\local_env\.venv\Scripts\python.exe local_env/restart_web.py
# 停止本项目服务
.\local_env\.venv\Scripts\python.exe local_env/environment.py stop
```

密码保存在`local_env/runtime/credentials.json`，不在日志和报告中公开。保留该文件及MySQL数据目录。Django开发服务仅监听本机。

## 导入与核对

以下命令默认只校验；显式`--apply`才写入。所有导入均核对本地数据库身份、封存文件哈希和已有记录，使用事务与命名锁；重复运行跳过相同记录，冲突则报错，不自动覆盖或删除。

```powershell
.\local_env\.venv\Scripts\python.exe local_env/manage.py import_website_package data/website_exports/2026-09-23_v1 --cells full
.\local_env\.venv\Scripts\python.exe local_env/manage.py import_website_markers data/website_exports/2026-09-24_markers_v1
# 需要实际导入时，在相应命令后增加 --apply

.\local_env\.venv\Scripts\python.exe local_env/verify_full_import.py
.\local_env\.venv\Scripts\python.exe local_env/verify_marker_import.py
.\local_env\.venv\Scripts\python.exe local_env/verify_current_site.py
.\local_env\.venv\Scripts\python.exe local_env/manage.py test app02.tests_import app02.tests_candidates app02.tests_atlas app02.tests_markers --noinput --keepdb
.\local_env\.venv\Scripts\python.exe local_env/check_candidate_browser.py --channel chrome
.\local_env\.venv\Scripts\python.exe local_env/check_candidate_browser.py --channel msedge
.\local_env\.venv\Scripts\python.exe local_env/check_atlas_browser.py --channel chrome --require-markers
.\local_env\.venv\Scripts\python.exe local_env/check_atlas_browser.py --channel msedge --require-markers
```

不要将旧`verify_preview_import.py`、`check_static_switch.py`或`verify_vendor_bundle.py`中的“模板未修改/仅预览数据”断言用于当前发布。这些脚本及报告属于此前的阶段验收。当前资源验收使用`verify_current_site.py`，不会重写旧基线。

## 证据与部署边界

- `reports/full-import-verification.md/json`：所有细胞15字段、候选及子记录回读对齐；62个封存文件和38张部署图片哈希；重复导入新增0。
- `reports/website-import-apply-*.json`、`reports/website-markers-apply-*.json`：实际写入回执。
- `reports/current-site-verification.json`：页面、同源资源和API检查。
- `reports/marker-import-verification.json`：26,634条marker逐字段回读与部署TSV校验。
- `reports/candidate-browser/`、`reports/atlas-browser/`：Chrome/Edge桌面及手机检查和截图。以各报告status为准。
- 根目录`change.log`：操作记录。

当前完成的是本地迁移。正式服务器尚未更新；不要直接复制本地凭据或启动开发服务器对外提供服务。正式部署需要应用数据库迁移、导入封存数据，并由Web服务器提供`collectstatic`输出。导入命令默认仅允许此本地实例，正式导入配置应针对确定的目标另行审核。

页面运行所需JS、CSS、字体、图片及marker汇总均由本站提供，减少中国、美国、欧洲访问时对第三方CDN的依赖。当前浏览器检查阻止外部请求，证明页面无需外部资源即可运行；不代表正式服务器、DNS、TLS及跨境线路已完成全球可达性测试。正式上线后需从中国、美国和欧洲网络实测首屏、静态资源和数据API。
