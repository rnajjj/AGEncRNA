# 本地前端资源包

准备日期：2026-09-23。第3步已将六个主要页面接入此目录；manifest 中的 stage 记录资源包创建时的状态，后续接入结果见工作区 local_env/reports/static-switch-step3.md。

## 固定版本和入口

下列路径相对本目录。Django 模板使用 `{% static 'vendor/...' %}` 引用，避免硬编码域名或部署前缀。

| 包 | 版本 | 入口 |
|---|---|---|
| jQuery | 3.6.0 | `jquery/3.6.0/dist/jquery.min.js` |
| Bootstrap 4 | 4.3.1 | `bootstrap/4.3.1/dist/css/bootstrap.min.css`、`dist/js/bootstrap.min.js` 或 `dist/js/bootstrap.bundle.min.js` |
| Bootstrap 5 | 5.2.0 | `bootstrap/5.2.0/dist/css/bootstrap.min.css`、`dist/js/bootstrap.min.js` 或 `dist/js/bootstrap.bundle.min.js` |
| Popper 1 | 1.15.0 | `popper.js/1.15.0/dist/umd/popper.min.js` |
| Popper 2 | 2.11.5 | `popper-core/2.11.5/dist/umd/popper.min.js` |
| DataTables core | 1.11.5 | `datatables.net/1.11.5/js/jquery.dataTables.min.js` |
| DataTables default styling | 1.11.5 | `datatables.net-dt/1.11.5/css/jquery.dataTables.min.css`，配套 `images/` |
| chroma-js | 2.4.2 | `chroma-js/2.4.2/chroma.min.js` |
| PapaParse | 5.3.0 | `papaparse/5.3.0/papaparse.min.js` |
| Font Awesome | 4.7.0 | `font-awesome/4.7.0/css/font-awesome.min.css`，配套 `fonts/` |
| Plotly | 1.58.5 | `plotly.js-dist-min/1.58.5/plotly.min.js` |
| ECharts | 5.5.0 | `echarts/5.5.0/dist/echarts.min.js`、`dist/extension/dataTool.min.js` |
| bootstrap-autocomplete | 2.3.7 | `bootstrap-autocomplete/2.3.7/dist/latest/bootstrap-autocomplete.min.js` |
| Lineicons（npm 包版本） | 1.0.2 | `lineicons/1.0.2/lineicons.css`，配套 `fonts/` |

## 切换约束

- 每个页面只加载一个 jQuery 和一套兼容的 Bootstrap CSS/JS。两套 Bootstrap 是供按页面选用的候选，不是同时加载。
- Bootstrap bundle 已内置 Popper；选择 bundle 时不要重复加载独立 Popper 或另一份 Bootstrap JS。
- Bootstrap 5 的 `data-bs-*` 与旧模板 `data-*` 不同。首页与功能页面需要分别验证，不可只做字符串批量替换。
- DataTables 的 CSS/JS 版本一致；CSS 所需排序图标已包含。
- ECharts 使用 5.5.0 核心及同包 dataTool；原站另一份 5.3.0 不应继续覆盖全局对象。
- Lineicons 是上游同一发行包的 CSS/字体组合，包含页面使用的 `lni-chevron-up`、`lni-stats-up`。需要整套切换，不能将这些字体配给旧 CSS。
- 此次按现有接口选择兼容基线，未声称所有包都是当前最新或仍受维护；正式部署时另行安排依赖支持与升级评估。

## 来源、完整性与许可

`manifest.json` 记录每个包的官方 npm registry 元数据地址、上游仓库、归档 URL、registry 完整性值、归档 SHA-256、许可证声明及每个分发文件的 SHA-256。

只读取归档中的选定文件，没有执行 `npm install` 或包内安装脚本。供应商 JS/CSS/字体文件保持原始字节；Lineicons 仅调整目录布局，CSS 相对字体路径保持有效。

每个包目录附带上游 `package.json` 和许可证/NOTICE。Font Awesome 的官方许可范围说明、标准 MIT/OFL 全文和署名说明单独保留；标准文本不冒充发布者原始 LICENSE 文件。Popper 1 的完整许可证来自对应上游版本标签。

## 验证和当前边界

工作区 `local_env/reports/vendor-verification.json` 记录文件摘要、JavaScript 语法、CSS 相对依赖、source map 和本地 HTTP 检查；`vendor-font-verification.json` 记录字体结构和所需字形检查。

Lineicons 上游字体的 post 表含两个额外字节，FontTools 给出非致命警告；已记录，字体未重新编码。字形 cmap 检查通过，实际浏览器显示待页面切换后验收。

本资源包本身不要求访客连接 npm、GitHub 或公共 CDN；这些地址仅是下载来源。六个主要页面已完成引用切换，本地资源URL及加载顺序检查通过；历史未路由模板保持原样。真实浏览器功能和视觉检查、正式部署后的跨地区访问实测仍需后续完成。
