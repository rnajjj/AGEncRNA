# 本地开发环境

这是网站迁移的独立测试环境。现有部署 settings.py、旧 venv、研究结果及正式数据库均未修改。

## 组成

- Python 3.12.3，虚拟环境位于 `.venv/`；依赖按原项目 `requirements.txt` 安装，实际版本见 `requirements-installed.txt`。
- MySQL Community Server 8.4.11，官方 ZIP 解压到 `runtime/mysql-8.4.11-winx64/`，不注册系统服务。
- 数据库地址 `127.0.0.1:3307`，库名 `ncrna_local`，应用用户名 `ncrna_app`。
- 网站地址：<http://127.0.0.1:8000/agencrna/homepage/>。
- MySQL 数据目录为 `runtime/mysql-data/`。随机密码及本地 Django 密钥在 `runtime/credentials.json`，请勿上传或公开。

本地库已导入607,079个细胞，以及19条候选关联、3,800条搭档和53,006条富集记录。候选列表、详情和38张原始图片已接入，页面统计来自当前数据库。当前使用与复核命令见 [CURRENT_RELEASE.md](CURRENT_RELEASE.md)；IMPORT_PREVIEW.md 保留为早期预览阶段的历史记录。页面依赖已改为同源资源；正式域名的跨地区访问仍需在部署后实测。

## 启动与停止

在 `<AGENCRNA_ROOT>` 打开 PowerShell：

```powershell
# 启动 MySQL 和 Django（后台运行，仅监听本机）
powershell -NoProfile -ExecutionPolicy Bypass -File .\local_env\start.ps1

# 查看状态
.\local_env\.venv\Scripts\python.exe .\local_env\environment.py status

# 停止本环境的 Django 和 MySQL；不删除数据库文件
powershell -NoProfile -ExecutionPolicy Bypass -File .\local_env\stop.ps1
```

电脑重启后重新运行启动命令。启动脚本不会自动打开浏览器。若端口被其他程序占用，脚本会报错，不会停止其他服务。凭据文件、数据库目录和 my.ini 需要作为同一套环境保留。

## Django 命令与验证

始终使用本目录的 `manage.py`，它固定选择 `local_settings`，确保操作本地测试库。
该入口同时将控制台日志设为 UTF-8，并禁用字节码缓存写入，避免中文诊断导致接口报错或改写原仓库跟踪的 `.pyc`。

```powershell
.\local_env\.venv\Scripts\python.exe .\local_env\manage.py check
.\local_env\.venv\Scripts\python.exe .\local_env\manage.py migrate
.\local_env\.venv\Scripts\python.exe .\local_env\verify.py
```

`verify.py` 核对依赖、迁移状态、数据库身份、临时表中文读写，以及页面/API/本地静态文件的 HTTP 状态；不写入研究数据。

## 日志

- 所有搭建和启停操作追加到工作区根目录 `change.log`，不记录密码。
- MySQL：`logs/mysql-error.log`。
- Django：`logs/django-server.log`。
- 最近一次验收报告：`logs/verification.json`。
- 运行目录、凭据、安装包、虚拟环境和日志已列入本目录 `.gitignore`。

## 下载来源

- 官方下载页：<https://dev.mysql.com/downloads/mysql/8.4.html>
- 安装包：<https://cdn.mysql.com/Downloads/MySQL-8.4/mysql-8.4.11-winx64.zip>
- 官方列出的 MD5：`2e833921898a9a030ea6bfe81bd811bc`，下载后已核对。
- Python 软件包从 <https://pypi.org/simple> 下载。

本环境用于复现现有网站和迁移测试。正式部署前应另行核对框架支持版本和部署配置。
