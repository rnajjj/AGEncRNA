# AgeNcRNA SQLite 独立发布版 1.0.0

此目录包含网站代码、预构建只读 SQLite 数据库、网页静态资源及离线 Python 依赖。解压后可独立运行，无需 MySQL、原项目目录或网络下载。

## 系统要求

- Windows 或 Linux，64 位 Python 3.12（本次验证环境）；启动器也接受 Python 3.13，其他版本会明确拒绝。
- Python 本身没有打包。首次使用前请安装含 `venv` / `ensurepip` 的 Python；Linux 发行版可能需要对应的 `python3.12-venv` 系统包。
- 解压目录必须可写，建议保留足够空间供 `.runtime/environments/` 和日志使用。支持目录含空格或中文。

## Windows

解压完整 ZIP，在发布目录打开 PowerShell：

```powershell
python launch.py check
python launch.py start
python launch.py status
python launch.py stop
```

也可双击 `start.bat`：它先检查PATH中的Python，再检查Windows启动器登记的Python 3.12/3.13。如果Python仅登记在启动器中，可使用 `py -3.12 launch.py start` 或 `py -3.13 launch.py start`。

## Linux

```sh
python3.12 launch.py check
sh start.sh
python3.12 launch.py status
python3.12 launch.py stop
```

`start.sh` 默认使用 `python3`，可用 `PYTHON=python3.12 sh start.sh` 指定解释器。

启动成功后访问 <http://127.0.0.1:8001/agencrna/homepage/>。默认后台运行，不自动打开浏览器；需要时加 `--browser`。关闭终端不会停止服务，停止请使用 `launch.py stop`。Windows 子进程没有额外控制台窗口。

更换端口：`python launch.py start --port 8002`。如果端口被占用，启动器会报错，不停止占用该端口的程序。同一目录只运行一个实例；已运行时 `start` 返回现有地址。先停止再修改端口。

## 离线与完整性

首次启动自动在 `.runtime/environments/<环境标识>/` 创建私有环境，使用 `wheels/` 与 `requirements.lock` 执行带哈希检查的 `pip --no-index` 安装。环境标识由发布目录、Python解释器和依赖锁文件共同决定，之后重复启动复用该环境。无需激活虚拟环境，不修改系统 Python 的包。

`check` 与启动都会验证 `checksums.sha256`，检测文件缺失、修改和额外的未列入发布清单文件；`check` 还检查 SQLite 完整性、外键及只读连接。校验和用于发现传输或文件改动，不能替代可信来源或数字签名。

`.runtime/config.json` 首次启动生成随机密钥；`.runtime/server.json` 保存私有控制凭据与进程身份；日志在 `.runtime/logs/server.log`。这些文件不会包含在发布 ZIP 内。请勿公开或分享运行中的 `.runtime`。`status` / `stop` 验证目录、操作系统进程出生标识和本机控制凭据，停止操作只由已认证服务进程自行执行，不对记录中的 PID 发强制终止信号。

## 移动或复制

先停止服务，再将完整发布目录复制到新位置；推荐直接重新解压 ZIP。不要只复制数据库或入口脚本。新位置启动时，启动器会识别原路径/解释器变更，在新的环境标识目录重新离线安装；旧环境保持原状，不需要重命名或删除，因此也适用于限制目录重命名的文件系统。[Python 虚拟环境本身不支持直接搬迁](https://docs.python.org/3.12/library/venv.html)。不再使用旧位置后，可自行清理对应的旧环境目录；迁移ZIP本身不携带这些运行目录。

发布载荷位于 `app/`、`data/`、`static/`、`wheels/` 等目录；运行中只向 `.runtime/` 写入文件。数据库通过 SQLite `mode=ro` URI 打开，启动不执行迁移或导入。普通页面、API、CSV 下载和原有图片均来自发布包；表达矩阵未提供时保留原有不可用说明。

## 局域网与公网边界

默认只监听 `127.0.0.1:8001`，与原 MySQL 网站的 8000 端口独立。需要在可信局域网提供访问时，同时显式设置允许的主机和监听地址，例如 PowerShell：

```powershell
$env:AGENCRNA_ALLOWED_HOSTS = '127.0.0.1 localhost 192.168.1.20'
python launch.py start --host 0.0.0.0 --port 8001
```

Linux 可用 `AGENCRNA_ALLOWED_HOSTS='127.0.0.1 localhost 192.168.1.20' python3.12 launch.py start --host 0.0.0.0`。替换为实际 IP 或域名；不支持通配主机。控制接口始终只绑定本机回环地址。

本包为离线浏览与原站比较保留 Django 5.1.7 / Waitress 3.0.2 / WhiteNoise 6.12.0 的固定环境。尚未作为公开互联网部署进行加固或版本升级验证。公网发布需要另行评估受支持的依赖版本、HTTPS 反向代理和访问限制；本启动器不自动配置这些基础设施。

## 故障定位

- `Checksum mismatch` / `Missing`：重新解压完整可信 ZIP；不要跳过校验。
- 安装失败：确认 Python 版本、`venv`/`ensurepip` 可用、`wheels/` 完整及目录可写；不会自动联网补包。
- 启动失败：查看 `.runtime/logs/server.log`。`status` 的退出码为运行中 0、已停止 3、错误 1。
- 无法验证进程或本机控制接口时，启动器拒绝强制停止其他进程；先核对日志和进程身份。
