# 可迁移发布包

当前功能完整预览版：`agencrna-sqlite-v1.1.0`，包含全部基因表达查询及英文图表。

- [agencrna-sqlite-v1.1.0.zip](agencrna-sqlite-v1.1.0.zip)：完整迁移包，5.75 GB。
- [agencrna-sqlite-v1.1.0.zip.sha256](agencrna-sqlite-v1.1.0.zip.sha256)：传输校验值。
- [agencrna-sqlite-v1.1.0/README.md](agencrna-sqlite-v1.1.0/README.md)：环境要求和启动说明。
- `agencrna-sqlite-v1.0.0`：保留的旧版对照，不含表达查询，含原始图表。

本机新版预览：http://127.0.0.1:8002/agencrna/homepage/

原 MySQL 对照版使用8000端口，v1.0.0使用8001；新版当前在8002独立运行。
发布包默认端口仍为8001，多个版本并行时用 `launch.py start --port 8002` 指定端口。

图表与页面面向用户的文字为英文。数据库包含607079细胞、43459基因、803949479个非零表达值，以及原有Marker和ncRNA候选结果。
离线包仍需目标机器已有64位Python3.12及venv支持；无需MySQL或R环境。

迁移步骤见 [上传说明](../deployment/linux-container/upload-v1.1.0.md)，验收记录见 [交付报告](../local_env/reports/expression-release/delivery.md)。
