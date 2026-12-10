"""Write concise delivery evidence only when all final acceptance checks pass."""
import os
import json
from pathlib import Path
from urllib.request import ProxyHandler, build_opener
from build_release import audit, sha256, source_fingerprints

ROOT=Path(os.environ["AGENCRNA_ROOT"]).resolve()
OUT=ROOT/'local_env/reports/expression-release'
RELEASE=ROOT/'releases/agencrna-sqlite-v1.1.0'


def main():
    reports={name:json.loads((OUT/path).read_text(encoding='utf-8')) for name,path in {
        'expression':'expression-verification.json','baseline':'full-data-verification.json',
        'browser':'browser/report.json','regressions':'regression-browser/summary.json',
        'english':'english-browser/report.json','linux_values':'linux-values.json'}.items()}
    assert all(r['status']=='PASS' for r in reports.values())
    archive=RELEASE.parent/(RELEASE.name+'.zip')
    archive_hash=(archive.parent/(archive.name+'.sha256')).read_text().split()[0]
    for platform in ('windows','linux'):
        relocation=json.loads((ROOT/f'local_env/reports/sqlite-release/relocation-{platform}-english1.json').read_text(encoding='utf-8'))
        assert relocation['status']=='PASS' and relocation['archive_sha256']==archive_hash
        assert all(c['expression_witness']=='PASS' for c in relocation['checks'])
        reports[platform]=relocation
    baseline=json.loads((OUT/'mysql-source-baseline.json').read_text())
    assert source_fingerprints()==baseline
    assert sha256(ROOT/'releases/agencrna-sqlite-v1.0.0.zip')=='283b4cf7735e90b7e45414e300265537203e1790a3324d985bfe9116ad38b322'
    opener=build_opener(ProxyHandler({}))
    with opener.open('http://127.0.0.1:8002/healthz/',timeout=10) as response:
        assert json.load(response)=={'status':'ok','backend':'sqlite','read_only':True}
    final={'status':'PASS','release':RELEASE.name,'archive_bytes':archive.stat().st_size,
           'archive_sha256':archive_hash,'database_bytes':(RELEASE/'data/atlas.sqlite3').stat().st_size,
           'expression_genes':43459,'cells':607079,'nonzero':803949479,
           'baseline_preserved':True,'preview':'http://127.0.0.1:8002/agencrna/homepage/',
           'remote_deployment':'not updated; user-assisted transfer required',
           'evidence':{name:r['status'] for name,r in reports.items()}}
    (OUT/'final-status.json').write_text(json.dumps(final,indent=2),encoding='utf-8')
    text=f'''# SQLite v1.1.0 表达查询交付

- 完整覆盖 43459 个基因、607079 个细胞，803949479 个非零 RNA/data 表达值。
- 标准化为 log1p(count / 每细胞总计数 × 10000)，保留原双精度数值；零值隐式保存。
- 38张候选图均已重绘为英文；使用新图片地址并移除旧中文PNG，中文浏览器区域设置下的桌面/手机页面检查通过。
- 全量持久化读回与导出逐字节一致；606 个独立 R 见证值匹配。
- 11 项表达存储/API 测试及 14 项原有页面行为回归通过。
- Edge 桌面/手机原功能 12 项、表达工作流 4 项通过，包括未知基因、全零基因和超过50000细胞分批查询；无外部资源请求及意外页面错误。
- 实际 ZIP 在 Windows 与 Ubuntu 上离线解压、启动、搬迁目录后重启通过，表达见证值正确，数据库保持不变。
- MySQL 源代码与 v1.0.0 原 ZIP 保持不变，实验室服务器仍使用原预览版。

## 文件

- ZIP：releases/{archive.name}
- 大小：{archive.stat().st_size:,} bytes（{archive.stat().st_size/1e9:.2f} GB）
- SHA256：`{archive_hash}`
- 本机预览：{final['preview']}

## 性能范围

本机单基因约30354细胞的暖查询中位数约0.20–0.24秒；CD3D全607079细胞后端读取约2.60秒。
HTTP响应批量发送后，30000细胞实测约0.43秒。这些不是远程服务器或公网速度保证。

## 接下来

将新版 ZIP 通过 ToDesk 传至实验室电脑，核对 SHA256，再上传到容器 /app/agencrna-releases。
解压为独立 agencrna-sqlite-v1.1.0 目录，在新端口预览，不覆盖旧版。
正式公网切换前仍需完成受支持框架版本适配、进程常驻及反向代理配置。
'''
    (OUT/'delivery.md').write_text(text,encoding='utf-8')
    index=f'''# 可迁移发布包

当前功能完整预览版：`{RELEASE.name}`，包含全部基因表达查询及英文图表。

- [{archive.name}]({archive.name})：完整迁移包，{archive.stat().st_size/1e9:.2f} GB。
- [{archive.name}.sha256]({archive.name}.sha256)：传输校验值。
- [{RELEASE.name}/README.md]({RELEASE.name}/README.md)：环境要求和启动说明。
- `agencrna-sqlite-v1.0.0`：保留的旧版对照，不含表达查询，含原始图表。

本机新版预览：{final['preview']}

原 MySQL 对照版使用8000端口，v1.0.0使用8001；新版当前在8002独立运行。
发布包默认端口仍为8001，多个版本并行时用 `launch.py start --port 8002` 指定端口。

图表与页面面向用户的文字为英文。数据库包含607079细胞、43459基因、803949479个非零表达值，以及原有Marker和ncRNA候选结果。
离线包仍需目标机器已有64位Python3.12及venv支持；无需MySQL或R环境。

迁移步骤见 [上传说明](../deployment/linux-container/upload-v1.1.0.md)，验收记录见 [交付报告](../local_env/reports/expression-release/delivery.md)。
'''
    (ROOT/'releases/README.md').write_text(index,encoding='utf-8')
    guide=ROOT/'deployment/linux-container/upload-v1.1.0.md'
    guide_text=guide.read_text(encoding='utf-8')
    guide_text=guide_text.replace('1a4bde5af6893514b126f31bc67b571db5b7c7017bbdf920cc49efbe65d5a50b',archive_hash)
    guide_text=guide_text.replace('5,746,167,043',f'{archive.stat().st_size:,}')
    guide.write_text(guide_text,encoding='utf-8')
    audit(f'v1.1.0 delivery PASS; full expression, browser, Windows/Linux archive relocation verified. ZIP {archive.stat().st_size} bytes SHA256={archive_hash}. Remote preview unchanged.')
    print(json.dumps(final,indent=2))


if __name__=='__main__':main()
