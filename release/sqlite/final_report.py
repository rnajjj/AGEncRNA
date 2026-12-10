"""Finalize release evidence only after both actual ZIP relocation checks pass."""
import json
from pathlib import Path
from urllib.request import build_opener, ProxyHandler

from build_release import ROOT, DEFAULT_RELEASE, REPORTS, sha256, verify_package, source_fingerprints, audit

release = DEFAULT_RELEASE
archive = release.parent / (release.name + '.zip')
archive_hash = sha256(archive)
sealed = verify_package(release, {'manifest.json','data/atlas.sqlite3','launch.py','start.bat','start.sh'})
reports = {}
for name, relative in {
    'full_data':'full-data-verification.json',
    'comparison':'final-comparison/comparison.json',
    'browser':'browser/summary.json',
    'windows_relocation':'relocation-windows-final3.json',
    'linux_relocation':'relocation-linux-final3.json',
}.items():
    reports[name] = json.loads((REPORTS/relative).read_text(encoding='utf-8'))
    assert reports[name]['status']=='PASS', (name, reports[name]['status'])
for name in ['windows_relocation','linux_relocation']:
    assert reports[name]['archive_sha256']==archive_hash
    assert reports[name]['start_wrapper_tested'] and reports[name]['relocated_environment_rebuilt']
    assert [phase['phase'] for phase in reports[name]['checks']]==['extracted','moved']
assert source_fingerprints()==json.loads((REPORTS/'mysql-source-baseline.json').read_text(encoding='utf-8'))
database_hash = sha256(release/'data/atlas.sqlite3')
assert database_hash==json.loads((release/'data/build-report.json').read_text(encoding='utf-8'))['database_sha256']
opener = build_opener(ProxyHandler({}))
site_status={}
for name,port in [('mysql',8000),('sqlite',8001)]:
    with opener.open(f'http://127.0.0.1:{port}/agencrna/homepage/',timeout=60) as response:
        assert response.status==200
        site_status[name]={'url':response.url,'status':response.status,'html_bytes':len(response.read())}
result={'status':'PASS','release':release.name,'archive':archive.name,
        'archive_bytes':archive.stat().st_size,'archive_sha256':archive_hash,
        'database_bytes':(release/'data/atlas.sqlite3').stat().st_size,'database_sha256':database_hash,
        'payload_files':len(sealed),'mysql_source_unchanged':True,'sites':site_status,
        'actual_final_zip_verified_on':['Windows Python3.12.3','WSL Ubuntu Python3.12.3'],
        'chrome':'BLOCKED_BY_POLICY; not counted as passed',
        'edge':'PASS desktop1440/mobile390; atlas and candidate workflows',
        'backend_equivalence':reports['comparison']['status']}
(REPORTS/'final-status.json').write_text(json.dumps(result,indent=2),encoding='utf-8')
lines=['# SQLite独立发布版验收与对照','',
       '已完成独立发布包，原MySQL代码、数据库配置及服务保留。两个版本均已启动。','',
       f'- SQLite：http://127.0.0.1:8001/agencrna/homepage/',
       f'- MySQL：http://127.0.0.1:8000/agencrna/homepage/',
       f'- 发布目录：`releases/{release.name}/`',
       f'- 迁移文件：`releases/{archive.name}`（{archive.stat().st_size/1024/1024:.2f} MiB），旁边提供SHA256文件。','',
       '## 数据、功能与迁移','',
       '607,079细胞、26,634条marker、19条候选关联、3,800条搭档及53,006条富集结果逐字段核对一致；38张候选图片和marker TSV与源文件一致。',
       'MySQL/SQLite对照未发现已测试的数据、筛选、分页或排序差异。SQLite文字marker排序使用NOCASE兼容现有ASCII标签。',
       '最终同一个ZIP已在Windows和WSL Ubuntu使用start.bat/start.sh完成离线启动、停止、中文及空格路径迁移、环境重建和再次启动；迁移前后数据库哈希不变。两个测试实例均已停止。',
       '运行目录采用按位置、解释器和依赖生成的独立环境标识，迁移时不需要重命名或删除旧环境。',
       'Edge桌面/手机图表、过滤、CSV下载和导航通过。Chrome受到机器强制配置目录策略限制，无法隔离启动，明确列为阻塞，未算作通过。','',
       '## 查询速度','',
       '同一Python/Django版本，每项预热1次后测量5次的中位数；两个后端关闭DEBUG查询记录，未改原服务设置。',
       '| 后端操作 | MySQL（毫秒） | SQLite（毫秒） |','|---|---:|---:|']
for name,values in reports['comparison']['timings'].items():
    lines.append(f"| {name} | {values['mysql']['median_ms']:.2f} | {values['sqlite']['median_ms']:.2f} |")
lines += ['', 'SQLite的供者及marker查询较快，全体统计略慢；本次主要收益是去掉独立MySQL服务及部署时的数据导入。', '',
          '### 独立记录的HTTP响应','',
          '以下包含服务器和序列化开销，原站为Django开发服务，SQLite版为Waitress，不能把差异全归因于数据库。HTML/API响应时间不等于浏览器完整首屏时间。','',
          '| 页面/API | MySQL原站（毫秒） | SQLite版（毫秒） |','|---|---:|---:|']
http=reports['comparison']['http_timings_separate']
for name in http['mysql_devserver']:
    lines.append(f"| {name} | {http['mysql_devserver'][name]['median_ms']:.2f} | {http['sqlite_waitress'][name]['median_ms']:.2f} |")
lines += ['', '## 使用与范围','',
          '迁移时复制ZIP并解压即可；Windows双击start.bat，Linux运行sh start.sh。目标机器需要64位Python3.12及venv/ensurepip；依赖已随包携带，无需联网下载。Python3.13未作为本次实际运行环境。',
          '代码、数据、静态资源、离线安装包分目录存放，运行时文件全部在.runtime下，ZIP不包含虚拟环境、私有配置、研究对象或MySQL文件。',
          '保留原始表达矩阵未导入的状态。当前为本地独立发布/对照版本，未更新正式站点；公网HTTPS、受支持依赖版本和地区网络仍需部署时另行验证。','',
          '证据：full-data-verification.json、final-comparison/、browser/、relocation-windows-final3.json、relocation-linux-final3.json、final-status.json。历史失败与修复过程保留在原日志中，当前结果以上述最终文件为准。',
          '原始操作记录：工作区根目录change.log。']
(REPORTS/'comparison.md').write_text('\n'.join(lines)+'\n',encoding='utf-8')
audit(f'FINAL PASS: independent SQLite release {archive.name}, archiveSHA256={archive_hash}; actualfinalZIP Windows+LinuxwrapperrelocationPASS; EdgePASS; Chromepolicyblocked; MySQLunchanged; sites8000/8001HTTP200. Evidence=local_env/reports/sqlite-release/comparison.md.')
print(json.dumps(result,indent=2))
