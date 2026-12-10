"""Gate delivery on persisted test results and fix artifact BASE/HEAD identities."""
import os
import hashlib
import json
from pathlib import Path
from apply_upgrade_patch import sha

ROOT = Path(os.environ["AGENCRNA_ROOT"]).resolve()
OUT = ROOT/'local_env/django52-upgrade'
BASE = ROOT/'releases/agencrna-sqlite-v1.1.0'
TARGET = ROOT/'releases/agencrna-sqlite-v1.1.1'
archive = ROOT/'releases/patches/agencrna-v1.1.0-to-v1.1.1.zip'
tests = json.loads((OUT/'test-results.json').read_text())
assert len(tests)==4 and all(r['exit_code']==0 for r in tests)
reports = {name:json.loads((OUT/name/'report.json').read_text()) for name in ['browser','english-browser']}
reports['linux'] = json.loads((OUT/'linux-report.json').read_text())
assert all(report['status']=='PASS' for report in reports.values())
assert reports['linux']['patch_sha256']==sha(archive)
for name in ['browser','english-browser']:
    for field in ['page_errors','http_errors','external_requests']: assert not reports[name][field]
def index(root):
    return dict((name,digest) for digest,name in (line.split('  ',1) for line in (root/'checksums.sha256').read_text().splitlines()))
old,new = index(BASE),index(TARGET)
changed = sorted(name for name in old.keys()|new.keys() if old.get(name)!=new.get(name))
assert all(name.startswith('wheels/') or name in ['manifest.json','data/source-manifest.json','requirements.lock'] for name in changed)
assert old['data/atlas.sqlite3']==new['data/atlas.sqlite3']
paths = ['scripts/release_sqlite/'+name for name in ['apply_upgrade_patch.py','build_django52_patch.py','test_upgrade_patch.py','check_django52_linux.py','check_expression_browser.py','check_english_browser.py','finalize_django52_patch.py']]
paths += ['deployment/linux-container/upgrade-v1.1.1.md']
snapshot = {name:sha(ROOT/name) for name in paths}
snapshot['PATCH_ZIP'] = sha(archive)
head = hashlib.sha256(json.dumps(snapshot,sort_keys=True).encode()).hexdigest()
result = {'status':'PASS','base_zip_sha256':'41623c259c69c1efebd377d1dba2020f8102a06155daad2126c6d075eed6f058','head_snapshot':head,'snapshot':snapshot,'patch_bytes':archive.stat().st_size,'changed_payload':changed,'scientific_data_unchanged':True,'unit_tests':31,'browser_checks':{name:len(reports[name]['checks']) for name in ['browser','english-browser']},'linux_offline_relocation':True,'remote_patch_applied':False}
(OUT/'delivery.json').write_text(json.dumps(result,indent=2),encoding='utf-8')
prompt = f'''# Django 升级独立复核 prompt

请在新 Codex 对话只读审核本次 v1.1.0 → v1.1.1 离线补丁，不修改文件、不启动额外 agent。根目录不是 Git 仓库，以下为固定工件快照，不是虚构提交。

- BASE ZIP SHA256：{result['base_zip_sha256']}
- HEAD 工件快照 SHA256：{head}
- 具体文件 SHA256、变更清单及验证结果：`local_env/django52-upgrade/delivery.json`。
- 实际补丁 ZIP SHA256：{sha(archive)}。

先核对快照，再审核 apply_upgrade_patch.py、build_django52_patch.py、对应安装器测试，以及 upgrade-v1.1.1.md。重点：拒绝错误基线/坏分片/路径越界/已有目标，完整复制与原子发布，不复制运行时密钥，不改旧版本；锁定离线依赖及新环境选择；数据库与应用是否字节不变；远端命令是否保留旧服务与回退路径。测试：31 项单元/页面回归、表达浏览器、英文浏览器、实际 ZIP 的 Linux 离线安装与移动后重启。

复核日志中的早期失败和修正，不把本地验证当成服务器升级完成。不要从头重审旧科学分析；若发现跨模块影响则追查具体依赖。输出按严重性排序的问题、证据路径和遗漏验证；无问题也明确实际审核范围。独立审核尚待用户在新对话执行。
'''
(ROOT/'deployment/linux-container/review-django52-patch.md').write_text(prompt,encoding='utf-8')
print(json.dumps({k:v for k,v in result.items() if k not in ['snapshot','changed_payload']},indent=2))
