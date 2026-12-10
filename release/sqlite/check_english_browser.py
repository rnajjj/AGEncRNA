"""Check every candidate figure URL and visible website text under Chinese locale."""
import json
import os
from pathlib import Path
import re
import sqlite3
from urllib.parse import urlsplit
from playwright.sync_api import sync_playwright

ROOT=Path(os.environ["AGENCRNA_ROOT"]).resolve()
OUT=Path(os.environ.get('AGENCRNA_BROWSER_REPORT',str(ROOT/'local_env/reports/expression-release/english-browser')))
OUT.mkdir(parents=True,exist_ok=True)
RELEASE=Path(os.environ.get('AGENCRNA_BROWSER_RELEASE',str(ROOT/'releases/agencrna-sqlite-v1.1.0')))
ORIGIN=os.environ.get('AGENCRNA_BROWSER_ORIGIN','http://127.0.0.1:8002')
db=sqlite3.connect((RELEASE/'data/atlas.sqlite3').as_uri()+'?mode=ro',uri=True)
candidates=list(db.execute('SELECT candidate_key,gene,analysis_unit FROM aging_ncrna_candidate ORDER BY candidate_key'))
db.close()
labels=json.loads((RELEASE/'data/english-plot-text.json').read_text())
assert len(labels)==38 and not re.search(r'[\u3400-\u9fff]',json.dumps(labels,ensure_ascii=False))
report={'status':'RUNNING','checks':[],'images':[],'page_errors':[],'external_requests':[],'http_errors':[]}
try:
    with sync_playwright() as pw:
        browser=pw.chromium.launch(channel='msedge',headless=True,args=['--no-proxy-server'])
        for mode,width in [('desktop',1440),('mobile',390)]:
            context=browser.new_context(viewport={'width':width,'height':1000},locale='zh-CN')
            def route(r):
                if urlsplit(r.request.url).hostname not in ('127.0.0.1','localhost'):
                    report['external_requests'].append(r.request.url);r.abort()
                else:r.continue_()
            context.route('**/*',route)
            page=context.new_page();page.set_default_timeout(120000)
            page.on('pageerror',lambda e:report['page_errors'].append(str(e)))
            page.on('response',lambda r:report['http_errors'].append([r.url,r.status]) if r.status>=400 else None)
            routes=['/agencrna/homepage/','/agencrna/allcells/','/agencrna/catalog/','/agencrna/aging-ncrna/','/agencrna/about/']
            routes += ['/agencrna/aging-ncrna/'+key+'/' for key,_,_ in candidates]
            for path in routes:
                response=page.goto(ORIGIN+path,wait_until='networkidle')
                assert response.status==200
                assert page.locator('html').get_attribute('lang')=='en'
                visible=page.locator('body').inner_text()
                assert not re.search(r'[\u3400-\u9fff]',visible),(path,'Chinese visible text')
                attributes=page.evaluate("""() => [...document.querySelectorAll('[title],[alt],[aria-label],[placeholder]')]
                    .flatMap(e=>['title','alt','aria-label','placeholder'].map(a=>e.getAttribute(a)||''))""")
                assert not re.search(r'[\u3400-\u9fff]','\n'.join(attributes)),path
                urls=page.locator('img[src*="/aging_ncrna/"]').evaluate_all('(imgs)=>imgs.map(i=>i.src)')
                for url in urls:
                    assert '/2026-09-25_en_v1/' in url,url
                    report['images'].append(url)
                assert page.locator('img[src*="/aging_ncrna/"]').evaluate_all('(imgs)=>imgs.every(i=>i.complete && i.naturalWidth>0)')
                if '/nc_e0fb3b532bb7c9938205/' in path:
                    page.screenshot(path=str(OUT/f'{mode}-CASC9-english.png'),full_page=True)
                report['checks'].append({'mode':mode,'path':path,'visible_language':'en','browser_locale':'zh-CN'})
            context.close()
        browser.close()
    assert len(set(report['images']))==38
    assert not report['page_errors'] and not report['external_requests'] and not report['http_errors']
    report['status']='PASS'
except Exception as exc:
    report['status']='FAIL';report['error']=repr(exc)
    raise
finally:
    (OUT/'report.json').write_text(json.dumps(report,indent=2),encoding='utf-8')
    print(json.dumps({k:v for k,v in report.items() if k not in ('checks','images')},indent=2))
    print('Page checks:',len(report['checks']),'Unique English images:',len(set(report['images'])))
