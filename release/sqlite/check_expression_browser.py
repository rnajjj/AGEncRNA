"""Real-browser expression checks against the independent local v1.1 preview."""
import json
import os
from pathlib import Path
import time
import sqlite3
from urllib.parse import urlsplit
from playwright.sync_api import sync_playwright, expect
expect.set_options(timeout=60000)

ROOT=Path(os.environ["AGENCRNA_ROOT"]).resolve()
OUT=Path(os.environ.get('AGENCRNA_BROWSER_REPORT',str(ROOT/'local_env/reports/expression-release/browser')))
OUT.mkdir(parents=True,exist_ok=True)
ORIGIN=os.environ.get('AGENCRNA_BROWSER_ORIGIN','http://127.0.0.1:8002')
report={'checks':[],'page_errors':[],'external_requests':[],'http_errors':[]}
db=sqlite3.connect((ROOT/'releases/agencrna-sqlite-v1.1.0/data/atlas.sqlite3').as_uri()+'?mode=ro',uri=True)
zero_gene=db.execute('SELECT name FROM expression_gene WHERE nnz=0 LIMIT 1').fetchone()[0]
db.close()
try:
    with sync_playwright() as pw:
        browser=pw.chromium.launch(channel='msedge',headless=True,args=['--no-proxy-server'])
        for label,width in [('desktop',1440),('mobile',390)]:
            context=browser.new_context(viewport={'width':width,'height':1000})
            def route(req):
                if urlsplit(req.request.url).hostname not in ('127.0.0.1','localhost'):
                    report['external_requests'].append(req.request.url); req.abort()
                else: req.continue_()
            context.route('**/*',route)
            page=context.new_page()
            page.set_default_timeout(120000)
            page.on('pageerror',lambda error:report['page_errors'].append(str(error)))
            page.on('response',lambda r:report['http_errors'].append([r.url,r.status]) if r.status>=400 and not (r.status==404 and r.url.endswith('/api/expression/')) else None)
            page.goto(ORIGIN+'/agencrna/catalog/',wait_until='networkidle')
            donor=page.get_by_role('link',name='View donor',exact=True).first.get_attribute('href')
            for name,path in [('allcells','/agencrna/allcells/'),('donor',donor)]:
                page.goto(ORIGIN+path,wait_until='networkidle')
                page.wait_for_function("typeof fullDataset!=='undefined' && fullDataset.cell_id.length>0 && echarts.getInstanceByDom(document.getElementById('umap'))?.getOption()?.series?.length>0")
                if name=='allcells': page.locator('a[href="#expression"]').click()
                page.evaluate('expressionCellsReady = false')
                page.locator('#expression-submit').click()
                expect(page.locator('#expression-status')).to_contain_text('finish loading')
                page.evaluate('expressionCellsReady = true')
                page.locator('#expression-gene').fill('CD3D')
                start=time.perf_counter()
                page.locator('#expression-submit').click()
                expect(page.locator('#expression-status')).to_contain_text('Zeros included.')
                elapsed=time.perf_counter()-start
                state=page.evaluate("""() => ({cells:fullDataset.cell_id.length,
                  points:echarts.getInstanceByDom(document.getElementById('expression-feature')).getOption().series[0].data.length,
                  groups:echarts.getInstanceByDom(document.getElementById('expression-distribution')).getOption().series[0].data.length,
                  status:document.getElementById('expression-status').textContent})""")
                assert state['points']==state['cells'] and state['groups']>0,state
                page.locator('#expression-feature').screenshot(path=str(OUT/f'{label}-{name}-expression.png'))
                page.locator('#expression-gene').fill('NOT_A_REAL_GENE_000')
                page.locator('#expression-submit').click()
                expect(page.locator('#expression-status')).to_contain_text('Gene not found')
                assert page.evaluate("(echarts.getInstanceByDom(document.getElementById('expression-feature')).getOption().series || []).length") == 0
                page.locator('#expression-gene').fill('MALAT1')
                page.locator('#expression-submit').click()
                expect(page.locator('#expression-status')).to_contain_text('Zeros included.')
                assert page.evaluate('document.documentElement.scrollWidth <= innerWidth+1')
                if label=='desktop' and name=='allcells':
                    page.locator('#expression-gene').fill(zero_gene)
                    page.locator('#expression-submit').click()
                    expect(page.locator('#expression-status')).to_contain_text('0 expressing cells. Zeros included. Maximum: 0.0000.')
                    page.evaluate(r"""async () => {
                      const r=await fetch('/agencrna/api/full-dataset/?sample=0.1');
                      if (!r.ok) throw new Error('Cannot load batch test cohort');
                      const rows=(await r.text()).trim().split('\n').map(JSON.parse);
                      for (const key of Object.keys(fullDataset)) fullDataset[key]=rows.map(r=>r[key]);
                      expressionCellsReady=true;
                    }""")
                    assert page.evaluate('fullDataset.cell_id.length')>50000
                    page.locator('#expression-gene').fill('CD3D')
                    page.locator('#expression-submit').click()
                    expect(page.locator('#expression-status')).to_contain_text('Zeros included.')
                    assert page.evaluate("echarts.getInstanceByDom(document.getElementById('expression-feature')).getOption().series[0].data.length===fullDataset.cell_id.length")
                    state['multi_batch_cells']=page.evaluate('fullDataset.cell_id.length')
                    state['zero_gene']=zero_gene
                report['checks'].append(dict(mode=label,page=name,seconds=round(elapsed,3),**state))
            context.close()
        browser.close()
    assert not report['page_errors'] and not report['external_requests'] and not report['http_errors'],report
    report['status']='PASS'
except Exception as exc:
    report['status']='FAIL'; report['error']=repr(exc)
    raise
finally:
    (OUT/'report.json').write_text(json.dumps(report,indent=2),encoding='utf-8')
    print(json.dumps(report,indent=2),flush=True)
