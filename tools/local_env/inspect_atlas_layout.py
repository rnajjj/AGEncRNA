"""Read-only atlas layout and browser-error diagnostics."""
import json
from playwright.sync_api import sync_playwright

origin = 'http://127.0.0.1:8000'
report = []
with sync_playwright() as pw:
    browser = pw.chromium.launch(channel='chrome', headless=True)
    for width in [1440]:
        page = browser.new_page(viewport={'width': width, 'height': 900})
        errors = []
        page.on('pageerror', lambda error: errors.append({'message': str(error), 'stack': error.stack}))
        for path in ['/agencrna/homepage/']:
            errors.clear()
            page.goto(origin + path, wait_until='networkidle')
            result = page.evaluate('''() => ({
              width: innerWidth, scroll: document.documentElement.scrollWidth,
              overflow: [...document.querySelectorAll('.hero-content,.hero-content p,.hero-content h1,.navbar,.navbar-brand,.navbar-toggler,.container,.row')].map(e=>({tag:e.tagName,id:e.id,classes:e.className,left:e.getBoundingClientRect().left,right:e.getBoundingClientRect().right,width:e.getBoundingClientRect().width,style:getComputedStyle(e).cssText,transform:getComputedStyle(e).transform,marginLeft:getComputedStyle(e).marginLeft,paddingLeft:getComputedStyle(e).paddingLeft,display:getComputedStyle(e).display})),
              qc: [...document.querySelectorAll('#metric-select-qc2, #qc-plot')].map(e=>({id:e.id,parent:e.parentElement.outerHTML.slice(0,400)})),
              resourceTiming: performance.getEntriesByType('resource').map(r=>({name:r.name,duration:r.duration})), navigation: performance.getEntriesByType('navigation').map(r=>({duration:r.duration,requestStart:r.requestStart,responseStart:r.responseStart,dnsStart:r.domainLookupStart,dnsEnd:r.domainLookupEnd,connectStart:r.connectStart,connectEnd:r.connectEnd,dom:r.domContentLoadedEventEnd,load:r.loadEventEnd}))
            })''')
            result.update(url=page.url, errors=list(errors))
            report.append(result)
            print(json.dumps(result), flush=True)
        page.close()
    browser.close()
from pathlib import Path
Path('local_env/reports/atlas-layout-inspection.json').write_text(json.dumps(report, indent=2), encoding='utf-8')
print(json.dumps(report, indent=2))
