import json
from playwright.sync_api import sync_playwright
import environment as env

out = env.ENV_DIR / "reports/candidate-browser"
with sync_playwright() as p:
    browser = p.chromium.launch(channel="chrome", headless=True)
    page = browser.new_page(viewport={"width": 390, "height": 844})
    page.goto("http://127.0.0.1:8000/agencrna/aging-ncrna/", wait_until="networkidle")
    result = page.evaluate("""() => ({width:innerWidth,scrollWidth:document.documentElement.scrollWidth,
      overflow:Array.from(document.querySelectorAll('body *')).filter(el=>!el.closest('.table-responsive')).map(el=>{
        const r=el.getBoundingClientRect();return {tag:el.tagName,classes:el.className,left:r.left,right:r.right,width:r.width};
      }).filter(r=>r.left<0 || r.right>innerWidth).slice(0,25)})""")
    page.screenshot(path=str(out / "mobile-layout-before.png"), full_page=True)
    (out / "mobile-layout-before.json").write_text(json.dumps(result,indent=2),encoding="utf-8")
    print(json.dumps(result,indent=2))
    browser.close()
