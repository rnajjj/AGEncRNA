"""Exercise the local atlas in a real browser with external resources blocked."""
import argparse
import json
import time
from urllib.parse import urlsplit
from playwright.sync_api import sync_playwright, expect
import environment as env

parser = argparse.ArgumentParser()
parser.add_argument('--channel', choices=['chrome', 'msedge'], default='chrome')
parser.add_argument('--require-markers', action='store_true')
args = parser.parse_args()
out = env.ENV_DIR / 'reports/atlas-browser' / args.channel
out.mkdir(parents=True, exist_ok=True)
origin = 'http://127.0.0.1:8000'
report = dict(channel=args.channel, checks=[], external_requests=[], page_errors=[], failed_requests=[], http_errors=[])
env.audit(f'Atlas browser checks started: {args.channel}; all external page requests blocked.')
try:
    with sync_playwright() as pw:
        browser = pw.chromium.launch(channel=args.channel, headless=True, args=['--no-proxy-server'])
        report['version'] = browser.version
        for mode, width in [('desktop', 1440), ('mobile', 390)]:
            context = browser.new_context(viewport={'width': width, 'height': 1000 if mode == 'desktop' else 844})
            context.set_default_timeout(60000)
            def intercept(route):
                parts = urlsplit(route.request.url)
                if parts.scheme in ('http', 'https') and parts.netloc != '127.0.0.1:8000':
                    report['external_requests'].append(route.request.url)
                    route.abort()
                else:
                    route.continue_()
            context.route('**/*', intercept)
            page = context.new_page()
            page.on('pageerror', lambda error: report['page_errors'].append({'url': page.url, 'message': str(error), 'stack': error.stack}))
            page.on('requestfailed', lambda req: report['failed_requests'].append({'url': req.url, 'failure': req.failure}))
            page.on('response', lambda res: report['http_errors'].append({'url': res.url, 'status': res.status}) if res.status >= 400 else None)
            for name in ['homepage', 'catalog', 'about', 'allcells']:
                started = time.monotonic()
                response = page.goto(f'{origin}/agencrna/{name}/', wait_until='networkidle')
                assert response.status == 200
                check = dict(mode=mode, page=name, load_seconds=round(time.monotonic()-started, 2))
                if name == 'homepage':
                    expect(page.locator('body')).to_contain_text('607079')
                    assert page.locator('img[src*="atlas_2026-09-24"]').evaluate('(img)=>img.complete && img.naturalWidth>0')
                    page.wait_for_function("document.getAnimations().filter(a=>a.effect?.target?.classList.contains('wow')).every(a=>a.playState==='finished')")
                    assert page.locator('.hero-content h1').bounding_box()['x'] >= 0
                    if mode == 'mobile':
                        page.get_by_role('button', name='Toggle navigation').click()
                        expect(page.locator('#collapsibleNavbar')).to_be_visible()
                        page.wait_for_function("document.querySelector('#collapsibleNavbar').classList.contains('show')")
                        page.get_by_role('button', name='Toggle navigation').click()
                        expect(page.locator('#collapsibleNavbar')).not_to_be_visible()
                elif name == 'catalog':
                    expect(page.get_by_role('link', name='View donor', exact=True)).to_have_count(67)
                    donor_url = page.get_by_role('link', name='View donor', exact=True).first.get_attribute('href')
                elif name == 'allcells':
                    page.wait_for_function("typeof fullDataset!=='undefined' && fullDataset.cell_id.length>20000 && echarts.getInstanceByDom(document.getElementById('umap')).getOption().series.length>0")
                    check['sample_cells'] = page.evaluate('fullDataset.cell_id.length')
                    assert 20000 < check['sample_cells'] < 40000
                    expect(page.locator('#projectInfo')).to_contain_text('607079')
                    expect(page.locator('#sample-list-dropdown option')).to_have_count(22)
                    pie = page.evaluate("echarts.getInstanceByDom(document.getElementById('cell-proportion-plot')).getOption().series[0].data")
                    assert len(pie) == 25 and sum(row['value'] for row in pie) == 607079
                    page.locator('a[href="#markerdot"]').click()
                    page.wait_for_function("echarts.getInstanceByDom(document.getElementById('dot-plot'))?.getOption()?.series?.[0]?.data?.length===950")
                    check['marker_dot_rows'] = 950
                    page.locator('a[href="#expression"]').click()
                    expect(page.locator('#expression')).to_contain_text('unavailable')
                    expect(page.locator('#input-gene-featureplot')).to_have_count(0)
                    page.locator('a[href="#markerlist"]').click()
                    page.wait_for_function("$.fn.DataTable.isDataTable('#dynamic-table') && !document.querySelector('#dynamic-table_processing')?.checkVisibility()")
                    check['marker_rows'] = page.evaluate("$('#dynamic-table').DataTable().page.info().recordsTotal")
                    if args.require_markers:
                        assert check['marker_rows'] > 0
                        page.locator('#dynamic-table_filter input').fill('CD14 monocyte')
                        page.wait_for_function("$('#dynamic-table').DataTable().search()==='CD14 monocyte' && $('#dynamic-table').DataTable().page.info().recordsDisplay>0 && $('#dynamic-table').DataTable().rows().data().toArray().every(r=>r.cluster==='CD14 monocyte')")
                    page.locator('a[href="#overview"]').click()
                    expect(page.locator('#expression')).not_to_be_visible()
                check['page_width'] = page.evaluate('document.documentElement.scrollWidth')
                check['viewport'] = width
                page.screenshot(path=str(out / f'{mode}-{name}.png'), full_page=True)
                report['checks'].append(check)
                assert check['page_width'] <= width + 1, check
            page.goto(origin + donor_url, wait_until='networkidle')
            page.wait_for_function("typeof fullDataset!=='undefined' && fullDataset.cell_id.length>0 && echarts.getInstanceByDom(document.getElementById('umap')).getOption().series.length>0")
            counts = page.evaluate('({actual:fullDataset.cell_id.length,expected:atlasSummary.cell_count})')
            assert counts['actual'] == counts['expected']
            report['checks'].append(dict(mode=mode, page='donor', **counts))
            page.screenshot(path=str(out / f'{mode}-donor.png'), full_page=True)
            assert page.evaluate('document.documentElement.scrollWidth <= innerWidth + 1')
            context.close()
        browser.close()
    assert not any(report[key] for key in ['external_requests', 'page_errors', 'failed_requests', 'http_errors'])
    report['status'] = 'PASS'
except Exception as exc:
    report['status'] = 'FAIL'
    report['error'] = repr(exc)
    raise
finally:
    (out / 'report.json').write_text(json.dumps(report, indent=2), encoding='utf-8')
    print(json.dumps(report, indent=2), flush=True)
    env.audit(f"Atlas browser {args.channel}: {report['status']}; evidence={out}.")
