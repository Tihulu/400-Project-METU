# SPDX-License-Identifier: AGPL-3.0-only
"""Exercise all three built pages on localhost. Use CHROMIUM for a local executable."""
import csv
from functools import partial
from http.server import SimpleHTTPRequestHandler, ThreadingHTTPServer
import math
import os
from pathlib import Path
import sys
from threading import Thread
from playwright.sync_api import sync_playwright

WEB = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(WEB.parent))
from further.source_bands import records, peak_hz

DATA = records()


class Quiet(SimpleHTTPRequestHandler):
    def log_message(self, *args):
        pass


def visit(page, base, path):
    get = lambda key: page.locator('#st-'+key)
    val = lambda key: float(get(key).get_attribute('data-value'))
    page.goto(base+path+'#source-bands')
    get('band-plot').wait_for()
    assert math.isclose(val('freq'),peak_hz(10),rel_tol=1e-8)
    assert get('sample').input_value() == 'v404_486'
    rendered=page.evaluate('Stellar.bands')
    assert len(rendered)==len(DATA)
    for row, expected in zip(rendered, DATA):
        for k, v in expected.items():
            if isinstance(v,(float,int)):
                assert math.isclose(row[k],v,rel_tol=1e-14), (k,row[k],v)
            else:
                assert row[k]==v, (k,row[k],v)
    assert page.locator('#st-band-plot [data-record]').count() == len(DATA)
    assert not get('adopt').is_disabled()
    for name in ('v404','cygnus','gaia','m87','sgr'):
        get('object').select_option(name)
        group=[r for r in DATA if r['source']==name]
        assert get('band-rows').locator('tr').count()==len(group)
        for row in group:
            get('sample').select_option(row['id'])
            assert math.isclose(val('srcpeak'),row['peak_hz'])
            assert math.isclose(val('ratio'),row['ratio'])
            assert math.isclose(val('value'),row['value'])
            assert get('paper').get_attribute('href')==row['url']
            assert ('<' in get('value').inner_text()) == bool(row['limit'])
    assert math.isclose(val('freq'),peak_hz(10),rel_tol=1e-8)
    get('sample').select_option('sgr_220')
    get('adopt').click()
    assert get('adopt').is_disabled()
    assert math.isclose(val('freq'),peak_hz(4297000),rel_tol=1e-8)
    get('sed').click()
    shown = page.locator('#st-band-plot [data-record]').evaluate_all('a=>a.map(el=>el.dataset.record)')
    assert set(shown)=={r['id'] for r in DATA if r['kind']!='band' and r['value_unit']!='Jy/beam'}
    get('sample').select_option('sgr_f1')
    page.reload()
    get('band-plot').wait_for()
    assert get('sample').input_value()=='sgr_f1',page.url
    assert get('sed').get_attribute('aria-pressed')=='true'
    get('band-data').locator('summary').click()
    assert page.evaluate('document.documentElement.scrollWidth <= innerWidth+1')
    for key in ('sed','gap'):
        get(key).click()
        assert page.evaluate("""() => [...document.querySelectorAll('#st-band-plot text')].every(node=>{
          const r=node.getBBox(), w=node.ownerSVGElement.viewBox.baseVal.width;
          return r.x>=-3 && r.x+r.width<=w+3;
        })"""), (path,key)
    with page.expect_download() as download:
        get('bands-csv').click()
    with download.value.path().open(encoding='utf-8') as f:
        csv_rows = list(csv.DictReader(f))
    assert len(csv_rows)==len(DATA)
    for row, expected in zip(csv_rows, DATA):
        for k, v in expected.items():
            if isinstance(v,(float,int)):
                assert math.isclose(float(row[k]),v)
            else:
                assert row[k]==(v or '')
    print(path, '29 records, all values, model, SED, CSV, reload and width OK',flush=True)


if __name__=='__main__':
    with ThreadingHTTPServer(('127.0.0.1',0),partial(Quiet,directory=str(WEB))) as host:
        Thread(target=host.serve_forever,daemon=True).start()
        try:
            with sync_playwright() as pw:
                browser=pw.chromium.launch(executable_path=os.getenv('CHROMIUM'))
                for folder in ('observatory/','lab/',''):
                    for lang,width in [('index',1280),('tr',320)]:
                        errors=[]
                        page=browser.new_page(viewport={'width':width,'height':920},reduced_motion='reduce')
                        page.set_default_timeout(10000)
                        page.on('pageerror',lambda e: errors.append(str(e)))
                        visit(page,f'http://127.0.0.1:{host.server_port}/',folder+lang+'.html')
                        assert not errors,errors
                        page.close()
                browser.close()
        finally:
            host.shutdown()
