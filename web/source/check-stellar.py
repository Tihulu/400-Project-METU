# SPDX-License-Identifier: AGPL-3.0-only
"""Cross-check the three published stellar panels against the Python calculations."""
import csv
import os
import sys
from pathlib import Path
from math import isclose
from functools import partial
from http.server import SimpleHTTPRequestHandler, ThreadingHTTPServer
from threading import Thread

from playwright.sync_api import sync_playwright

WEB = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(WEB.parent))
from further.stellar import SOLAR, case, shadow
from lab.scale import shell


class Handler(SimpleHTTPRequestHandler):
    def log_message(self, *args):
        pass


def check(p, base, lang, width):
    name = 'index.html' if lang == 'en' else 'tr.html'
    field = lambda k:p.locator('#st-'+k)
    val = lambda k:float(field(k).get_attribute('data-value'))
    def plots():
        p.evaluate("document.fonts.ready")
        assert p.evaluate("document.documentElement.scrollWidth <= innerWidth"), (p.url,width)
        for k in ('wave','trials','obschart'):
            if field(k).is_visible():
                assert field(k).evaluate('s => s.clientHeight>45 && !/NaN|undefined|Infinity/.test(s.innerHTML)'), k
        assert field('trials').locator('circle').count()==48
    def snap(k, css):
        folder = os.getenv('STELLAR_SNAPSHOTS')
        if folder:
            p.locator(css).screenshot(path=f'{folder}/{k}{width}.png')
    def target(m):
        d=case(m)
        assert isclose(val('freq'), d['peak_Hz'],rel_tol=1e-8), (val('freq'),d)
        if d['ogle'] is None:
            assert not field('ogle').is_visible()
        else:
            assert isclose(val('ogle'),d['ogle'][0],rel_tol=1e-7)
        plots()
    def choose(m):
        group='#observations ' if p.locator('#st-suns').count() else ''
        p.locator(f'{group}[data-star="{m}"]').click()
        target(m)
    p.goto(base+name+'?skyMass=star#sky-lab')
    field('title').wait_for()
    target(10)
    snap('main','.sk-box')
    assert isclose(val('fp'),case(10)['plasma_Hz'],rel_tol=1e-7)
    field('dilute').click()
    assert val('fp')<val('freq')
    field('voyager').click()
    assert val('fp')>val('freq')
    p.locator('#sk-suns').fill("50")
    target(50)
    choose(21.2)
    choose(4297000)
    assert str(round(shadow()['predicted_uas'],2)).replace('.', ',' if lang=='tr' else '.') in field('obs').inner_text()
    choose(32.7)
    assert field('obschart').locator('circle').count()==4
    field('link').click()
    field('shell').wait_for()
    target(32.7)
    assert field('errors').is_visible()
    field('rv').locator('summary').click()
    assert field('rvrows').locator('tr').count()==4
    plots()
    field('rv').locator('summary').click()
    snap('lab','#observations')
    field('send').click()
    assert isclose(float(p.locator('#sk-mass').input_value())/SOLAR,32.7)
    p.locator('#sky-lab [data-star="21.2"]').click()
    target(32.7)
    field('transfer').click()
    target(21.2)
    choose(32.7)
    assert isclose(val('exact'),shell(32.7).exact,rel_tol=1e-9)
    field('wall').press('End')
    assert p.locator('#wall').input_value()=='39'
    assert isclose(val('exact'),shell(32.7,x=10).exact,rel_tol=1e-9)
    field('samples').select_option('256')
    assert isclose(val('median'),shell(32.7,x=10,shots=256).median,rel_tol=1e-9)
    choose(10)
    field('suns').fill('20')
    target(20)
    field('suns').fill('')
    assert field('invalid').is_visible() and not p.locator('#stellar').is_visible()
    choose(4297000)
    field('shadow').locator('summary').click()
    plots()
    snap('eht','.st-pair')
    for s, expected in [(256,.008463542),(1024,.003580729),(4096,.003519694),(16384,.003445943)]:
        field('budget').select_option(str(s))
        assert isclose(val('vqe'),expected,rel_tol=1e-6)
        field('run').click()
        assert 'Monte Carlo' in field('local').inner_text()
        with p.expect_download() as e:field('dl').click()
        with e.value.path().open() as f: rows=list(csv.DictReader(f))
        assert len(rows)==24 and int(rows[0]['shots_per_setting'])==s
        assert isclose(sum(float(r['vqe']) for r in rows)/24,val('vqe'))
    field('ne').fill('-17')
    p.reload()
    field('shell').wait_for()
    assert field('budget').input_value()=='16384' and float(field('ne').input_value())==-17
    target(4297000)
    field('link').click()
    field('title').wait_for()
    target(4297000)
    p.locator('[data-preset="star"]').click()
    target(10)
    snap('star','#stellar')
    choose(32.7)
    p.locator('[data-preset="radio"]').click()
    assert not p.locator('#stellar').is_visible() and 'RAE-2' in p.locator('#obs-title').inner_text()
    print(lang,width,'· guide → clean shell → observatory, numerical checks, controls and exports OK',flush=True)


if __name__=='__main__':
    with ThreadingHTTPServer(('127.0.0.1',0),partial(Handler,directory=str(WEB))) as host:
        Thread(target=host.serve_forever,daemon=True).start()
        try:
            with sync_playwright() as pw:
                browser=pw.chromium.launch(executable_path=os.getenv('CHROMIUM'))
                for lang,width in [('en',1360),('tr',375),('en',320),('tr',850)]:
                    p=browser.new_page(viewport={'width':width,'height':940},reduced_motion='reduce')
                    p.set_default_timeout(30000)
                    errors=[]
                    p.on('pageerror',lambda e: errors.append(str(e)))
                    p.on('response',lambda r: errors.append(r.url) if r.status>=400 else None)
                    try:
                        check(p,f'http://127.0.0.1:{host.server_port}/',lang,width)
                    finally:
                        assert not errors,errors
                    p.close()
                browser.close()
        finally:
            host.shutdown()
