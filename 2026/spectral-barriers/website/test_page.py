"""Browser checks for the self-contained page. Run after building the HTML."""
from pathlib import Path
import os
import numpy as np
import pandas as pd
from playwright.sync_api import sync_playwright
ROOT=Path(__file__).resolve().parents[1]
src=ROOT/'crosscheck'/'data'
def check():
    runs=pd.read_csv(src/'transfer_runs.csv').sort_values('id')
    with sync_playwright() as pw:
        browser=pw.chromium.launch(executable_path=os.environ.get('CHROMIUM'))
        page=browser.new_page()
        errors=[]
        page.on('pageerror',lambda exc:errors.append(str(exc)))
        page.goto((ROOT/'Spectral-Barriers.html').as_uri())
        out=page.evaluate("""() => Array.from({length:1152},(_,id)=>{const s=path(id).series[10];return [...s.w,...s.errors]})""")
        np.testing.assert_allclose(out,runs[['re','im','lr','li','freq_err','lambda_err']].values,rtol=0,atol=2e-14)
        print('Replayed all 1,152 held-out searches in JavaScript')
        p=page.evaluate("""() => Object.entries(data.pairs).map(([k,a])=>[k,a[0],a.slice(1).findIndex(p=>p>=.1)])""")
        expected=pd.read_csv(ROOT/'weighted_bound.csv')
        assert len(p)==len(expected)==288
        for (k,b,i),r in zip(p,expected.itertuples()):
            assert k==f'{r.spin:.2f}/{r.sign}/{r.method}/{r.n}' and b==r.necessary_calls
            assert (pd.isna(r.first_passing_scan) and i==-1) or 2**(i+2)-1==r.first_passing_scan
        for width in [320,375,430,768,960,1280,1536]:
            page.set_viewport_size(dict(width=width,height=890))
            page.evaluate("render()")
            assert page.evaluate('document.documentElement.scrollWidth <= innerWidth'),width
            for n in range(6):
                page.locator('#nodes').fill(str(n))
                assert page.inner_text('#nLabel')=='n = '+str(8*2**n)
            for family in [0,1,-1]:
                page.click(f'#branches button[data-v="{family}"]')
                g=runs if not family else runs[runs.sign==family]
                for i,key in enumerate(['hit','strict']):
                    page.click(f'#targets button[data-v="{i}"]')
                    for letter,policy in zip('ab',['baseline','hybrid']):
                        t=g[g.policy==policy]
                        assert page.inner_text('#h'+letter)==f'{t[key].sum()} / {len(t)}'
                        assert page.inner_text('#g'+letter)==f'{t.cx.mean():,.0f}'
            page.select_option('#basis','integral')
            page.select_option('#spin','0.50')
            page.select_option('#family','-1')
            page.select_option('#size','256')
            page.locator('#degree').fill('25')
            assert '33,554,431' in page.inner_text('#dLabel')
            page.select_option('#rFamily','1')
            page.select_option('#rSpin','0.48')
            page.select_option('#seed','13048')
            page.select_option('#policy','0')
            assert page.inner_text('#runID')=='Run 575'
            page.locator('#round').fill('3')
            assert '1,920 shots' in page.inner_text('#roundLabel')
            page.click('#failure')
            assert '1% miss' in page.inner_text('#status')
            assert page.evaluate('document.documentElement.scrollWidth <= innerWidth')
        assert not errors,errors
        print('Checked 288 spectral pairs, six contrasts, replay and layout at seven widths.')
        browser.close()
if __name__=='__main__': check()
