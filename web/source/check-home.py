# SPDX-License-Identifier: AGPL-3.0-only
"""Run the built homepage in Playwright Chromium. Set CHROMIUM to override the browser."""
import os
from pathlib import Path
from playwright.sync_api import sync_playwright

WEB = Path(__file__).resolve().parents[1]


def check(browser, width, slug):
    tr = slug == 'tr'
    page = browser.new_page(viewport={'width': width, 'height': 850}, reduced_motion='reduce')
    errors = []
    page.on('pageerror', lambda e: errors.append(str(e)))
    page.on('requestfailed', lambda req: errors.append(req.url[:120]))
    page.set_default_timeout(25000)
    page.goto((WEB / (slug + '.html')).as_uri(), timeout=90000)
    page.evaluate('document.fonts.ready')
    assert page.evaluate('document.body.scrollWidth <= innerWidth')
    assert page.evaluate('document.querySelectorAll("[id]").length === new Set([...document.querySelectorAll("[id]")].map(e=>e.id)).size')
    assert page.locator('#ph-chart circle').count() == 41
    assert page.locator('#ph-steps details').count() == 5

    def picked():
        return float(page.locator('#ph-picked').text_content().replace(',', '.'))

    assert picked() == 0.13428172
    page.locator('#ph-original').click()
    assert picked() == 0.04463915
    page.locator('#ph-half').check()
    assert picked() == 0.02231957
    page.locator('#ph-reverse').check()
    assert picked() < 0.001
    page.locator('#ph-fresh').check()
    assert picked() == 0.13428172
    page.locator('#ph-half').uncheck()
    assert picked() == 0.26856345
    page.locator('#ph-radius').press('Home')
    assert picked() == 0.44337707
    page.locator('#ph-reset').click()
    assert picked() == 0.13428172
    assert page.evaluate("""() => {
        const input = document.getElementById('ph-radius');
        for (const [i,row] of study.normalization.entries()) {
          input.value=i+1;
          input.dispatchEvent(new Event('input'));
          const value=Number(document.getElementById('ph-picked').textContent.replace(',','.'));
          if(Math.abs(row.dense-value)>5.1e-9) return false;
        }
        return true;
    }""")
    page.locator('#ph-next').click()
    for i in [3, 4, 5, 1]:
        page.locator('#ph-next').evaluate('e=>e.click()')
        assert page.locator('#ph-steps details[open] summary span').all_text_contents() == [str(i)]
    assert page.locator('#studies .ph-path').count() == 7
    for route in page.locator('.ph-path').all():
        route.locator('summary').evaluate('e=>{if(!e.parentElement.open)e.click()}')
        page.evaluate('new Promise(resolve=>requestAnimationFrame(()=>requestAnimationFrame(()=>resolve())))')
        assert page.locator('.ph-path[open]').count() == 1
        assert route.locator('ol li').count() == 3
        assert route.locator('.ph-route').is_visible()
        assert route.locator('.ph-route').evaluate("""e => {
            const box=e.getBoundingClientRect();
            return box.right <= innerWidth+1 && box.bottom <= document.getElementById("papers").getBoundingClientRect().top+1;
        }""")
    print(width, slug, 'energy and study controls passed', flush=True)
    for paper, count in [('corrected', 3), ('shell', 8), ('cavities', 6), ('kerr', 4)]:
        card = page.locator('#pdf-' + paper)
        expected = card.get_attribute('data-paper-file')
        assert expected == ('shell-tr' if tr and paper == 'shell' else paper)
        pdf = card.locator('.pr-cover').get_attribute('href')
        assert (WEB / pdf).read_bytes().startswith(b'%PDF')
        card.locator('.pr-cover').click()
        page.locator('#paper-reader[open]').wait_for()
        assert page.locator('#pr-save').get_attribute('href') == pdf
        for index in range(1, count+1):
            if index > 1:
                page.locator('#pr-next').evaluate('el=>el.click()')
            page.locator('#pr-page').evaluate('el=>el.decode()')
            assert page.locator('#pr-page').get_attribute('src') == f'papers/{expected}-{index}.webp'
            assert page.locator('#pr-pdf').get_attribute('href') == pdf + '#page=' + str(index)
        assert page.locator('#pr-next').is_disabled()
        page.keyboard.press('ArrowLeft')
        assert page.locator('#pr-pdf').get_attribute('href').endswith('#page='+str(count-1))
        page.locator('#pr-more').click()
        assert '125' in page.locator('#pr-fit').text_content()
        page.keyboard.press('Escape')
        page.wait_for_function("!location.hash.startsWith('#pdf-') && !document.querySelector('dialog[open]')")
    page.locator('#present').click()
    assert page.locator('#deck[open]').count() == 1
    assert page.locator('#number').text_content() == '01 / 50'
    page.keyboard.press('Escape')
    page.locator('#study-thermal summary').evaluate('e=>{if(!e.parentElement.open)e.click()}')
    page.locator('#study-thermal .btn').click()
    page.locator('#thermal-vqe').wait_for()
    assert not errors, errors
    print(width, slug, 'all reader pages, original slides and thermal experiment passed', flush=True)
    page.close()


if __name__ == '__main__':
    with sync_playwright() as pw:
        browser = pw.chromium.launch(executable_path=os.environ.get('CHROMIUM'))
        for test in [(1280, 'index'), (390, 'tr')]:
            check(browser, *test)
        browser.close()
