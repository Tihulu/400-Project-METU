# SPDX-License-Identifier: AGPL-3.0-only
"""Test the released bilingual study and paper reader. Set CHROMIUM to override the browser."""
import math
import os
from pathlib import Path
from playwright.sync_api import sync_playwright

WEB = Path(__file__).resolve().parents[1]


def exercise(browser, page_name, width):
    tr = page_name == "tr"
    page = browser.new_page(viewport={"width": width, "height": 900}, reduced_motion="reduce")
    errors = []
    page.on("pageerror", lambda e: errors.append(str(e)))
    page.on("requestfailed", lambda req: errors.append(req.url) if "ERR_FILE_NOT_FOUND" in (req.failure or "") else None)
    root = (WEB / (page_name + ".html")).as_uri()
    page.goto(root)
    page.evaluate("document.fonts.ready")
    assert page.locator("html").get_attribute("lang") == ("tr" if tr else "en")
    assert "2022" in page.locator("#origins").inner_text()
    assert "2022" not in page.locator(".hero").inner_text()
    assert not page.locator("#origins").evaluate("el=>el.open")
    assert page.locator(".guide-parts>section:visible").count() == 1
    assert page.locator("#study").is_visible()
    sites = page.locator("#contents .topic-grid a").evaluate_all("els=>els.map(a=>a.href)")
    assert len(set(sites)) == 9
    paired = page.locator("#papers .pr-site").evaluate_all("els=>els.map(a=>a.href)")
    assert len(set(paired)) == 7 and set(paired) <= set(sites)
    assert page.locator(".find-list li").count() == 41
    assert page.locator(".find-list li span a").count() == 82
    assert page.locator(".pr-list article").evaluate_all("els=>els.map(x=>x.id)") == [
        "pdf-energy","pdf-shell","pdf-cavities","pdf-kerr","pdf-ringdown",
        "pdf-crossover","pdf-spectral-barriers"]
    page.locator(".find-link").click()
    page.locator("#find-study").fill("GW250114")
    assert page.locator(".find-list li:visible").count() == 1
    page.locator("#choose-topic").select_option("4")
    assert page.locator(".find-list li:visible").count() == 0
    page.locator(".reset-find").click()
    assert page.locator(".find-list li:visible").count() == 41
    page.locator(".fold-list").click()
    page.locator(".hero .primary").click()
    assert page.url.endswith("#contents")
    page.goto(root + "#origins")
    page.locator("#middle-r").wait_for(state="visible")
    assert "0.2074" in page.locator("#repeat-text").text_content().replace(",",".")
    page.locator("#middle-r").press("End")
    assert "0.1343" in page.locator("#repeat-text").text_content().replace(",",".")
    page.locator(".guide-links [href='#thermal-story']").click()
    page.locator("#mass-scale").wait_for(state="visible")
    assert "6.17" in page.locator("#temp-est").text_content().replace(",",".")
    page.locator("[data-kg]").click()
    assert "?mass=1000000000000" in page.locator("#open-observatory").get_attribute("href")
    assert "University of Cologne" in page.locator("main").text_content()
    assert page.locator('#steps [role=tab]').count() == 5
    assert len(page.evaluate("JSON.parse(document.getElementById('fit-data').textContent)")) == 39
    page.locator(".topic-grid [href='#study']").click()
    page.wait_for_url("**#study")
    # The URL changes before hashchange reveals the selected chapter.
    page.locator("#study").wait_for(state="visible")
    assert page.locator("#prev").is_disabled()
    for i in range(1, 6):
        assert page.locator("#p" + str(i)).is_visible()
        assert page.evaluate("document.documentElement.scrollWidth <= innerWidth")
        if i == 1:
            page.locator("#radius").press("End")
            assert "3.9" in page.locator("#p1 output.r").inner_text().replace(",", ".")
            page.locator("#radius").press("Home")
            assert "1.129050" in page.locator("#scale").inner_text().replace(",", ".")
            page.evaluate("let r = document.getElementById('radius'); r.value = 10; r.dispatchEvent(new Event('input'))")
        if i == 3:
            for j, mask in enumerate([0, 2, 1, 3]):
                page.locator("#weights button").nth(j).click()
                cells = page.locator("#matrix").evaluate("m=>[...m.children].flatMap((c,j)=>c.classList.contains('lit')?[j]:[])")
                assert cells == [6+row*5+(row ^ mask) for row in range(4)]
        if i == 4:
            for n in range(16):
                value = page.evaluate("""n=>{
                    const buttons = [...document.querySelectorAll('#signs button')];
                    buttons.forEach((b,j)=>{if((b.textContent === '−') !== Boolean(n & (8 >> j))) b.click()});
                    return document.getElementById('energy').textContent;
                }""", n)
                signs = [1-2*int(bit) for bit in f"{n:04b}"]
                costs = sum((3+a+2*b+2*a*b)//2 for a,b in zip(signs,signs[1:]))
                assert value.startswith(f"E = {costs} ×")
            page.locator("#minimum").click()
            assert "0.13428172" in page.locator("#energy").inner_text().replace(",", ".")
        if i == 5:
            assert page.locator("#result circle").count() == 40
            assert page.locator("#scan").input_value() == "10"
            for j in range(1, 40):
                actual = page.evaluate("""j=>{
                    const slider = document.getElementById('scan');
                    slider.value = j; slider.dispatchEvent(new Event('input'));
                    return document.getElementById('fit').textContent;
                }""", j)
                assert abs(float(actual.replace(",", ".")) - math.pi/32*(1+25/j)**.25) < 5.1e-10
            page.locator("#views button").nth(1).click()
            assert "10⁻¹⁵" in page.locator("#result").text_content()
        page.locator("#next").click()
    page.wait_for_url("**#geometry-guide")
    page.locator("#study-shell").wait_for(state="visible")
    assert page.locator("#study-shell a").get_attribute("href").endswith("#geometry")
    assert page.locator("#geometry-guide a.go").count() == 3
    assert page.locator("#study-ringdown .go").count() == 1
    page.locator(".guide-links [href='#new-studies']").click()
    page.locator("#kn-primary").wait_for(state="visible")
    assert page.locator("#latest-crossover a[href='2026/crossover/index.html']").is_visible()
    assert page.locator("#pdf-crossover").count() == 1
    assert page.locator("#new-studies a[href='2026/spectral-barriers/index.html']").is_visible()
    assert page.locator("#latest-spectral a[data-read-paper='spectral-barriers']").is_visible()
    assert page.locator("#resources a[href='2026/spectral-barriers/Spectral-Barriers.ipynb']").count() == 1
    assert page.locator("#kn-primary").is_visible()
    page.locator("label[for=kn-tight]").click()
    assert [x.split()[-1] for x in page.locator("#kn-strict .kn-bar").all_text_contents()] == ["32", "48", "42", "94"]
    assert page.locator("#kn-strict").is_visible() and page.locator("#kn-primary").is_hidden()
    page.locator("label[for=kn-main]").click()
    assert [x.split()[-1] for x in page.locator("#kn-primary .kn-bar").all_text_contents()] == ["269", "254", "255", "282"]
    assert page.locator("#resources a[href='2026/crossover/Crossover.ipynb']").count() == 1
    assert page.locator("#study-ringdown a[href$='#tracking']").count() == 1
    assert page.locator("#study-ringdown a[href$='#gate-search']").count() == 1
    assert page.locator("#study-ringdown a[href$='#adaptive-search']").count() == 1
    page.locator(".guide-links [href='#study']").click()
    page.locator("#p5").wait_for(state="visible")
    page.locator(".langs a:not([aria-current])").click()
    page.wait_for_load_state()
    assert page.locator("#p5").is_visible()
    assert page.locator("#scan").input_value() == "39"
    assert page.locator("#views button").nth(1).get_attribute("aria-pressed") == "true"
    page.goto(root + "#papers")
    spectral_pages = len(list((WEB / "papers").glob("spectral-barriers-*.webp")))
    assert spectral_pages > 0
    for key, count in (("spectral-barriers", spectral_pages), ("energy", 3), ("shell", 8), ("cavities", 6), ("kerr", 4), ("ringdown", 15), ("crossover", 6)):
        page.locator(f"#pdf-{key} .pr-cover").click()
        assert page.locator("#paper-reader").is_visible()
        assert page.locator("#pr-site").is_visible()
        assert page.locator("#pr-site").get_attribute("href") == page.locator(f"#pdf-{key} .pr-site").get_attribute("href")
        for j in range(1, count+1):
            page.locator("#pr-page").evaluate("img=>img.decode()")
            assert page.locator("#pr-page").get_attribute("src").endswith(f"-{j}.webp")
            if j < count:
                page.keyboard.press("ArrowRight")
        assert page.locator("#pr-next").is_disabled()
        page.keyboard.press("Escape")
        page.wait_for_url("**#papers")
    page.locator("#pdf-energy .pr-cover").click()
    page.locator("#pr-site").click()
    page.wait_for_url("**#study")
    assert not page.locator("#paper-reader").is_visible()
    assert page.locator("#study").is_visible()
    page.goto(root + "#pdf-corrected")
    page.locator("#paper-reader[open]").wait_for()
    assert "Ground-State-Energy.pdf" in page.locator("#pr-pdf").get_attribute("href")
    page.keyboard.press("Escape")
    page.wait_for_url("**#papers")
    page.goto(root + "#corrected")
    page.wait_for_url("**#study")
    page.goto(root + "?skyMass=star#sky-lab")
    page.wait_for_url("**/reference" + (".tr" if tr else "") + ".html?skyMass=star#sky-lab")
    page.locator("#sky-lab").wait_for(state="attached")
    for target in ("hl-pair", "hl-fit", "hl-ray", "hl-wave", "archive-links"):
        page.goto(root + "#" + target)
        page.wait_for_url("**/reference" + (".tr" if tr else "") + ".html#" + target)
        page.locator("#" + target).wait_for(state="visible")
    assert not errors, errors
    page.close()
    print(page_name, width, "OK", flush=True)


if __name__ == "__main__":
    with sync_playwright() as pw:
        browser = pw.chromium.launch(executable_path=os.getenv("CHROMIUM"))
        for page_name in ("index", "tr"):
            for width in (1280, 360):
                exercise(browser, page_name, width)
        browser.close()

