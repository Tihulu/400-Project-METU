# SPDX-License-Identifier: AGPL-3.0-only
"""Exercise the published user journey locally with optional Python Playwright.

Run python web/source/check-lab.py from a checkout. Set CHROMIUM to a system
browser path or install the bundled browser via python -m playwright install chromium.
"""
import csv
import io
import os
from functools import partial
from http.server import SimpleHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from threading import Thread

from playwright.sync_api import sync_playwright

WEB = Path(__file__).resolve().parents[1]
LAB = WEB.parent / "lab"


def number(value):
    return float(value.replace("−", "-").replace(",", "."))


def run(p, root, name):
    def loaded():
        p.wait_for_function("document.getElementById('total')?.textContent.length > 3")
        p.evaluate("document.fonts.ready")

    def value(key):
        return number(p.locator("#" + key).inner_text())

    def click(key):
        p.locator("#" + key).click()

    def check_counts(record, prefix, key):
        data = p.locator("#counts-table tr td:last-child").all_text_contents()
        assert list(map(int, data)) == [int(record[f"{prefix}{i}"]) for i in range(16)]
        assert abs(value("total") - float(record[key])) < 6e-11
        assert abs(value("total") - value("potential") - value("kinetic")) < 2e-10

    def snapshot(step):
        if "LAB_SNAPSHOTS" in os.environ:
            p.screenshot(path=str(Path(os.environ["LAB_SNAPSHOTS"]) / f"{name}-{step}.png"))

    p.goto(root + ("reference.html" if name == "index" else "reference.tr.html"))
    p.evaluate("document.fonts.ready")
    p.locator('a[href="#presentation-shell"]').first.click()
    p.locator('#presentation-shell').wait_for(state="visible")
    assert p.locator("#number").inner_text() == "49 / 50"
    click("next")
    assert p.locator("#number").inner_text() == "50 / 50"
    snapshot('slide')
    p.keyboard.press("Escape")
    p.locator("#deck").wait_for(state="hidden")
    p.locator('.ref-index a[href^="lab/"]').click()
    loaded()
    assert p.locator("#backend").input_value() == "aer"
    assert p.locator("#shots").input_value() == "4096"
    for href in p.locator('a[href^="report."][href*=".pdf"]').evaluate_all("aa=>aa.map(a=>a.href)"):
        response = p.request.get(href)
        assert response.ok and response.body().startswith(b"%PDF-")
    for pos in ("End", "Home"):
        p.locator("#wall").press(pos)
        assert p.locator("#wall").input_value() == p.locator("#radius").input_value()
    for part in ["geometry", "circuit", "fit", "landscape"]:
        p.locator("#"+part).scroll_into_view_if_needed()
        for d in p.locator("#"+part+" details summary").all():
            d.click()
    click("mode-one")
    assert value("rot-val")==0
    click("use-ideal")
    assert abs(value("rot-e")-value("ideal"))<1e-10
    click("zoom")
    p.locator("#rotation").press("End")
    click("share-fit")
    shared=p.evaluate('navigator.clipboard.readText()')
    p.goto(shared)
    loaded()
    assert abs(value("rot-val")-3.14159265)<1e-8
    click("lang")
    loaded()
    assert abs(value("rot-val")-3.14159265)<1e-8
    click("lang")
    loaded()
    click("inspect-fit")
    assert value("rot-val")==value("angle")
    for method in ["numpy","aer"]:
        p.select_option("#backend",method)
        for shots in [256,1024,4096]:
            p.select_option("#shots",str(shots))
            for mode in ["error","shift","energy"]:
                p.locator("[data-mode="+mode+"]").click()
                assert p.locator("#scan circle").count()>=40
            assert p.locator("[data-step]:disabled").count()==(3 if method=="numpy" else 0)
    click("main-case")
    assert abs(value("median")-.013002645527626023)<6e-11
    p.evaluate("document.getElementById('results').scrollIntoView()")
    snapshot("results")
    with (LAB/"measured.csv").open() as f:
        record = next(r for r in csv.DictReader(f) if (r["x"],r["shots"],r["seed"])==("2.2","4096","0"))
    for i, key in enumerate(("probe_zero","probe_plus","probe_minus","energy")):
        p.locator(f'[data-step="{i}"]').click()
        check_counts(record,"zpmc"[i],key)
    p.evaluate("document.getElementById('counts').scrollIntoView()")
    snapshot("counts")
    for key,rows in [("one-csv",16),("sweep-csv",40)]:
        with p.expect_download() as downloaded:
            click(key)
        download=downloaded.value.path().read_text()
        assert len(list(csv.DictReader(io.StringIO(download))))==rows
    click("rerun")
    p.locator('[data-step="1"]').click()
    before = p.locator("#counts-table").text_content()
    click("share-run")
    url=p.evaluate('navigator.clipboard.readText()')
    p.goto(url)
    loaded()
    assert p.locator("#counts-table").text_content()==before
    click("restore")
    check_counts(record,"c","energy")
    p.evaluate("document.getElementById('discussion').scrollIntoView()")
    snapshot("discussion")
    assert p.locator("#comparison tr").count()==2
    p.locator("#cr").press("ArrowRight")
    p.locator("#cr").press("ArrowRight")
    assert "15.2344" in p.locator("#ctrl-values").inner_text().replace(",",".")
    click("paper-case")
    assert abs(value("median")-.013000117721687167)<6e-11
    click("reset-all")
    assert p.locator("#cr").input_value()=="25" and p.locator("#shots").input_value()=="4096"
    p.evaluate("document.querySelectorAll('details').forEach(e=>e.open=true)")
    for width in [320,390,768,920,1300]:
        p.set_viewport_size({"width":width,"height":920})
        p.evaluate("new Promise(r=>requestAnimationFrame(()=>requestAnimationFrame(r)))")
        assert p.evaluate("document.documentElement.scrollWidth <= innerWidth")
        assert p.evaluate("[...document.querySelectorAll('.math')].every(e=>e.scrollWidth<=e.clientWidth+1)")
    print(name,"presentation, links, fitted angle, both archives, four histograms, downloads, replay and reset OK",flush=True)


class Handler(SimpleHTTPRequestHandler):
    def log_message(self, *args):
        pass


if __name__=="__main__":
    server=ThreadingHTTPServer(("127.0.0.1",0),partial(Handler,directory=str(WEB)))
    Thread(target=server.serve_forever,daemon=True).start()
    try:
        with sync_playwright() as pw:
            browser=pw.chromium.launch(executable_path=os.getenv("CHROMIUM"),headless=True)
            ctx=browser.new_context(viewport={"width":1300,"height":920},permissions=["clipboard-read","clipboard-write"])
            errors=[]
            for name in ("index","tr"):
                page=ctx.new_page()
                page.set_default_timeout(12000)
                page.on("pageerror",lambda e: errors.append(str(e)))
                page.on("response",lambda r: errors.append(r.url) if r.status>=400 else None)
                run(page,f"http://127.0.0.1:{server.server_port}/",name)
                page.close()
            assert not errors,errors
            browser.close()
    finally:
        server.shutdown()
        server.server_close()
