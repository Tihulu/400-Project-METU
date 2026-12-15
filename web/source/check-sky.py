# SPDX-License-Identifier: AGPL-3.0-only
"""Exercise the Hawking and EGRET panels on the built site.

Run python web/source/check-sky.py with Python Playwright installed. Set
CHROMIUM to a system browser path or run python -m playwright install chromium.
"""
import csv
import os
from functools import partial
from http.server import SimpleHTTPRequestHandler, ThreadingHTTPServer
from math import isclose, log10
from pathlib import Path
from threading import Thread

from playwright.sync_api import sync_playwright

WEB = Path(__file__).resolve().parents[1]
STAR = 10 * 1.3271244e20 / 6.67430e-11


def run(page, root, lang):
    def field(name):
        return page.locator("#sk-" + name)

    def value(name):
        text = field(name).inner_text().replace(",", ".").replace("−", "-")
        return float(text.split()[0])

    def download(name):
        with page.expect_download() as event:
            field(name).click()
        with event.value.path().open(encoding="utf-8-sig", newline="") as stream:
            return list(csv.DictReader(stream))

    def charts():
        page.evaluate("document.fonts.ready")
        for name in ("source-chart", "ruler", "chart"):
            assert field(name).evaluate("""svg => svg instanceof SVGSVGElement &&
                svg.clientWidth > 150 && svg.clientHeight > 30 &&
                svg.querySelector('path,line,rect,circle') !== null &&
                !/NaN|Infinity|undefined/.test(svg.innerHTML)"""), name
        assert field("chart").locator("g[data-i] circle").count() == 10
        assert page.evaluate("document.documentElement.scrollWidth <= innerWidth")

    def stellar():
        field("frequency").wait_for(state="visible")
        assert isclose(float(field("mass").input_value()), STAR, rel_tol=1e-8)
        assert field("bin").input_value() == "9"
        assert field("frequency").inner_text().endswith("Hz")
        assert field("wavelength").inner_text().endswith("km")
        assert isclose(value("frequency"), 736.7, rel_tol=.002)
        assert isclose(value("wavelength"), 406.9, rel_tol=.002)
        assert isclose(value("rate"), 3.004, rel_tol=.001)
        assert not field("pred").is_visible()
        charts()

    page.goto(root + ("tr.html" if lang == "tr" else "index.html") + "#sky-lab")
    field("star").click()
    field("bin").select_option("9")
    stellar()
    page.reload()
    stellar()
    other = "tr" if lang == "en" else "en"
    page.locator(f'.lang a[lang="{other}"]').click()
    page.locator(f'html[lang="{other}"]').wait_for()
    stellar()
    for mode, unit in (("energy", "eV"), ("frequency", "Hz")):
        field(mode + "-mode").click()
        assert unit in field("source-chart").text_content()

    rows = download("source-export")
    peak = max(rows, key=lambda row: float(row["Q_relative"]))
    assert isclose(float(peak["Q_relative"]), 1, abs_tol=1e-6)
    assert isclose(float(peak["frequency_Hz"]), value("frequency"), rel_tol=.002)
    assert isclose(float(peak["E_MeV"]), 4.135667696e-21 * float(peak["frequency_Hz"]), rel_tol=1e-5)
    # Independent quadrature on the exported linear-energy spectrum.
    points = [(float(r["E_MeV"]), float(r["Q_per_s_MeV"])) for r in rows]
    rate = sum((x1-x0)*(y1+y0)/2 for (x0,y0),(x1,y1) in zip(points,points[1:]))
    assert isclose(rate, value("rate"), rel_tol=.002)

    field("fit").select_option("all")
    field("compare").click()
    assert field("fit").input_value() == "all" and field("bin").input_value() == "0"
    assert float(field("mass").input_value()) == 2e12
    assert isclose(value("peak"), 30.29, rel_tol=.001)
    assert isclose(value("rate") * 2e12, STAR * 3.004, rel_tol=.001)
    assert isclose(value("observed"), 1.6e-5) and value("pred") > 0
    charts()
    field("mass").fill("1e14")
    rows = download("export")
    assert len(rows) == 10 and all(r["model"] == r["ratio"] == "" for r in rows)
    assert all(float(r["obs"]) > 0 for r in rows)
    field("compare").click()
    assert value("pred") > 0

    sweep = field("sweep")
    assert isclose(float(sweep.get_attribute("max")), log10(STAR*1e9), rel_tol=1e-6)
    sweep.press("End")
    assert isclose(float(field("mass").input_value()), STAR*1e9, rel_tol=2e-5)
    sweep.press("Home")
    assert float(field("mass").input_value()) == 1e12
    assert isclose(value("pred"), 4.532e-6, rel_tol=.001)
    field("mass").fill("")
    assert field("temp").inner_text() == "—" and field("observed").is_visible()
    field("reset").click()
    assert field("fit").input_value() == "region" and isclose(value("observed"), 1.68e-5)
    # Follow the same settings through both tools in the selected language.
    field("f").fill("-6.4723")
    field("z").fill("3.4")
    field("mass").fill("3.733835021e28")
    field("observatory").click()
    page.locator("#ratio[data-value]").wait_for()
    assert page.locator("html").get_attribute("lang") == other
    assert "RAE-2" in page.locator("#obs-title").inner_text()
    assert isclose(float(page.locator("#ratio").get_attribute("data-value")), 1.72966e-43, rel_tol=1e-5)
    page.locator('[data-preset="comptel"]').click()
    page.locator("#back").click()
    field("mass").wait_for()
    assert isclose(float(field("mass").input_value()), 1.21e13)
    assert isclose(float(field("f").input_value()), -6.4723)
    assert isclose(float(field("z").input_value()), 3.4)
    print(lang, page.viewport_size["width"], "px · sky comparison, language, reload and downloads OK")


class Handler(SimpleHTTPRequestHandler):
    def log_message(self, *args):
        pass


if __name__ == "__main__":
    with ThreadingHTTPServer(("127.0.0.1", 0), partial(Handler, directory=str(WEB))) as server:
        Thread(target=server.serve_forever, daemon=True).start()
        try:
            with sync_playwright() as pw:
                browser = pw.chromium.launch(executable_path=os.getenv("CHROMIUM"))
                for lang, width in (("en", 1300), ("tr", 375)):
                    p = browser.new_page(viewport={"width": width, "height": 920}, reduced_motion="reduce")
                    p.set_default_timeout(30000)
                    errors = []
                    p.on("pageerror", lambda e: errors.append(str(e)))
                    run(p, f"http://127.0.0.1:{server.server_port}/", lang)
                    assert not errors, errors
                    p.close()
                browser.close()
        finally:
            server.shutdown()
