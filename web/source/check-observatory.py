# SPDX-License-Identifier: AGPL-3.0-only
"""Test the built observatory on localhost in English and Turkish.

Run python web/source/check-observatory.py after installing Python Playwright.
Set CHROMIUM to a browser executable or run python -m playwright install chromium.
"""
import csv
import os
from functools import partial
from http.server import SimpleHTTPRequestHandler, ThreadingHTTPServer
from math import expm1, isclose, isfinite, log10, pi
from pathlib import Path
from threading import Thread

from playwright.sync_api import sync_playwright

WEB = Path(__file__).resolve().parents[1]
STAR = 10 * 1.3271244e20 / 6.67430e-11


def run(page, root, lang):
    def field(name):
        return page.locator("#" + name)

    def number(name):
        return float(field(name).input_value())

    def slider(name, x):
        field(name).fill(str(x))
        return number(name)

    def check(name, expected, tolerance=1e-5):
        raw = field(name).get_attribute("data-value")
        if expected is None:
            assert raw == "", (name, raw)
        else:
            assert raw and isclose(float(raw), expected, rel_tol=tolerance), (name, raw, expected)

    def preset(name, instrument=None):
        page.locator(f'[data-preset="{name}"]').click()
        assert field("instrument").input_value() == "auto"
        if instrument:
            assert instrument in field("obs-title").inner_text(), name

    def plots(*names):
        page.evaluate("document.fonts.ready")
        assert page.evaluate("document.documentElement.scrollWidth <= innerWidth")
        for name in names:
            assert field(name).evaluate("""svg => svg instanceof SVGSVGElement &&
                svg.clientWidth > 150 && svg.clientHeight > 30 &&
                svg.querySelector('path,line,rect,circle') !== null &&
                !/NaN|Infinity|undefined/.test(svg.innerHTML)"""), name
        if "trials" in names:
            assert field("trials").locator("circle").count() == 24
        if "lens" in names:
            assert field("lens").locator("polyline").count() == 3

    def download(count):
        with page.expect_download() as event:
            field("download").click()
        with event.value.path().open(encoding="utf-8-sig", newline="") as stream:
            rows = list(csv.DictReader(stream))
        assert len(rows) == count
        assert {"instrument", "kind", "x", "reference", "model", "ratio", "shared",
                "vqe", "aer_mean"} <= rows[0].keys()
        for row in rows:
            assert None not in row and None not in row.values()
            assert row["instrument"] and row["kind"]
            assert float(row["x"]) > 0 and float(row["reference"]) > 0
            if row["model"]:
                expected = float(row["model"]) / float(row["reference"])
                assert isfinite(expected) and isclose(float(row["ratio"]), expected, rel_tol=1e-5)
            else:
                assert not row["ratio"]
            if not row["shared"]:
                assert not row["vqe"] and not row["aer_mean"]
        return rows

    def switch(target):
        field("language").click()
        page.locator(f'html[lang="{target}"]').wait_for()
        field("mass").wait_for()

    url = root + ("tr.html" if lang == "tr" else "index.html")
    page.goto(url + "?mass=0&point=length&dist=-1&instrument=missing")
    assert field("point").input_value() == "fit"
    assert number("dist") == 0 and number("mass") > 0
    preset("radio", "RAE-2")
    radio = 1.24212465e-64
    ratio = 1.72966197e-43
    assert field("point").input_value() == "fit"
    check("pred", radio)
    check("ratio", ratio)
    check("bose", radio)
    check("vqe", 1.24299728e-64)
    check("aer", 1.37420939e-64)
    plots("chart", "map", "trials", "lens")
    # Absolute radio fluxes are tiny. A fixed axis padding would collapse all 24 dots.
    xs = field("trials").locator("circle").evaluate_all("dots => dots.map(d => +d.getAttribute('cx'))")
    assert max(xs) - min(xs) > 25

    # The source flux scales with distance. Only the background scales with beam area.
    distance = 10 ** slider("dist", round(log10(2), 2))
    assert isclose(distance, 2, rel_tol=.005)
    check("pred", radio / distance**2)
    check("ratio", ratio / distance**2)
    slider("beam", -1)
    check("pred", radio / distance**2)
    check("ratio", 10 * ratio / distance**2)
    page.locator('#chart g[data-i="0"] .hit').click()
    assert field("point").input_value() == "0"
    check("pred", 3.69573674e-65 / distance**2)
    check("ratio", 10 * 3.29976494e-43 / distance**2)
    radio_rows = download(9)
    assert isclose(float(radio_rows[-1]["x"]), 392.33426, rel_tol=1e-5)
    assert radio_rows[-1]["kind"] == "fit" and radio_rows[0]["kind"] == "digitized"
    assert isclose(float(radio_rows[0]["minus"]), 1.12e-22 * .1 * .49)

    # These three published limits apply to the same mass and different assumptions.
    for model, limit in enumerate((.00277676809, .00725700220, .00623018409)):
        field("lens-model").select_option(str(model))
        check("limit", limit)
    previous = field("lens-note").inner_text()
    slider("lens-f", -3)
    assert field("lens-note").inner_text() != previous
    check("limit", .00623018409)
    check("pred", 3.69573674e-65 / distance**2)
    for target in ("tr" if lang == "en" else "en", lang):
        switch(target)
        assert number("beam") == -1 and number("lens-model") == 2
        assert number("point") == 0 and number("lens-f") == -3
        check("ratio", 10 * 3.29976494e-43 / distance**2)
        check("limit", .00623018409)

    field("reset").click()
    # Moving the slider itself must select a new instrument in automatic mode.
    field("sweep").press("Home")
    assert isclose(number("mass"), 1e12, rel_tol=1e-5)
    assert "EGRET" in field("obs-title").inner_text()
    field("mass").fill("1e14")
    assert "SPI" in field("obs-title").inner_text()
    preset("spi", "SPI")
    field("point").select_option("0")
    check("pred", 2.53382552e-9)
    check("ratio", 3.94063067e-7)
    check("limit", None)
    slider("column", .6)
    check("pred", 2 * 2.53382552e-9)
    field("point").select_option("3")
    check("pred", 2 * 3.73269921e-20)
    # This bin is above the quantum grid but below the theoretical cutoff.
    assert not field("quantum").is_visible()
    spi_rows = download(4)
    assert not spi_rows[-1]["shared"]
    assert float(spi_rows[0]["systematic"]) == .00049
    plots("chart", "map", "lens")

    preset("comptel", "COMPTEL")
    assert field("point").input_value() == "fit"
    check("pred", 8.6224e-9, .0001)
    check("ratio", 8.21181e-5, .0001)
    assert float(download(9)[-1]["x"]) == 5
    slider("fraction", -6)
    check("pred", 8.6224e-8, .0001)
    slider("fraction", -7)
    field("point").select_option("0")
    check("pred", 1.76263e-8, .0001)
    plots("chart", "trials")

    preset("egret", "EGRET")
    field("point").select_option("0")
    check("pred", 3.392628e-7)
    check("ratio", .02019421)
    # The circuit covers a narrower window than the full theoretical integral.
    check("bose", 3.39023905e-7)
    check("vqe", 3.39164689e-7)
    check("aer", 1.60497926e-6)
    field("point").select_option("9")
    check("pred", None)
    check("ratio", None)
    assert not field("quantum").is_visible()
    rows = download(10)
    assert rows[-1]["model"] == rows[-1]["ratio"] == ""
    assert isclose(float(rows[0]["aer_mean"]), 1.60497926e-6, rel_tol=1e-5)

    # The 5 MeV pivot on the same population should reproduce the independent
    # differential intensity, not the integral over the first EGRET band.
    field("instrument").select_option("comptel")
    field("point").select_option("fit")
    check("pred", 7.55542e-8, .0001)
    check("ratio", .0007195634, .0001)

    preset("star")
    assert isclose(number("mass"), STAR, rel_tol=1e-6)
    check("limit", .011723)
    check("pred", None)
    check("ratio", None)
    assert all(not row["model"] for row in download(8))
    plots("map", "lens")
    assert field("match").is_visible()

    # One mode is still defined even when the peak lies outside every band.
    field("scope").select_option("mode")
    slider("mode", 11)
    for shots, mean in ((256, .0078125), (1024, .003458658854), (4096, .004140218099)):
        field("shots").select_option(str(shots))
        check("bose", 1 / expm1(8 * pi * .22))
        check("vqe", .00398669094)
        check("aer", mean)
    field("mode").press("Home")
    check("bose", 1 / expm1(8 * pi * .02))
    field("mode").press("End")
    check("bose", 1 / expm1(8 * pi * .60))
    plots("trials")

    field("match").click()
    assert isclose(number("mass"), 3.733835021e28, rel_tol=1e-5)
    assert not field("match").is_visible()
    field("mass").fill("")
    assert field("validation").is_visible() and not field("results").is_visible()
    field("reset").click()
    assert not field("validation").is_visible()
    plots("chart", "map", "trials", "lens")
    print(lang, page.viewport_size["width"], "px · source, populations, circuits and OGLE OK")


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
                    page = browser.new_page(viewport={"width": width, "height": 920}, reduced_motion="reduce")
                    page.set_default_timeout(12000)
                    errors = []
                    page.on("pageerror", lambda e: errors.append(str(e)))
                    run(page, f"http://127.0.0.1:{server.server_port}/observatory/", lang)
                    assert not errors, errors
                    page.close()
                browser.close()
        finally:
            server.shutdown()
