# SPDX-License-Identifier: AGPL-3.0-only
"""Regression checks for published values, dimensions and source identities."""
import math
import unittest

if __package__:
    from . import source_bands as b
else:
    import source_bands as b


class SourceTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.rows = {r["id"]: r for r in b.records()}

    def test_scales(self):
        self.assertEqual(len(self.rows), 29)
        self.assertEqual(b.peak_w(), .228)
        self.assertAlmostEqual(b.peak_hz(10), 736.72507798, places=7)
        self.assertAlmostEqual(b.peak_hz(4297000)*1000, 1.71451, places=5)
        for mass in (0., -1., math.inf, math.nan):
            with self.assertRaises(ValueError):
                b.peak_hz(mass)
        for r in self.rows.values():
            self.assertNotEqual(r["mass_solar"], 10)
            self.assertAlmostEqual(r["mass_solar"]*r["peak_hz"], 10*b.peak_hz(10))
            self.assertGreater(r["x_low"], 9.79e6)
            self.assertTrue(math.isfinite(r["log10_occupation_low"]))
            self.assertLess(r["log10_occupation_low"], -4e6)
            self.assertTrue(r["url"].startswith("https://"))
            for k in ("plus","minus"):
                if r[k] is not None:
                    self.assertGreater(r[k], 0)

    def test_spectral_units(self):
        self.assertEqual(self.rows["v404_486"]["value"], .000201)
        sgr, cyg = self.rows["sgr_220"], self.rows["cyg_221"]
        self.assertEqual((sgr["low_hz"],sgr["nu_hz"],sgr["high_hz"]),(213e9,220e9,229e9))
        self.assertAlmostEqual(sgr["nu_hz"]*sgr["value"]*1e-26/1e-15, 5.28)
        self.assertAlmostEqual(sgr["value"]/cyg["value"], 180.4511, places=4)
        self.assertNotEqual(sgr["epoch"], cyg["epoch"])
        self.assertAlmostEqual(sgr["ratio"]/1e14,1.283,places=3)
        self.assertAlmostEqual(sgr["x_low"]/1e14,7.119,places=3)
        self.assertEqual(self.rows["sgr_q1"]["value"],7e-16)
        self.assertEqual(self.rows["sgr_f1"]["ref"],"EF")
        self.assertEqual(self.rows["m87_230"]["minus"],.10)
        self.assertEqual(self.rows["m87_230"]["plus"],.16)

    def test_integrals_and_limits(self):
        self.assertEqual({k for k,d in self.rows.items() if d["limit"]},
                         {"gaia_x","gaia_15","sgr_k"})
        self.assertEqual(self.rows["gaia_15"]["value_unit"], "Jy/beam")
        self.assertEqual(self.rows["gaia_x"]["limit"], "90%")
        self.assertEqual(self.rows["gaia_x"]["value"], 3.25e-18)
        for r in self.rows.values():
            if r["kind"] == "band":
                self.assertEqual(r["value_unit"], "W m⁻²")
                self.assertTrue(math.isclose(r["nu_hz"]**2,r["low_hz"]*r["high_hz"]))
        self.assertTrue(math.isclose(self.rows["cyg_hard"]["high_hz"],4.83598e19,rel_tol=1e-6))


if __name__ == "__main__":
    unittest.main()
