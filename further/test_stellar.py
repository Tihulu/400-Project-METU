# SPDX-License-Identifier: AGPL-3.0-only
"""Regression tests for the stellar examples and their observational scope."""
from math import sqrt
import unittest

if __package__:
    from . import stellar
else:
    import stellar


class StellarChecks(unittest.TestCase):
    def test_scaling_and_plasma(self):
        ten = stellar.case(10)
        larger = stellar.case(100)
        self.assertAlmostEqual(ten["peak_Hz"], 736.725, places=2)
        self.assertAlmostEqual(ten["plasma_Hz"], 2539.55, places=2)
        for key in ("temperature_K", "peak_Hz"):
            self.assertAlmostEqual(ten[key] / larger[key], 10)
        self.assertAlmostEqual(ten["critical_cm3"] / larger["critical_cm3"], 100)
        boundary = stellar.case(10, ten["critical_cm3"])
        self.assertAlmostEqual(boundary["peak_Hz"], boundary["plasma_Hz"])
        self.assertEqual(stellar.case(10, 0)["plasma_Hz"], 0)

    def test_published_ogle_range(self):
        self.assertAlmostEqual(stellar.case(10)["ogle"][0], .011723)
        for solar in (1e-6, 1e4):
            self.assertEqual(len(stellar.case(solar)["ogle"]), 3)
        for solar in (1e-7, 4297000):
            self.assertIsNone(stellar.case(solar)["ogle"])

    def test_independent_spectra(self):
        rows = list(stellar.gaia())
        self.assertEqual(len(rows), 4)
        for row, residual in zip(rows, (.437, -.398, -.406, -.515)):
            self.assertAlmostEqual(row["residual"], residual, places=3)
            self.assertAlmostEqual(row["prediction"] + row["residual"], row["observed"])
        self.assertAlmostEqual(sqrt(sum(r["residual"]**2 for r in rows)/4), .4414, places=4)

    def test_shadow_and_ring(self):
        s = stellar.shadow()
        self.assertAlmostEqual(s["predicted_uas"], 53.26, places=2)
        self.assertNotEqual(s["observed_uas"], s["ring_uas"])
        self.assertLess(abs(s["predicted_uas"] - s["observed_uas"]), s["error_uas"])

    def test_invalid_inputs(self):
        for mass, ne in [(0, 0), (float("inf"), .1), (10, -.01), (10, float("nan"))]:
            with self.assertRaises(ValueError):
                stellar.case(mass, ne)


if __name__ == "__main__":
    unittest.main()
