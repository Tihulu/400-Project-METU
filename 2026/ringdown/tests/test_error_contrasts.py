"""Checks of the exploratory endpoint statistics, independent of the search code."""
import csv
from itertools import product
from statistics import geometric_mean
import unittest

import numpy as np
from gates import error_contrasts as ec


class ErrorContrasts(unittest.TestCase):
    def test_equal_error_distributions_do_not_pair_labels(self):
        # Synthetic data. Identical sorted seed profiles would yield a point mass
        # under an incorrect matched-seed bootstrap. Independent draws vary.
        rows = [dict(dep=d, mode=m, encoding=e, allocation=a, seed=s,
                     rel_error=(s-700)/1000, flip=.01, step=10, shots=1_566_720)
                for d, m, e, a, s in product(ec.DEPS, ec.MODES, ec.ENC, ec.POL, ec.SEEDS)]
        data = ec.endpoints(reversed(rows))
        for effect in ec.EFFECTS:
            result = ec.contrast(data, .001, effect, 5, reps=500)
            self.assertAlmostEqual(result["ratio"], 1.)
            self.assertLess(result["low"], 1.)
            self.assertGreater(result["high"], 1.)
        with self.assertRaises(ValueError):
            ec.endpoints(rows[1:])
        with self.assertRaises(ValueError):
            ec.endpoints(rows + rows[:1])
        for bad in (0., -1., float("nan"), float("inf")):
            with self.assertRaises(ValueError):
                ec.endpoints([dict(rows[0], rel_error=bad), *rows[1:]])

    def test_saved_point_estimates_and_percentiles(self):
        with ec.RUNS.open(encoding="utf-8", newline="") as src:
            runs = list(csv.DictReader(src))
        with ec.OUTPUT.open(encoding="utf-8", newline="") as src:
            results = list(csv.DictReader(src))
        expected = list(product((0., .001), ("allocation", "encoding")))
        self.assertEqual([(float(r["dep"]), r["effect"]) for r in results], expected)
        for i, r in enumerate(results):
            dep, effect = expected[i]
            factor = "encoding" if effect == "allocation" else "allocation"
            other = ["dense", "compact"] if factor == "encoding" else ["uniform", "adaptive"]
            sides = ["adaptive", "uniform"] if factor == "encoding" else ["compact", "dense"]
            self.assertEqual([r["numerator"], r["denominator"]], sides)
            self.assertEqual([r["other0"], r["other1"]], other)
            self.assertEqual(int(r["rng_seed"]), 20261216+i)
            self.assertEqual(int(r["replicates"]), 20000)
            self.assertEqual((int(r["n_per_cell"]), int(r["n_per_side"])), (20, 80))
            rng = np.random.default_rng(20261216+i)
            values = {}
            boot = np.ones(20000)
            for side, mode, level in product(sides, [220, 221], other):
                rows = [a for a in runs if float(a["dep"]) == dep and a[effect] == side
                        and int(a["mode"]) == mode and a[factor] == level]
                self.assertEqual(len(rows), 20)
                errors = [float(a["rel_error"]) for a in sorted(rows, key=lambda a: int(a["seed"]))]
                values[side, mode, level] = geometric_mean(errors)
                # Independent check using products, not a contrast of mean logs.
                draw = rng.choice(errors, size=(20000, 20), replace=True)
                boot *= draw.prod(axis=1)**((1 if side == sides[0] else -1)/80)
            for key, side in zip(("gm_num", "gm_den"), sides):
                gm = geometric_mean(v for k, v in values.items() if k[0] == side)
                self.assertAlmostEqual(float(r[key]), gm, places=13)
            for mode in (220, 221):
                ratios = []
                for j, level in enumerate(other):
                    ratio = values[sides[0], mode, level] / values[sides[1], mode, level]
                    ratios.append(ratio)
                    self.assertAlmostEqual(float(r[f"ratio_{mode}_other{j}"]), ratio)
                self.assertAlmostEqual(float(r[f"ratio_{mode}"]), geometric_mean(ratios))
            self.assertAlmostEqual(float(r["ratio"]), float(r["gm_num"])/float(r["gm_den"]))
            np.testing.assert_allclose([float(r["low"]), float(r["high"])],
                                       np.percentile(boot, [2.5, 97.5]), rtol=2e-12)


if __name__ == "__main__":
    unittest.main()
