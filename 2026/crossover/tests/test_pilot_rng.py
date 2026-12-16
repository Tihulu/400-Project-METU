"""Reproduce the 96 pilot streams without the production probability routine."""
from collections import defaultdict
import unittest
from unittest.mock import patch

import numpy as np

from test_paths import decoded, flag_probabilities, records
from followup import simulate
import kernel

class PilotRandomness(unittest.TestCase):
    def test_pilot_draws(self):
        logs=defaultdict(list)
        for row in records("pilot_counts.csv.gz"):
            logs[int(row["arm"]),int(row["seed"])].append(row)
        draws=0
        for (arm,seed),trace in logs.items():
            rng=np.random.default_rng([720261,221,6,arm,seed])
            queue=[]
            for row in trace:
                queue.extend((decoded(row),np.array([int(row["k_monitor"])])))
            def oracle(zs,states,shots,unused):
                nonlocal draws
                self.assertEqual(shots,9216)
                counts=rng.binomial(shots,flag_probabilities(zs,states))
                np.testing.assert_array_equal(queue.pop(0),counts)
                draws+=len(counts)
                return counts
            with patch.object(kernel.qnm,"modes_cache",side_effect=AssertionError):
                simulate(arm,seed,oracle=oracle)
            self.assertFalse(queue)
        self.assertEqual(draws,246720)
