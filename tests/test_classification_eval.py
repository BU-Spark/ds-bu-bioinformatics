import importlib.util
import unittest

import numpy as np
import pandas as pd

from ds_bu_bioinformatics.classification_eval import cross_validate


@unittest.skipUnless(importlib.util.find_spec('sklearn'), 'scikit-learn is not in the lockfile; run with --with scikit-survival')
class ClassificationTests(unittest.TestCase):
    def test_signal_scores_above_chance_and_shuffled_labels_near_chance(self):
        rng = np.random.default_rng(0)
        n = 300
        x = pd.DataFrame({'signal': rng.normal(size=n), 'noise': rng.normal(size=n)})
        y = (x.signal + rng.normal(scale=1.0, size=n) > 0).astype(int).to_numpy()
        real = np.mean(cross_validate(x, y, repeats=3, seed=0))
        shuffled = np.mean(cross_validate(x, rng.permutation(y), repeats=3, seed=0))
        self.assertGreater(real, 0.7)
        self.assertLess(abs(shuffled - 0.5), 0.1)

    def test_same_seed_is_reproducible(self):
        rng = np.random.default_rng(1)
        x = pd.DataFrame({'a': rng.normal(size=120)})
        y = (x.a + rng.normal(size=120) > 0).astype(int).to_numpy()
        self.assertEqual(cross_validate(x, y, repeats=2, seed=5), cross_validate(x, y, repeats=2, seed=5))


if __name__ == '__main__':
    unittest.main()
