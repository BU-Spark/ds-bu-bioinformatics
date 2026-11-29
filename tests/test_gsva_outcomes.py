"""Synthetic checks for outcome direction, censoring and evidence eligibility."""
import sys
from pathlib import Path
import unittest

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts' / 'gsva'))
from annotated_outcomes import screen_flags, status_fit, survival_fit


class OutcomeScreenTests(unittest.TestCase):
    def test_status_direction_and_null(self):
        scores = pd.Series(range(20), dtype=float)
        events = pd.Series([0] * 10 + [1] * 10)
        self.assertEqual(status_fit(scores, events)['effect'], 1)
        self.assertEqual(status_fit(-scores, events)['effect'], -1)
        self.assertEqual(status_fit(pd.Series([1.] * 20), events)['effect'], 0)

    def test_censored_survival_direction(self):
        rng = np.random.default_rng(19)
        scores = pd.Series(rng.normal(size=200))
        times = rng.exponential(np.exp(-scores))
        censor = rng.exponential(2, size=200)
        outcome = pd.DataFrame({'months': np.minimum(times, censor), 'event': (times <= censor).astype(int)})
        result = survival_fit(scores, outcome)
        self.assertEqual(result['fit_status'], 'ok')
        self.assertGreater(result['hr'], 1)
        self.assertGreater(result['effect'], 0)
        self.assertLess(survival_fit(-scores, outcome)['effect'], 0)

    def test_shortlist_requires_support_and_completed_ph_check(self):
        result = pd.DataFrame({
            'snapshot': ['study'] * 5, 'endpoint': ['bcr'] * 5,
            'method': ['time_to_event'] * 5, 'fit_status': ['ok'] * 5,
            'p_value': [.00001] * 4 + [.9], 'effect': [.4] * 5,
            'effect_threshold': [.2] * 5, 'low_support': [False, False, True, False, False],
            'ph_test_p': [.5, np.nan, .5, .01, .5]})
        flags = screen_flags(result)
        self.assertEqual(flags.survival_model_candidate.tolist(), [True, False, False, False, False])


if __name__ == '__main__':
    unittest.main()
