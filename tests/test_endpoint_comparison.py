import tempfile
import unittest
from contextlib import redirect_stdout
from io import StringIO
from pathlib import Path

import numpy as np
import pandas as pd

from ds_bu_bioinformatics.endpoint_comparison import compare, endpoint_data, main


def synthetic(n=120, seed=1):
    """Scores for 3 modules and two endpoints; module M1 drives both endpoints, M3 is noise."""
    rng = np.random.default_rng(seed)
    samples = [f'S{i}' for i in range(n)]
    scores = pd.DataFrame({'M1': rng.normal(size=n), 'M2': rng.normal(size=n), 'M3': rng.normal(size=n)},
                          index=pd.Index(samples, name='sample_id'))
    risk = np.exp(0.9 * scores.M1.to_numpy())
    clinical = pd.DataFrame(index=pd.Index(samples, name='sample_id'))
    for name, scale in (('bcr', 60), ('metastasis', 150)):
        time = rng.exponential(scale / risk)
        censor = rng.uniform(20, 120, n)
        clinical[f'{name}_event'] = (time <= censor).astype(int)
        clinical[f'{name}_months'] = np.minimum(time, censor).round(1)
        clinical[f'{name}_eligible'] = True
    # Belfast covariate columns, so the adjusted model is fitted for a 'belfast-*' dataset name.
    clinical['geo__patient_age_years'] = rng.integers(50, 80, n)
    clinical['geo__gleason_grade'] = rng.integers(6, 10, n)
    clinical['geo__t_stage'] = rng.choice(['T1c', 'T2', 'T3a'], n)
    return scores, clinical


class EndpointComparisonTest(unittest.TestCase):
    def test_compares_endpoints_on_the_same_scores(self):
        scores, clinical = synthetic()
        table = compare(scores, clinical, 'belfast-v1', ['bcr', 'metastasis'])
        self.assertEqual(len(table), 6)
        self.assertEqual(list(table.endpoint.unique()), ['bcr', 'metastasis'])
        m1 = table[table.module == 'M1'].set_index('endpoint')
        self.assertTrue((m1.hazard_ratio_per_sd > 1).all())
        self.assertTrue((m1.events_high_score > m1.events_low_score).all())
        self.assertTrue((m1.adj_hazard_ratio_per_sd > 1).all())
        self.assertEqual(m1.covariates.iloc[0], 'age, gleason_8_plus, ct3_plus')
        for name, t in table.groupby('endpoint'):
            self.assertEqual(t.eligible.iloc[0], 120)
            self.assertTrue(((t.q_value >= t.p_value) | t.p_value.isna()).all())
            self.assertEqual((t.events_high_score + t.events_low_score).iloc[0], t.events.iloc[0])

    def test_cohort_without_covariate_mapping_is_unadjusted_only(self):
        scores, clinical = synthetic()
        table = compare(scores, clinical, 'other-v1', ['bcr'])
        self.assertTrue(table.adj_hazard_ratio_per_sd.isna().all())
        self.assertTrue(table.hazard_ratio_per_sd.notna().all())

    def test_ineligible_records_are_excluded(self):
        scores, clinical = synthetic()
        clinical.loc[clinical.index[:20], 'bcr_eligible'] = False
        eligible, _, _ = endpoint_data(clinical, 'bcr')
        self.assertEqual(int(eligible.sum()), 100)
        self.assertEqual(compare(scores, clinical, 'other-v1', ['bcr']).eligible.iloc[0], 100)

    def test_missing_endpoint_is_an_error(self):
        scores, clinical = synthetic()
        with self.assertRaises(ValueError):
            compare(scores, clinical, 'other-v1', ['os'])

    def test_cli_writes_table_report_and_figure(self):
        scores, clinical = synthetic()
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            processed = root / 'belfast-v1'
            processed.mkdir()
            clinical.reset_index().to_csv(processed / 'clinical.csv', index=False)
            scores.to_csv(root / 'scores.csv')
            out = root / 'out'
            with redirect_stdout(StringIO()):
                code = main(['--scores', str(root / 'scores.csv'), '--processed', str(processed),
                             '--endpoint', 'bcr', '--endpoint', 'metastasis', '--module', 'M1', '--module', 'M3',
                             '--module-info', str(root / 'missing.csv'), '--output-dir', str(out)])
            self.assertEqual(code, 0)
            self.assertEqual(len(pd.read_csv(out / 'comparison.csv')), 6)
            self.assertIn('| M1 | bcr |', (out / 'summary.md').read_text(encoding='utf-8'))
            self.assertGreater((out / 'km.png').stat().st_size, 1000)

    def test_cli_rejects_unscored_module(self):
        scores, clinical = synthetic()
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            processed = root / 'belfast-v1'
            processed.mkdir()
            clinical.reset_index().to_csv(processed / 'clinical.csv', index=False)
            scores.to_csv(root / 'scores.csv')
            with self.assertRaises(SystemExit), redirect_stdout(StringIO()):
                main(['--scores', str(root / 'scores.csv'), '--processed', str(processed), '--endpoint', 'bcr',
                      '--module', 'L999', '--output-dir', str(root / 'out')])


if __name__ == '__main__':
    unittest.main()
