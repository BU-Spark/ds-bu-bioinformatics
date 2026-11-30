import unittest

import numpy as np
import pandas as pd

from ds_bu_bioinformatics.pooled_cv import PRIORITY, build_table, common_genes, cross_validate, feature_sets, likelihood_ratio, summarize


def synthetic_cohort(name: str, n: int, seed: int, with_stage: bool = True, signal: float = 1.0) -> dict:
    rng = np.random.default_rng(seed)
    modules = pd.DataFrame({m: rng.normal(size=n) for m in ('L12', 'L58', 'L99')})
    gleason = rng.choice([0.0, 1.0, 2.0], n)
    months = rng.exponential(60 / np.exp(signal * modules.L12 + 0.3 * gleason))
    clinical = {'gleason_group': gleason}
    if with_stage:
        clinical['t3_plus'] = rng.choice([0.0, 1.0], n)
    genes = pd.DataFrame({g: rng.normal(size=n) + (5 if g == 'G1' else 0) for g in ('G1', 'G2', 'G3', 'G4')})
    return {'name': name, 'endpoint': 'bcr', 'months': np.minimum(months, 48), 'event': (months < 48).astype(float),
            'modules': modules, 'groups': pd.DataFrame({'prolif': modules.L12, 'ar': modules.L58}),
            'clinical': pd.DataFrame(clinical), 'genes': genes, 'decipher': pd.DataFrame({'decipher_signed': rng.normal(size=n)})}


class PooledTableTests(unittest.TestCase):
    def setUp(self):
        self.cohorts = [synthetic_cohort('a', 120, 1), synthetic_cohort('b', 120, 2),
                        synthetic_cohort('c', 120, 3, with_stage=False)]

    def test_cohorts_without_a_clinical_column_are_left_out(self):
        table, groups, modules, genes = build_table(self.cohorts, ['gleason_group', 't3_plus'], top_genes=3)
        self.assertEqual(set(table.cohort), {'a', 'b'})
        self.assertEqual(groups, ['grp_ar', 'grp_prolif'])
        self.assertEqual(modules, ['L12', 'L58', 'L99'])
        self.assertEqual(len(genes), 3)
        self.assertFalse(table.isna().any().any())

    def test_gleason_only_keeps_all_cohorts(self):
        table, *_ = build_table(self.cohorts, ['gleason_group'], top_genes=3)
        self.assertEqual(set(table.cohort), {'a', 'b', 'c'})

    def test_decipher_and_genes_are_zscored_within_each_cohort(self):
        table, _, _, genes = build_table(self.cohorts, ['gleason_group'], top_genes=3)
        for _, part in table.groupby('cohort'):
            self.assertAlmostEqual(part.decipher_signed.mean(), 0.0, places=6)
            self.assertAlmostEqual(part[genes[0]].std(ddof=1), 1.0, places=6)

    def test_common_genes_only_returns_genes_present_in_every_cohort(self):
        cohorts = [synthetic_cohort('a', 50, 1), synthetic_cohort('b', 50, 2)]
        cohorts[1]['genes'] = cohorts[1]['genes'].drop(columns='G4')
        self.assertNotIn('G4', common_genes(cohorts, 10))

    def test_priority_modules_are_restricted_to_scorable_ones(self):
        sets = feature_sets(['grp_a'], ['L12', 'L58', 'L99'], ['gene_G1'], ['gleason_group'])
        self.assertEqual(sets['priority_modules+clinical'], ['L12', 'L58', 'gleason_group'])
        self.assertIn('L12', PRIORITY)
        self.assertEqual(sets['clinical'], ['gleason_group'])


class PooledModelTests(unittest.TestCase):
    def test_likelihood_ratio_detects_a_real_signal_not_noise(self):
        cohorts = [synthetic_cohort(c, 250, s, signal=1.0) for c, s in (('a', 1), ('b', 2), ('c', 3))]
        table, groups, modules, genes = build_table(cohorts, ['gleason_group'], top_genes=3)
        sets = feature_sets(groups, modules, genes, ['gleason_group'])
        lr = likelihood_ratio(table, sets).set_index('feature_set')
        self.assertLess(lr.loc['priority_modules+clinical', 'p_value'], 1e-6)
        self.assertEqual(lr.loc['priority_modules+clinical', 'added_features'], 2)
        noise = likelihood_ratio(table, {'clinical': ['gleason_group'], 'noise': ['gleason_group', 'decipher_signed']})
        self.assertGreater(noise.p_value.iloc[0], 0.01)

    def test_cross_validation_gain_shows_up_in_the_summary(self):
        cohorts = [synthetic_cohort(c, 200, s, signal=1.2) for c, s in (('a', 1), ('b', 2))]
        table, groups, modules, genes = build_table(cohorts, ['gleason_group'], top_genes=3)
        sets = {'clinical': ['gleason_group'], 'modules+clinical': ['L12', 'L58', 'gleason_group']}
        cv = cross_validate(table, sets, repeats=2, k=4, seed=0)
        summary = summarize(cv).set_index('feature_set')
        self.assertTrue(np.isnan(summary.loc['clinical', 'delta_vs_clinical']))
        self.assertGreater(summary.loc['modules+clinical', 'delta_vs_clinical'], 0.03)
        self.assertEqual(summary.loc['modules+clinical', 'cohorts_improved'], 2)


if __name__ == '__main__':
    unittest.main()
