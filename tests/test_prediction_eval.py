import unittest

import numpy as np
import pandas as pd

from ds_bu_bioinformatics.prediction_eval import (BIOLOGY_GROUPS, clinical_features, cross_validate, folds, group_scores,
                                                  leave_one_cohort_out_paired)


def synthetic_cohort(name: str, n: int, seed: int, signal: float = 1.0) -> dict:
    """Cohort dict shaped like load_cohort() output; hazard rises with module M1 (and a little with Gleason)."""
    rng = np.random.default_rng(seed)
    modules = pd.DataFrame({'M1': rng.normal(size=n), 'M2': rng.normal(size=n), 'M3': rng.normal(size=n)})
    gleason = rng.choice([0.0, 1.0, 2.0], n)
    months = rng.exponential(60 / np.exp(signal * modules.M1 + 0.3 * gleason))
    event = (months < 48).astype(float)
    return {'name': name, 'endpoint': 'bcr', 'months': np.minimum(months, 48), 'event': event,
            'modules': modules, 'clinical': pd.DataFrame({'gleason_group': gleason}),
            'groups': pd.DataFrame({'prolif': modules.M1, 'other': modules.M2})}


class FoldTests(unittest.TestCase):
    def test_every_fold_gets_events_and_all_patients_are_assigned(self):
        event = np.array([1] * 20 + [0] * 80, dtype=float)
        label = folds(event, 5, np.random.default_rng(0))
        self.assertEqual(sorted(set(label)), [0, 1, 2, 3, 4])
        for f in range(5):
            self.assertEqual(event[label == f].sum(), 4)   # events are spread evenly

    def test_same_seed_gives_same_folds(self):
        event = (np.arange(60) % 3 == 0).astype(float)
        a = folds(event, 5, np.random.default_rng(7))
        b = folds(event, 5, np.random.default_rng(7))
        self.assertTrue((a == b).all())


class ClinicalFeatureTests(unittest.TestCase):
    def test_gleason_groups_and_missing_stay_missing(self):
        clinical = pd.DataFrame({'age': [60, 70, 65], 'gleason_score': ['3+3=6', '7', 'unknown'],
                                 'path_t_group': ['T2', 'T3a', 'T3b']})
        out, notes = clinical_features(clinical, 'tcga-prad-v2')
        self.assertEqual(out.gleason_group.iloc[:2].tolist(), [0.0, 1.0])
        self.assertTrue(np.isnan(out.gleason_group.iloc[2]))
        self.assertEqual(out.t3_plus.tolist(), [0.0, 1.0, 1.0])
        self.assertTrue(any(n.startswith('age') for n in notes))

    def test_unknown_cohort_has_no_clinical_columns(self):
        out, notes = clinical_features(pd.DataFrame({'x': [1, 2]}), 'unknown-cohort')
        self.assertEqual(out.shape[1], 0)
        self.assertEqual(notes, [])


class GroupScoreTests(unittest.TestCase):
    def test_group_is_mean_of_its_modules_and_empty_groups_are_dropped(self):
        modules = pd.DataFrame({'L12': [1.0, 3.0], 'L11': [3.0, 5.0], 'L59': [0.0, 2.0]})
        info = pd.DataFrame({'module': ['L12', 'L11', 'L59'],
                             'annotation': ['Cycling kinase', 'DNA replication', 'AR pathway']})
        out = group_scores(modules, info)
        self.assertEqual(out.proliferation.tolist(), [2.0, 4.0])
        self.assertEqual(out.ar_pathway.tolist(), [0.0, 2.0])
        self.assertNotIn('immune', out.columns)   # no immune module scored
        self.assertIn('proliferation', BIOLOGY_GROUPS)


class CrossValidationTests(unittest.TestCase):
    def test_informative_feature_beats_chance_and_noise(self):
        cohort = synthetic_cohort('a', 200, 1, signal=1.2)
        good = cross_validate(cohort['modules'][['M1']], cohort['months'], cohort['event'], repeats=2, k=5, seed=0)
        noise = cross_validate(cohort['modules'][['M2', 'M3']], cohort['months'], cohort['event'], repeats=2, k=5, seed=0)
        self.assertGreater(np.mean(good), 0.65)
        self.assertLess(np.mean(noise), np.mean(good))

    def test_leave_one_cohort_out_reports_clinical_baseline_and_paired_deltas(self):
        cohorts = [synthetic_cohort(f'c{i}', 150, 10 + i) for i in range(3)]
        out = leave_one_cohort_out_paired(cohorts)
        self.assertEqual(set(out.feature_set), {'clinical', 'modules', 'modules+clinical', 'groups', 'groups+clinical'})
        self.assertEqual(set(out.held_out), {'c0', 'c1', 'c2'})
        base = out[out.feature_set == 'clinical']
        self.assertTrue(base.delta_vs_clinical.isna().all())
        row = out[(out.held_out == 'c0') & (out.feature_set == 'modules')].iloc[0]
        clin = base[base.held_out == 'c0'].c_index.iloc[0]
        self.assertAlmostEqual(row.delta_vs_clinical, row.c_index - clin)
        # modules carry the signal in this simulation, so they should beat Gleason alone on held-out cohorts
        self.assertGreater(out[out.feature_set == 'modules'].c_index.mean(), base.c_index.mean())

    def test_no_shared_clinical_column_returns_empty(self):
        cohorts = [synthetic_cohort('a', 100, 1), synthetic_cohort('b', 100, 2)]
        cohorts[1]['clinical'] = pd.DataFrame({'age': np.arange(100.0)})
        self.assertTrue(leave_one_cohort_out_paired(cohorts).empty)


if __name__ == '__main__':
    unittest.main()
