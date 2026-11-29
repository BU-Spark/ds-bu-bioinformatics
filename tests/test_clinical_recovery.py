import sys
from pathlib import Path
import unittest

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts' / 'gsva'))
from recover_clinical import link


class ClinicalRecoveryTests(unittest.TestCase):
    def setUp(self):
        self.clinical = pd.DataFrame({'sample_id': ['s2', 's1', 's3'], 'patient_id': ['P2', 'P1', 'P3']})
        self.source = pd.DataFrame({'id': ['P1', 'P2', 'P4'], 'event': [1, 0, 1], 'time': [2., 5., 8.]})

    def recover(self, **kwargs):
        return link(kwargs.get('clinical', self.clinical), kwargs.get('source', self.source),
                    key='id', event='event', time='time', endpoint='metastasis', unit='years')

    def test_exact_patient_join_preserves_assay_order_and_missingness(self):
        result, audit = self.recover()
        self.assertEqual(result.sample_id.tolist(), ['s2', 's1', 's3'])
        self.assertEqual(result.metastasis_months.iloc[:2].tolist(), [60., 24.])
        self.assertEqual(result.metastasis_event.iloc[:2].tolist(), [0, 1])
        self.assertTrue(pd.isna(result.metastasis_event.iloc[2]))
        self.assertEqual(audit.matched.tolist(), [True, True, False])

    def test_conflicting_existing_event_or_time_is_rejected(self):
        for field, value in [('metastasis_event', 1), ('metastasis_months', 61.)]:
            clinical = self.clinical.copy()
            clinical[field] = [value, None, None]
            with self.assertRaisesRegex(ValueError, 'conflicts'):
                self.recover(clinical=clinical)

    def test_duplicate_source_and_invalid_durations_are_rejected(self):
        with self.assertRaisesRegex(ValueError, 'duplicate'):
            self.recover(source=pd.concat([self.source, self.source.iloc[:1]]))
        for value in [-1., float('nan'), 0.]:
            source = self.source.copy()
            source.loc[0, 'time'] = value
            with self.assertRaisesRegex(ValueError, 'Invalid'):
                self.recover(source=source)

    def test_identifiers_are_not_fuzzy_matched(self):
        source = self.source.copy()
        source.loc[0, 'id'] = 'P01'
        result, audit = self.recover(source=source)
        self.assertFalse(audit.matched.iloc[1])
        self.assertTrue(pd.isna(result.metastasis_event.iloc[1]))
