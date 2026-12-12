"""Offline tests for the correlation engine (no network)."""
import unittest

import numpy as np
import pandas as pd

from dc_martin.correlation import correlate, correlate_all, cox_analysis


## A synthetic cohort where expression drives survival and differs by sex
def synthetic_cohort(n=200):
    rng = np.random.default_rng(1)
    expression = rng.normal(size=n)
    sex = np.where(np.arange(n) % 2 == 0, 'Female', 'Male')
    expression = expression + np.where(sex == 'Male', 1.0, 0.0)
    months = rng.exponential(60 / np.exp(0.8 * expression))
    return pd.DataFrame({
        'expression_z': expression,
        'age': rng.normal(65, 8, size=n),
        'sex': sex,
        'cna_group': rng.choice(['Deletion', 'Diploid', 'Gain/Amp'], size=n),
        'stage': rng.integers(1, 5, size=n).astype(float),
        'mutated': ['Mutated'] * 5 + ['Wild-type'] * (n - 5),
        'os_months': np.minimum(months, 100),
        'os_event': (months < 100).astype(float),
    })


TEST_TYPES = {'expression_z': 'continuous', 'age': 'continuous', 'sex': 'categorical',
             'cna_group': 'categorical', 'stage': 'ordinal', 'mutated': 'categorical',
             'overall_survival': 'survival'}


class EngineTests(unittest.TestCase):
    def setUp(self):
        self.table = synthetic_cohort()

    def test_test_is_picked_by_variable_types(self):
        expected = {
            ('expression_z', 'age'): 'Spearman',
            ('expression_z', 'sex'): 'Mann-Whitney',
            ('cna_group', 'expression_z'): 'Kruskal-Wallis',
            ('sex', 'cna_group'): 'chi-square',
            ('expression_z', 'overall_survival'): 'Cox PH',
            ('overall_survival', 'cna_group'): 'log-rank',
            ('stage', 'expression_z'): 'Spearman',
        }
        for (var_a, var_b), test in expected.items():
            with self.subTest(pair=(var_a, var_b)):
                self.assertEqual(correlate(self.table, var_a, var_b, TEST_TYPES)['test'], test)

    def test_real_signals_are_found(self):
        cox = correlate(self.table, 'expression_z', 'overall_survival', TEST_TYPES)
        self.assertLess(cox['p_value'], 0.001)
        self.assertGreater(cox['effect_size'], 1)
        self.assertLess(correlate(self.table, 'sex', 'expression_z', TEST_TYPES)['p_value'], 0.001)

    def test_small_groups_are_skipped(self):
        row = correlate(self.table, 'mutated', 'overall_survival', TEST_TYPES)
        self.assertTrue(np.isnan(row['p_value']))
        self.assertIn('fewer than 2 groups', row['note'])

    def test_no_events_is_skipped(self):
        table = self.table.assign(os_event=0.0)
        row = correlate(table, 'expression_z', 'overall_survival', TEST_TYPES)
        self.assertTrue(np.isnan(row['p_value']))
        self.assertIn('no events', row['note'])

    def test_missing_values_dropped_per_pair(self):
        table = self.table.copy()
        table.loc[:49, 'age'] = np.nan
        self.assertEqual(correlate(table, 'age', 'expression_z', TEST_TYPES)['n'], 150)
        self.assertEqual(correlate(table, 'sex', 'expression_z', TEST_TYPES)['n'], 200)

    def test_correlate_all_adds_q_values(self):
        results = correlate_all(self.table, TEST_TYPES)
        self.assertEqual(len(results), 21)
        tested = results['p_value'].notna()
        self.assertTrue((results.loc[tested, 'q_value'] >= results.loc[tested, 'p_value']).all())
        self.assertTrue(results.loc[~tested, 'q_value'].isna().all())

    def test_against_limits_pairs(self):
        results = correlate_all(self.table, TEST_TYPES, against=['overall_survival'])
        self.assertEqual(len(results), 6)
        self.assertTrue(((results['varA'] == 'overall_survival') | (results['varB'] == 'overall_survival')).all())

    def test_same_source_pairs_are_not_tested(self):
        types = {'copy_number': 'ordinal', 'cna_group': 'categorical'}
        table = pd.DataFrame({'copy_number': [0, 1] * 20, 'cna_group': ['Diploid', 'Gain/Amp'] * 20})
        self.assertEqual(len(correlate_all(table, types)), 0)

    def test_adjusted_cox(self):
        summary, n, events = cox_analysis(self.table, ['expression_z', 'age', 'sex', 'stage'], types=TEST_TYPES)
        self.assertEqual(list(summary.index), ['expression_z', 'age', 'stage', 'sex_Male'])
        self.assertEqual(n, 200)
        self.assertLess(summary.loc['expression_z', 'p_value'], 0.001)


if __name__ == '__main__':
    unittest.main()
