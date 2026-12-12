"""Offline tests for building the patient table (no network)."""
import unittest

import numpy as np
import pandas as pd

from dc_martin.patient_table import build_patient_table, parse_event, parse_stage


def raw_data():
    samples = [
        {'patientId': 'p1', 'sampleId': 's1-02', 'sampleType': 'Primary Solid Tumor'},
        {'patientId': 'p1', 'sampleId': 's1-01', 'sampleType': 'Primary Solid Tumor'},
        {'patientId': 'p2', 'sampleId': 's2-01', 'sampleType': 'Primary Solid Tumor'},
        {'patientId': 'p3', 'sampleId': 's3-06', 'sampleType': 'Metastatic'},
        {'patientId': 'p4', 'sampleId': 's4-01', 'sampleType': 'Primary Solid Tumor'},
    ]
    copy_number = [{'sampleId': 's2-01', 'alteration': 1}, {'sampleId': 's1-02', 'alteration': -2},
                  {'sampleId': 's1-01', 'alteration': 0}]
    expression_z = {'s1-01': -1.0, 's2-01': 2.0}
    expression_raw = {'s1-01': 3.0, 's2-01': 15.0}
    sequenced_ids = ['s1-01', 's2-01']
    mutations = [{'sampleId': 's2-01', 'mutationType': 'Missense_Mutation'}]
    clinical = {
        'p1': {'OS_MONTHS': '12', 'OS_STATUS': '1:DECEASED', 'AGE': '70', 'SEX': 'Male',
               'AJCC_PATHOLOGIC_TUMOR_STAGE': 'STAGE IIIA'},
        'p2': {'OS_MONTHS': '30', 'OS_STATUS': '0:LIVING', 'SEX': 'Female'},
        'p4': {'OS_MONTHS': '-1', 'OS_STATUS': 'DECEASED'},
    }
    return samples, copy_number, expression_z, expression_raw, sequenced_ids, mutations, clinical


class TableTests(unittest.TestCase):
    def setUp(self):
        self.table = build_patient_table(*raw_data()).set_index('patientId')

    def test_one_primary_sample_per_patient(self):
        self.assertEqual(list(self.table.index), ['p1', 'p2', 'p4'])
        self.assertEqual(self.table.loc['p1', 'sampleId'], 's1-01')

    def test_joined_by_sample_id(self):
        self.assertEqual(self.table.loc['p1', 'copy_number'], 0)
        self.assertEqual(self.table.loc['p2', 'cna_group'], 'Gain/Amp')
        self.assertEqual(self.table.loc['p2', 'expression_z'], 2.0)
        self.assertEqual(self.table.loc['p2', 'expression_log2'], 4.0)

    def test_missing_copy_number_is_not_diploid(self):
        self.assertTrue(pd.isna(self.table.loc['p4', 'copy_number']))
        self.assertTrue(pd.isna(self.table.loc['p4', 'cna_group']))

    def test_wild_type_vs_not_sequenced(self):
        self.assertEqual(self.table.loc['p1', 'mutated'], 'Wild-type')
        self.assertEqual(self.table.loc['p2', 'mutated'], 'Mutated')
        self.assertEqual(self.table.loc['p2', 'mutation_type'], 'Missense_Mutation')
        self.assertTrue(pd.isna(self.table.loc['p4', 'mutated']))

    def test_clinical_parsing(self):
        self.assertEqual(self.table.loc['p1', 'os_event'], 1)
        self.assertEqual(self.table.loc['p2', 'os_event'], 0)
        self.assertTrue(pd.isna(self.table.loc['p4', 'os_event']))
        self.assertTrue(pd.isna(self.table.loc['p4', 'os_months']))
        self.assertEqual(self.table.loc['p1', 'stage'], 3)
        self.assertEqual(self.table.loc['p1', 'age'], 70)
        self.assertTrue(pd.isna(self.table.loc['p2', 'age']))

    def test_expression_group_split_at_median(self):
        self.assertEqual(self.table.loc['p2', 'expression_group'], 'High')
        self.assertEqual(self.table.loc['p1', 'expression_group'], 'Low')
        self.assertTrue(pd.isna(self.table.loc['p4', 'expression_group']))

    def test_parsers(self):
        self.assertEqual(parse_event('1:PROGRESSION'), 1)
        self.assertEqual(parse_event('0:CENSORED'), 0)
        self.assertTrue(np.isnan(parse_event('[Not Available]')))
        self.assertEqual(parse_stage('STAGE IV'), 4)
        self.assertEqual(parse_stage('STAGE IB'), 1)
        self.assertTrue(np.isnan(parse_stage('[Discrepancy]')))


if __name__ == '__main__':
    unittest.main()
