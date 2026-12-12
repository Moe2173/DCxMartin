"""Offline tests for the reference genome tables and segment loading (no network)."""
import unittest

import pandas as pd

from dc_martin.genome import chromosome_arms
from dc_martin.segments import segments_to_frame


class TestChromosomeArms(unittest.TestCase):
    def test_bands_are_merged_into_arms(self):
        bands = pd.DataFrame({
            'chrom': ['22', '22', '22', '22', '10'],
            'start': [0, 12_200_000, 14_700_000, 17_900_000, 0],
            'end': [12_200_000, 14_700_000, 17_900_000, 51_304_566, 40_200_000],
            'band': ['p12', 'p11.1', 'q11.1', 'q11.21', 'p11.1'],
            'stain': ['stalk', 'acen', 'acen', 'gneg', 'acen'],
        })
        arms = chromosome_arms(bands)
        ## sorted by chromosome number, not text: 10 before 22
        self.assertEqual(list(arms['chrom'] + arms['arm']), ['10p', '22p', '22q'])
        q = arms[(arms['chrom'] == '22') & (arms['arm'] == 'q')].iloc[0]
        self.assertEqual((q['start'], q['end'], q['length']), (14_700_000, 51_304_566, 36_604_566))


class TestSegmentsToFrame(unittest.TestCase):
    def test_columns_names_and_order(self):
        records = [
            {'sampleId': 's1', 'chromosome': '23', 'start': 5, 'end': 9, 'numberOfProbes': 3, 'segmentMean': 0.1},
            {'sampleId': 's1', 'chromosome': '10', 'start': 1, 'end': 4, 'numberOfProbes': 3, 'segmentMean': -0.5},
            {'sampleId': 's1', 'chromosome': '2', 'start': 1, 'end': 4, 'numberOfProbes': 3, 'segmentMean': 0.0},
        ]
        frame = segments_to_frame(records)
        self.assertEqual(list(frame.columns), ['sample', 'chrom', 'start', 'end', 'n_probes', 'seg_mean'])
        self.assertEqual(list(frame['chrom']), ['2', '10', 'X'])  # 23 renamed to X, numeric order


if __name__ == '__main__':
    unittest.main()
