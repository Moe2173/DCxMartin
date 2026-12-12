"""Offline tests for arm-level loss calling (no network). Coordinates are small made-up numbers."""
import unittest

import pandas as pd

from dc_martin.genome import gene_locations
from dc_martin.segments import (arm_loss_fraction, arm_loss_frequency, assign_arms, call_arm_losses, co_loss_table,
                                 gene_copy_state, lost_regions, regions_covering)

## One chromosome: p arm 0-100, q arm 100-300
ARMS = pd.DataFrame({'chrom': ['1', '1'], 'arm': ['p', 'q'], 'start': [0, 100], 'end': [100, 300]})


def segments(*rows):
    return pd.DataFrame(rows, columns=['sample', 'chrom', 'start', 'end', 'n_probes', 'seg_mean'])


def fraction_of(fractions, sample, arm):
    return fractions[(fractions['sample'] == sample) & (fractions['arm'] == arm)]['fraction_lost'].iloc[0]


class TestArmLosses(unittest.TestCase):
    def test_segment_crossing_centromere_is_split(self):
        pieces = assign_arms(segments(('s1', '1', 50, 200, 10, -0.8)), ARMS)
        self.assertEqual(list(zip(pieces['arm'], pieces['start'], pieces['end'])), [('p', 50, 100), ('q', 100, 200)])

    def test_split_losses_are_summed(self):
        ## q arm: 100-150 lost, 150-200 normal, 200-300 lost -> 150 of 200 lost
        fractions = arm_loss_fraction(segments(('s1', '1', 100, 150, 10, -0.6), ('s1', '1', 150, 200, 10, 0.0),
                                               ('s1', '1', 200, 300, 10, -0.7)), ARMS)
        self.assertAlmostEqual(fraction_of(fractions, 's1', 'q'), 0.75)

    def test_unmeasured_stretch_is_not_counted(self):
        ## only 150-300 of the q arm has a segment, all lost -> 100%, not 75%
        fractions = arm_loss_fraction(segments(('s1', '1', 150, 300, 10, -0.6)), ARMS)
        self.assertAlmostEqual(fraction_of(fractions, 's1', 'q'), 1.0)
        self.assertEqual(list(fractions['arm']), ['q'])  # no data on p -> no row

    def test_threshold_is_strict(self):
        fractions = arm_loss_fraction(segments(('s1', '1', 100, 300, 10, -0.3)), ARMS, threshold=-0.3)
        self.assertEqual(fraction_of(fractions, 's1', 'q'), 0.0)

    def test_calls_and_frequency(self):
        fractions = arm_loss_fraction(segments(('s1', '1', 100, 300, 10, -0.9), ('s2', '1', 100, 300, 10, 0.1),
                                               ('s1', '1', 0, 100, 10, 0.0), ('s2', '1', 0, 100, 10, 0.0)), ARMS)
        frequency = arm_loss_frequency(call_arm_losses(fractions))
        self.assertEqual(list(frequency['arm_name']), ['1q', '1p'])
        self.assertEqual(list(frequency['percent_lost']), [50.0, 0.0])


GENES = pd.DataFrame({'gene': ['A', 'B'], 'chrom': ['1', '1'], 'start': [120, 220], 'end': [130, 230]})


class TestGenes(unittest.TestCase):
    def test_gene_locations_span_transcripts_and_skip_haplotypes(self):
        refgene = pd.DataFrame({'chrom': ['1', '1', '6_ssto_hap7'], 'start': [100, 90, 5], 'end': [200, 150, 9],
                                'gene': ['A', 'A', 'A']})
        location = gene_locations(refgene, ['A']).iloc[0]
        self.assertEqual((location['chrom'], location['start'], location['end']), ('1', 90, 200))

    def test_gene_on_segment_boundary_gets_weighted_mean(self):
        ## gene A 120-130: 125-130 at -1.0, 120-125 at 0.0 -> -0.5
        states = gene_copy_state(segments(('s1', '1', 100, 125, 10, 0.0), ('s1', '1', 125, 300, 10, -1.0)), GENES)
        a = states[states['gene'] == 'A'].iloc[0]
        self.assertAlmostEqual(a['seg_mean'], -0.5)
        self.assertTrue(a['lost'])

    def test_co_loss_table(self):
        ## s1: both lost; s2: A lost only (breakpoint between A and B); s3: neither
        states = gene_copy_state(segments(('s1', '1', 100, 300, 10, -0.8),
                                          ('s2', '1', 100, 200, 10, -0.8), ('s2', '1', 200, 300, 10, 0.0),
                                          ('s3', '1', 100, 300, 10, 0.1)), GENES)
        table = co_loss_table(states, 'A', 'B')
        self.assertEqual(table.loc['lost', 'lost'], 1)
        self.assertEqual(table.loc['lost', 'normal'], 1)
        self.assertEqual(table.loc['normal', 'normal'], 1)
        self.assertEqual(table.loc['normal', 'lost'], 0)


class TestLostRegions(unittest.TestCase):
    def test_neighbouring_lost_segments_are_merged(self):
        regions = lost_regions(segments(('s1', '1', 100, 150, 10, -0.5), ('s1', '1', 150, 250, 10, -0.9),
                                        ('s1', '1', 250, 280, 10, 0.0), ('s1', '1', 280, 300, 10, -0.6),
                                        ('s2', '1', 100, 300, 10, -0.7)), '1')
        self.assertEqual(list(zip(regions['sample'], regions['start'], regions['end'])),
                         [('s1', 100, 250), ('s1', 280, 300), ('s2', 100, 300)])
        self.assertEqual(list(regions['n_segments']), [2, 1, 1])

    def test_regions_covering_genes(self):
        ## region 100-125 overlaps part of A (120-130) -> counts; B (220-230) untouched
        regions = regions_covering(lost_regions(segments(('s1', '1', 100, 125, 10, -0.8)), '1'), GENES)
        self.assertEqual((regions['covers_A'].iloc[0], regions['covers_B'].iloc[0]), (True, False))


if __name__ == '__main__':
    unittest.main()
