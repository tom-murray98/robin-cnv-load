import unittest
import numpy as np
from robin_cnv_load.core import analyse as analyse_default, subtract, resolve_masks, compressed_positions


def analyse(*args, **kwargs):
    kwargs.setdefault("baseline", 2.)
    return analyse_default(*args, **kwargs)


class BurdenTests(unittest.TestCase):
    def test_default_median_across_autosomal_bins(self):
        track = {'chr1': np.array([3., 3., 3., 6.]),
                 'chr2': np.array([1., np.nan, -1.]), 'chrX': np.full(100, 100.)}
        total, _, _ = analyse_default(track, 10, method='bins')
        self.assertEqual(total['baseline'], 3.)
        self.assertEqual(total['baseline_method'], 'autosomal_median')
        self.assertEqual((total['gain_bp'], total['loss_bp'], total['neutral_bp']), (10, 10, 30))
        # Entire-genome pooling, not a median of chromosome medians.
        total, _, _ = analyse_default({'chr1': np.full(9, 3.), 'chr2': np.array([8.])}, 10, method='bins')
        self.assertEqual(total['baseline'], 3.)

    def test_differential_median_negative_values_and_translation_invariance(self):
        values = np.array([-5., -1., -1., -1., 1., np.nan])
        total, _, segments = analyse_default({'chr1':values}, 10, delta=True, method='bins')
        self.assertEqual(total['baseline'], -1.)
        self.assertEqual(total['differential_offset'], 0.)
        self.assertEqual(total['signal_units'], 'difference')
        self.assertEqual((total['gain_bp'],total['loss_bp'],total['neutral_bp']), (10,10,30))
        self.assertEqual(total['unknown_bp'],10)
        self.assertTrue(all('median_difference' in s and 'median_log2' not in s for s in segments))
        shifted = analyse_default({'chr1':values+100}, 10, delta=True, method='bins')[0]
        self.assertEqual(shifted['baseline'],99.)
        self.assertEqual(total['altered_percent'],shifted['altered_percent'])
        zero = analyse_default({'chr1':np.zeros(10)}, 10, delta=True)[0]
        self.assertEqual(zero['baseline'],0.)
        self.assertEqual(zero['altered_percent'],0.)
        with self.assertRaisesRegex(ValueError, 'baseline'):
            analyse_default({'chr1':np.zeros(10)},10)

    def test_differential_thresholds_are_in_difference_units(self):
        values = {'chr1':np.array([-1., 0., 0., 0., .4, .8])}
        default = analyse_default(values,10,delta=True,method='bins')[0]
        strict = analyse_default(values,10,delta=True,method='bins',gain=.9,loss=-1.1)[0]
        self.assertEqual((default['gain_bp'],default['loss_bp']),(10,10))
        self.assertEqual(strict['altered_bp'],0)

    def test_exact_bp_mask_nan_and_chromosome_end(self):
        track = {'chr1': np.array([2., 4., 0., np.nan, 2.])}
        total, _, segments = analyse(track, 100, method='bins', lengths={'chr1': 450}, masks={'chr1': [(125, 175), (150, 190)]})
        self.assertEqual(total['gain_bp'], 35)
        self.assertEqual(total['loss_bp'], 100)
        self.assertEqual(total['neutral_bp'], 150)
        self.assertEqual(total['unknown_bp'], 100)
        self.assertEqual(total['masked_bp'], 65)
        self.assertEqual(total['callable_bp'], 285)
        self.assertAlmostEqual(total['altered_fraction'], 135 / 285)
        self.assertEqual(sum(s['end'] - s['start'] for s in segments), 285)

    def test_difference_neutral_zero_and_negative_loss(self):
        total, _, _ = analyse({'chr1': np.array([0., 1., -1., -2.])}, 10, method='bins', delta=True, baseline=0.)
        self.assertEqual((total['gain_bp'], total['loss_bp'], total['neutral_bp']), (10, 20, 10))

    def test_kernel_detects_known_blocks_and_whole_chromosome(self):
        total, _, _ = analyse({'chr1': np.repeat([2., 4., 1.], 100), 'chr2': np.full(100, 4.)}, 10)
        self.assertEqual((total['gain_bp'], total['loss_bp'], total['neutral_bp']), (2000, 1000, 1000))

    def test_genome_totals_use_unbounded_integers(self):
        total, _, _ = analyse({'chr1': np.full(100, 4.), 'chr2': np.full(100, 2.)}, 20_000_000)
        self.assertEqual(total['callable_bp'], 4_000_000_000)
        self.assertIsInstance(total['callable_bp'], int)

    def test_invalid_gap_never_bridged(self):
        total, _, segments = analyse({'chr1': np.array([4., np.nan, 1.])}, 10)
        self.assertEqual(total['unknown_bp'], 10)
        self.assertEqual([(s['start'], s['end']) for s in segments], [(0, 10), (20, 30)])

    def test_short_kernel_runs_remain_callable(self):
        for n in (2, 3):
            total, _, segments = analyse({'chr1': np.full(n, 3.)}, 10)
            self.assertEqual(total['gain_bp'], n * 10)
            self.assertEqual(len(segments), 1)

    def test_no_callable_fails(self):
        with self.assertRaises(ValueError):
            analyse({'chr1': np.array([np.nan, -1.])}, 10)

    def test_explicit_centromere_mask(self):
        import tempfile
        from pathlib import Path
        with tempfile.TemporaryDirectory() as tmp:
            bed = Path(tmp) / 'centromeres.bed'
            bed.write_text('chr1\t100\t200\n')
            masks, path = resolve_masks(bed)
            totals, _, _ = analyse({'chr1': np.full(3, 2.)}, 100,
                                   method='bins', masks=masks)
            self.assertEqual(totals['masked_bp'], 100)
            self.assertEqual(path, bed)
        self.assertEqual(resolve_masks(), ({}, None))
        self.assertEqual(resolve_masks(disabled=True), ({}, None))

    def test_whole_chromosome_calls_are_in_total_once(self):
        total, rows, _ = analyse(
            {'chr1': np.full(10, 3.), 'chr2': np.full(10, 1.),
             'chr3': np.full(10, 2.)}, 10, method='bins',
            lengths={'chr1': 100, 'chr2': 100, 'chr3': 100})
        self.assertEqual([r['whole_chromosome_state'] for r in rows],
                         ['gain', 'loss', 'none'])
        self.assertEqual(total['whole_chromosome_gain_count'], 1)
        self.assertEqual(total['whole_chromosome_loss_count'], 1)
        self.assertEqual(total['whole_chromosome_gain_bp'], 100)
        self.assertEqual(total['altered_bp'], 200)
        self.assertAlmostEqual(total['altered_fraction'], 2 / 3)

    def test_partial_chromosomes_are_not_confirmed(self):
        for lengths in (None, {'chr1': 1000}):
            _, rows, _ = analyse({'chr1': np.full(10, 3.)}, 10,
                                 method='bins', lengths=lengths)
            self.assertEqual(rows[0]['whole_chromosome_candidate'], 'gain')
            self.assertEqual(rows[0]['whole_chromosome_state'], 'unassessed')

    def test_whole_threshold_masks_unknown_and_mixed_calls(self):
        _, rows, _ = analyse(
            {'chr1': np.array([3.] * 9 + [2.]),
             'chr2': np.array([1.] * 5 + [3.] * 5),
             'chr3': np.array([3.] * 5 + [np.nan] * 5)},
            10, method='bins', lengths=dict(chr1=100, chr2=100, chr3=100),
            masks={'chr1': [(90, 100)]})
        self.assertEqual([r['whole_chromosome_state'] for r in rows],
                         ['gain', 'none', 'unassessed'])
        _, rows, _ = analyse({'chr1': np.array([3.] * 9 + [2.])}, 10,
                             method='bins', lengths={'chr1': 100})
        self.assertEqual(rows[0]['whole_chromosome_state'], 'gain')
        for threshold in (.5, 1.1, np.nan):
            with self.assertRaises(ValueError):
                analyse({'chr1': np.ones(10)}, 10, whole_fraction=threshold)

    def test_compressed_coordinates_union_and_boundaries(self):
        np.testing.assert_array_equal(
            compressed_positions([0, 10, 20, 30, 40, 50, 100], 100,
                                 [(10, 30), (20, 40), (90, 200)]),
            [0, 10, 10, 10, 10, 20, 60])

    def test_overlapping_masks(self):
        self.assertEqual(list(subtract(0, 100, [(10, 30), (20, 40), (50, 200)])), [(0, 10), (40, 50)])


if __name__ == '__main__':
    unittest.main()
