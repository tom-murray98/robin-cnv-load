import csv
import json
from pathlib import Path
import tempfile
import unittest
from types import SimpleNamespace
import numpy as np
from robin_cnv_load.cohort import votes, normalise, cache_one, save_csv, digest
from robin_cnv_load.plotting import render


def record(classifier, label, probes=100, timestamp='2026-01-01'):
    return dict(classifier=classifier, top_class=label, number_probes=str(probes),
                result_time_utc=timestamp, source_file='scores.csv', source_row='2', score='.99')


class CohortTests(unittest.TestCase):
    def test_majority_votes_per_classifier_not_per_run(self):
        rs = [record('NanoDX', 'O IDH', n) for n in range(20)]
        rs += [record('Sturgeon', 'Glioma IDH - A IDH - A IDH'), record('RCNS2', 'A_IDH')]
        group, top, count, evidence = votes(rs)
        self.assertEqual((group, top, count), ('A IDH', 2, 3))
        self.assertEqual(json.loads(evidence)['NanoDX']['probes'], '19')

    def test_ties_plurality_single_and_class_harmonisation(self):
        self.assertEqual(votes([record('NanoDX', 'O IDH'), record('RCNS2', 'A_IDH')])[0], 'No majority')
        self.assertEqual(votes([record('NanoDX', 'O IDH')])[0], 'Single classifier: O IDH')
        self.assertEqual(votes([])[0], 'Unclassified')
        self.assertEqual(normalise('Glioblastoma - GBM - RTK II'), 'GBM RTK II')
        self.assertEqual(normalise('GBM_RTK_II'), 'GBM RTK II')
        self.assertEqual(normalise('Glioma IDH - A IDH - HG'), 'A IDH HG')

    def test_cache_invalidation_and_independent_replot(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp)
            (out/'calls').mkdir()
            sizes = out/'sizes.tsv'
            sizes.write_text(''.join(f'chr{i}\t1000\n' for i in range(1,23)))
            mask = out/'mask.bed'; mask.write_text('chr1\t400\t600\n')
            inp = out/'input.npz'
            np.savez_compressed(inp, chr1=np.full(10, 4.), chr2=np.full(10, 1.))
            meta = out/'input.json'; meta.write_text('{}')
            config = dict(chrom_sizes=str(sizes), chrom_sizes_sha256=digest(sizes),
                          centromere_bed=str(mask), gain_threshold=.3, loss_threshold=-.3,
                          penalty=10., baseline=2., whole_fraction=.9, method='kernel')
            row = dict(sample='test', input=str(inp), metadata=str(meta), source='sample',
                       bin_width=100, nanopore_group='Test', nhs_panel_group='', enabled='1')
            self.assertEqual(cache_one(row, out, config)['status'], 'complete')
            self.assertEqual(cache_one(row, out, config)['status'], 'cached')
            before = json.loads((out/'calls/test/complete.json').read_text())['cache_key']
            config['gain_threshold'] = .4
            self.assertEqual(cache_one(row, out, config)['status'], 'complete')
            after = json.loads((out/'calls/test/complete.json').read_text())['cache_key']
            self.assertNotEqual(before, after)
            (out/'analysis_config.json').write_text(json.dumps(config))
            save_csv(out/'samples.csv', [row])
            # Plot must work after original source arrays and metadata disappear.
            inp.unlink(); meta.unlink()
            args = SimpleNamespace(outdir=out, metadata=None, group_by='auto', font='DejaVu Sans',
                keep_centromeres=False, row_height=.18, width=10, gain_color='blue',
                loss_color='red', line_width=2.2, title=None, name='test_plot', dpi=50)
            render(args)
            self.assertTrue((out/'test_plot.pdf').exists())
            with (out/'test_plot_rows.csv').open() as h:
                self.assertEqual(list(csv.DictReader(h))[0]['group'], 'Test')
            row['group_override'] = 'Reviewed diagnosis'
            save_csv(out/'samples.csv', [row])
            render(args)
            with (out/'test_plot_rows.csv').open() as h:
                self.assertEqual(list(csv.DictReader(h))[0]['group'], 'Reviewed diagnosis')
            args.copy_number_heatmap = True
            args.heatmap_bin_bp = 100
            args.heatmap_max_cn = 4.
            render(args)
            with np.load(out/'test_plot_heatmap.npz') as z:
                self.assertEqual(z['copy_number'].shape[0], 1)
                self.assertTrue(np.any(z['copy_number'] == 4.))
                self.assertTrue(np.any(z['copy_number'] == 1.))


if __name__ == '__main__':
    unittest.main()
