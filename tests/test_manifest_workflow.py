import csv
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
import numpy as np
from robin_cnv_load.inputs import reference_lengths, table


class ManifestTests(unittest.TestCase):
    def test_default_median_and_profile_selection_cli(self):
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp);sample=p/'sample';sample.mkdir()
            ref=p/'ref.fai';ref.write_text(''.join(f'chr{i}\t1000\n' for i in range(1,23)))
            track={f'chr{i}':np.full(10,6. if i==1 else 3.) for i in range(1,23)}
            np.save(sample/'CNV.npy',track)
            np.save(sample/'CNV3.npy',{c:v-2 for c,v in track.items()})
            np.save(sample/'CNV_dict.npy',{'bin_width':100})
            for profile in ('CNV','CNV3'):
                cmd=[sys.executable,'-c','from robin_cnv_load.cli import analyse_main; analyse_main()',
                     '--samples',str(sample),'--reference',str(ref),'--output-dir',str(p/profile),
                     '--workers','1','--formats','png','--font','DejaVu Sans','--dpi','30']
                if profile=='CNV3':cmd+=['--profile','CNV3']
                run=subprocess.run(cmd,capture_output=True,text=True)
                self.assertEqual(run.returncode,0,run.stdout+run.stderr)
                result=json.loads((p/profile/'calls/sample/summary.json').read_text())
                self.assertEqual(result['baseline'],3. if profile=='CNV' else 1.)
                self.assertEqual(result['signal_units'],'log2' if profile=='CNV' else 'difference')
                self.assertEqual(result['gain_bp'],1000)
                self.assertEqual(result['whole_chromosome_gain_count'],1)
                with (p/profile/'samples.csv').open() as h:row=next(csv.DictReader(h))
                self.assertTrue(row['input'].endswith(profile+'.npy'))
                self.assertEqual(row['source'],'sample' if profile=='CNV' else 'difference')
                if profile=='CNV3':
                    strict=cmd.copy()
                    strict[strict.index('--output-dir')+1]=str(p/'strict')
                    strict+=['--difference-gain-threshold','4']
                    run=subprocess.run(strict,capture_output=True,text=True)
                    self.assertEqual(run.returncode,0,run.stdout+run.stderr)
                    self.assertEqual(json.loads((p/'strict/calls/sample/summary.json').read_text())['gain_bp'],0)


    def test_automatic_classification_vote_and_ties(self):
        from robin_cnv_load.tracks import classify
        from robin_cnv_load.inputs import sha
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp)
            self.assertEqual(classify(p,sha)['classification'],'Unclassified')
            (p/'NanoDX_scores.csv').write_text('timestamp,number_probes,"GBM, RTK II",MNG\n1,10,.99,.01\n2,20,.1,.9\n')
            (p/'random_forest_scores.csv').write_text('timestamp,GBM_RTK_II,MNG\n2,1,99\n')
            (p/'sturgeon_scores.csv').write_text('timestamp,number_probes,Mesenchymal - MNG - MNG,GBM RTK II\n2,20,.8,.2\n')
            result=classify(p,sha)
            self.assertEqual(result['classification'],'MNG')
            self.assertEqual(result['majority_votes'],3)
            (p/'sturgeon_scores.csv').unlink()
            (p/'random_forest_scores.csv').write_text('timestamp,GBM_RTK_II,MNG\n2,99,1\n')
            self.assertEqual(classify(p,sha)['classification'],'No majority')
            (p/'random_forest_scores.csv').write_text('timestamp,GBM_RTK_II,MNG\n2,50,50\n')
            result=classify(p,sha)
            self.assertEqual(result['classification'],'Single classifier: MNG')
            self.assertTrue(result['errors'])

    def test_fasta_index_lengths_and_duplicate_ids(self):
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp);ref=p/'ref.fa'
            ref.write_text(''.join(f'>{i}\nACGT\n' for i in range(1,23)))
            self.assertEqual(reference_lengths(ref),{f'chr{i}':4 for i in range(1,23)})
            t=p/'samples.csv';t.write_text('sample,cnv_path\na,a.npy\na,b.npy\n')
            with self.assertRaises(ValueError):table(t,['sample','cnv_path'])

    def test_manifest_cli_analysis_plot_resume_annotations_and_replot(self):
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp);out=p/'out'
            ref=p/'ref.fai';ref.write_text(''.join(f'chr{i}\t1000\n' for i in range(1,23)))
            for sample,value in [('gain',3.),('loss',1.)]:
                (p/sample).mkdir()
                np.save(p/sample/'CNV.npy',{f'chr{i}':np.full(10,value) for i in range(1,23)})
                np.save(p/sample/'CNV_dict.npy',{'bin_width':100})
            (p/'gain/coverage_main.csv').write_text('#rname,startpos,endpos,meandepth\n'+
                ''.join(f'chr{i},1,1000,{i}\n' for i in range(1,23)))
            for caller in ('NanoDX','PanNanoDX'):
                (p/f'gain/{caller}_scores.csv').write_text('timestamp,MNG,O IDH\n1,.9,.1\n')
            manifest=p/'samples.csv';manifest.write_text('sample,cnv_path\ngain,gain\nloss,loss/CNV.npy\n')
            classifications=p/'classifications.csv';classifications.write_text('sample,classification\ngain,Group A\nloss,Group B\n')
            coverage=p/'coverage.csv';coverage.write_text('sample,coverage_x\ngain,4.2\nloss,0\n')
            cmd=[sys.executable,'-c','from robin_cnv_load.cli import analyse_main; analyse_main()','--samples',str(manifest),
                 '--reference',str(ref),'--output-dir',str(out),'--classifications',str(classifications),
                 '--coverage',str(coverage),'--baseline','2','--workers','1','--formats','png','--font','DejaVu Sans','--dpi','30']
            def run(command):
                r=subprocess.run(command,capture_output=True,text=True)
                self.assertEqual(r.returncode,0,r.stdout+'\n'+r.stderr)
                return r
            run(cmd)
            self.assertTrue((out/'plots/cnv_load.png').exists())
            direct=[sys.executable,'-c','from robin_cnv_load.cli import analyse_main; analyse_main()','--samples',str(p/'gain'),
                    '--reference',str(ref),'--output-dir',str(p/'direct'),
                    '--baseline','2','--workers','1','--formats','png','--font','DejaVu Sans','--dpi','30']
            run(direct)
            self.assertEqual(json.loads((p/'direct/calls/gain/summary.json').read_text())['gain_percent'],100)
            depth=json.loads((p/'direct/calls/gain/coverage_provenance.json').read_text())
            self.assertEqual(depth['coverage_x'],11.5)
            self.assertTrue(depth['source'].endswith('gain/coverage_main.csv'))
            classification=json.loads((p/'direct/calls/gain/classification_provenance.json').read_text())
            self.assertEqual(classification['classification'],'MNG')
            self.assertEqual(json.loads((out/'calls/gain/classification_provenance.json').read_text())['classification'],'Group A')
            for sample,state in [('gain','gain'),('loss','loss')]:
                s=json.loads((out/'calls'/sample/'summary.json').read_text())
                self.assertEqual(s[state+'_percent'],100)
            with (out/'plots/cnv_load_rows.csv').open() as h:rows=list(csv.DictReader(h))
            self.assertEqual({r['group'] for r in rows},{'Group A','Group B'})
            self.assertEqual({r['sample']:float(r['coverage_x']) for r in rows},{'gain':4.2,'loss':0.})
            # Classification-only changes must reuse analysis; zero is a valid depth.
            classifications.write_text('sample,classification\ngain,Reviewed A\nloss,Reviewed B\n')
            run(cmd)
            with (out/'analysis_status.csv').open() as h:
                self.assertTrue(all(r['status']=='cached' for r in csv.DictReader(h)))
            # Changing analysis settings is rejected before any output mutation.
            before=(out/'analysis_config.json').read_bytes()
            bad=subprocess.run(cmd+['--baseline','3'],capture_output=True,text=True)
            self.assertNotEqual(bad.returncode,0)
            self.assertEqual((out/'analysis_config.json').read_bytes(),before)
            # Independent cached plotting still works after deleting source arrays.
            (p/'gain/CNV.npy').unlink();(p/'loss/CNV.npy').unlink()
            run([sys.executable,'-c','from robin_cnv_load.cli import plot_main; plot_main()','--cohort',str(out),
                 '--output-dir',str(p/'replot'),'--font','DejaVu Sans','--formats','png','--dpi','30'])
            self.assertTrue((p/'replot/cnv_load.png').exists())

    def test_required_inputs(self):
        result=subprocess.run([sys.executable,'-c','from robin_cnv_load.cli import analyse_main; analyse_main()'],capture_output=True,text=True)
        self.assertEqual(result.returncode,2)
        self.assertIn('--samples',result.stderr)
        self.assertIn('--reference',result.stderr)

if __name__=='__main__':unittest.main()
