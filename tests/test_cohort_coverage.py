import tempfile
from pathlib import Path
import unittest
from robin_cnv_load.tracks import calculate

class CoverageTests(unittest.TestCase):
    def test_reference_length_weighted_depth_includes_zero_depth_bases(self):
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp)/'coverage.csv'
            p.write_text('#rname,startpos,endpos,meandepth\nchr1,1,100,10\nchr2,1,300,0\nchrX,1,100,100\n')
            self.assertEqual(calculate(p,{'chr1':100,'chr2':300})['coverage_x'],2.5)

    def test_missing_duplicate_partial_and_invalid_fail(self):
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp)/'coverage.csv'
            for body in ('chr1,1,100,2\n','chr1,1,100,2\nchr1,1,100,3\nchr2,1,300,1\n',
                         'chr1,2,100,2\nchr2,1,300,1\n', 'chr1,1,100,nan\nchr2,1,300,1\n'):
                p.write_text('#rname,startpos,endpos,meandepth\n'+body)
                with self.assertRaises(ValueError):calculate(p,{'chr1':100,'chr2':300})

if __name__=='__main__':unittest.main()
