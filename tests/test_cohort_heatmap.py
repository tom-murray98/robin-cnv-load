import unittest
import numpy as np
from robin_cnv_load.tracks import rasterise

class HeatmapTests(unittest.TestCase):
    def test_bp_weighted_mean_unknown_and_mask_compression(self):
        edges, cn, bp = rasterise({'chr1':np.array([1.,3.,np.nan,4.])}, 10,
            {'chr1':40}, {'chr1':[(5,15)]}, ['chr1'], step=10)
        np.testing.assert_array_equal(edges,[0,10,20,30])
        np.testing.assert_allclose(cn,[2,np.nan,4],equal_nan=True)
        np.testing.assert_array_equal(bp,[10,0,10])

    def test_chromosome_boundaries_not_mixed_and_partial_bins(self):
        edges, cn, bp = rasterise({'chr1':np.array([1.,3.]),'chr2':np.array([4.])},
            10, {'chr1':15,'chr2':5}, {}, ['chr1','chr2'],step=20)
        np.testing.assert_array_equal(edges,[0,15,20])
        np.testing.assert_allclose(cn,[5/3,4])
        np.testing.assert_array_equal(bp,[15,5])

    def test_retained_masks_remain_missing(self):
        edges, cn, bp = rasterise({'chr1':np.array([0.,3.,-1.])},10,
            {'chr1':30},{'chr1':[(10,20)]},['chr1'],step=10,compress=False)
        np.testing.assert_allclose(cn,[0,np.nan,np.nan],equal_nan=True)

if __name__=='__main__':unittest.main()
