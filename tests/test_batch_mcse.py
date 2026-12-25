import numpy as np
import unittest
from diachron.diagnostics.convergence import batch_mcse_profile


class BatchProfileTest(unittest.TestCase):
    def test_batch_profile_matches_direct_and_keeps_chain_boundaries(self):
        x=np.array([[0.,1.,2.,3.,4.,5.,6.],[10.,10.,12.,12.,14.,14.,90.]])
        for size in (2,3):
            result=batch_mcse_profile(x,[size])[0]
            blocks=[list(row[i:i+size]) for row in x for i in range(0,6,size)]
            m=np.array([sum(b)/size for b in blocks])
            flat=np.array(blocks).ravel()
            assert result["blocks"]==len(m)
            assert result["discarded_draws"]==2
            np.testing.assert_allclose(result["batch_mcse"], m.std(ddof=1)/np.sqrt(len(m)))
            np.testing.assert_allclose(result["iid_mcse"], flat.std(ddof=1)/np.sqrt(len(flat)))
            np.testing.assert_allclose(result["variance_inflation"], (result["batch_mcse"]/result["iid_mcse"])**2)

    def test_batch_profile_constant_validation_and_scaling(self):
        assert batch_mcse_profile([2.,2.,2.,2.],[2])[0]["variance_inflation"] is None
        x=np.array([1.,2.,3.,4.,5.,6.,7.,8.])
        a=batch_mcse_profile(x,[2,4])
        b=batch_mcse_profile(x*1e100,[2,4])
        for p,q in zip(a,b):
            np.testing.assert_allclose(q["variance_inflation"], p["variance_inflation"])
            np.testing.assert_allclose(q["batch_mcse"]/1e100, p["batch_mcse"])
        for bad in (0,True,1.2,9):
            with self.assertRaises(ValueError): batch_mcse_profile(x,[bad])
