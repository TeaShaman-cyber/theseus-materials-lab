import unittest

import numpy as np
from paired_solver import solve_hybrid_pair
from residual_reuse import refine_reuse


class PairedFP64Tests(unittest.TestCase):
    def test_independent_refreshes_and_fallbacks(self):
        a=[np.array([[4.,1.],[1.,3.]]),np.diag([2.,4.])]
        b=[np.array([1.,2.]),np.array([2.,1.])*1e-3]
        d=[np.diag(v) for v in a]
        def exact(active):
            return {i:a[i]@x for i,x in active.items()}
        def direction(active):
            return {i:(r/d[i] if i==0 else np.zeros_like(r)) for i,r in active.items()}
        rows,counts=solve_hybrid_pair(b,d,direction,exact,1e-10,100,[5.,4.])
        for i,(x,row) in enumerate(rows):
            ref,report=refine_reuse(b[i],lambda z,i=i:a[i]@z,lambda r,i=i:direction({i:r})[i],d[i],1e-10,100,[5.,4.][i])
            np.testing.assert_array_equal(x,ref)
            self.assertEqual(row,report)
            self.assertTrue(row['converged'])
        self.assertGreater(counts['exact'][2],0)
        self.assertGreater(counts['exact'][1],0)
        self.assertEqual(sum(r['exact_calls'] for _,r in rows),counts['exact'][1]+2*counts['exact'][2])

    def test_zero_and_exhausted_channel(self):
        a=np.array([[4.,1.],[1.,3.]])
        b=[np.zeros(2),np.ones(2)]
        def exact(active):
            self.assertEqual(set(active),{1})
            return {i:a@x for i,x in active.items()}
        rows,counts=solve_hybrid_pair(b,[np.ones(2)]*2,lambda active:active,exact,1e-15,1,[5.,5.])
        self.assertTrue(rows[0][1]['converged'])
        self.assertFalse(rows[1][1]['converged'])
        self.assertEqual(counts['exact'][2],0)
        x,row=rows[1]
        self.assertAlmostEqual(row['verified_residual'],np.linalg.norm(b[1]-a@x)/np.linalg.norm(b[1]))
