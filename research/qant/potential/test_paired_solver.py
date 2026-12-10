import unittest

import numpy as np
from paired_solver import solve_pair, solve_pcg_pair
from refinement import pcg
from residual_reuse import refine_reuse


class PairedSolverTests(unittest.TestCase):
    def test_independent_trajectories_and_odd_tail(self):
        a = np.array([[4., 1.], [1., 3.]])
        b = [np.array([1., 0.]), np.array([1., 2.])*1e-3]
        d = [np.diag(a), np.diag(a)]
        apply = [lambda z: a@z, lambda z: a@z]
        def direction(active):
            return {i: (np.linalg.solve(a,r) if i == 0 else r/d[i]) for i,r in active.items()}
        results, counts = solve_pair(b, apply, d, direction, 1e-10, 100, [5.,5.])
        for i,(x,report) in enumerate(results):
            ref,ref_report = refine_reuse(b[i],apply[i],lambda r,i=i: direction({i:r})[i],d[i],1e-10,100,5.)
            self.assertTrue(report['converged'])
            np.testing.assert_array_equal(x,ref)
            self.assertEqual(report,ref_report)
        self.assertEqual(counts[2],1)
        self.assertGreater(counts[1],0)

    def test_fp64_pcg_pair_matches_independent_reference(self):
        a = [np.diag([2., 4.]),np.array([[4., 1.], [1., 3.]])]
        b = [np.ones(2),np.array([2., 1.])]
        d = [np.diag(x) for x in a]
        def apply(active):
            return {i:a[i]@x for i,x in active.items()}
        rows,counts = solve_pcg_pair(b,d,apply,1e-12,10)
        for i,(x,row) in enumerate(rows):
            expected, report = pcg(b[i],lambda z,i=i:a[i]@z,d[i],1e-12,10)
            np.testing.assert_array_equal(x,expected)
            self.assertEqual(row,report)
        self.assertGreater(counts[2],0)
        self.assertGreater(counts[1],0)

    def test_zero_rhs_pcg_does_not_consume_operator(self):
        def apply(active):
            self.assertEqual(set(active),{1})
            return active
        rows,counts=solve_pcg_pair([np.zeros(2),np.ones(2)],[np.ones(2)]*2,apply,1e-12,3)
        self.assertTrue(all(row['converged'] for _,row in rows))
        self.assertEqual(rows[0][1]['exact_calls'],0)
        self.assertEqual(counts[2],0)

    def test_zero_rhs_never_enters_pair(self):
        b = [np.zeros(2),np.ones(2)]
        def direction(active):
            self.assertEqual(set(active),{1})
            return active
        result,counts=solve_pair(b,[lambda x:x]*2,[np.ones(2)]*2,direction,1e-12,3,[1.,1.])
        self.assertTrue(all(row['converged'] for _,row in result))
        self.assertEqual(counts[2],0)
        self.assertEqual(counts[1],1)

    def test_exhausted_one_channel_does_not_fake_success(self):
        a=np.array([[4.,1.],[1.,3.]])
        b=[np.ones(2),np.ones(2)]
        out,_=solve_pair(b,[lambda x:x,lambda x:a@x],[np.ones(2)]*2,lambda active:active,1e-13,1,[1.,5.])
        self.assertTrue(out[0][1]['converged'])
        self.assertFalse(out[1][1]['converged'])


if __name__ == '__main__':
    unittest.main()
