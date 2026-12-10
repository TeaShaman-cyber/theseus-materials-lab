"""Public CPU SDK numerical witnesses; expected failures are kept visible."""
import json
import unittest
from fractions import Fraction

import ml_dtypes as md
import numpy as np
from precision import product_reference
from qant_native_computing_toolkit import __version__, ai, native


class AccuracyWitnesses(unittest.TestCase):
    def test_exact_cancellation(self):
        x = np.array([[127/128, 1]], dtype=md.bfloat16)
        w = np.array([[129/128, -1]], dtype=md.bfloat16)
        exact = sum(Fraction(float(a))*Fraction(float(b)) for a,b in zip(x[0],w[0]))
        oracle = product_reference(x,w,md.bfloat16)
        y = native.linear_fprop(x,w)
        print(json.dumps({"sdk":__version__,"case":"cancellation","exact":str(exact),
                          "oracle":float(oracle[0,0]),"sdk_result":float(y[0,0])}),flush=True)
        self.assertEqual(exact, Fraction(-1,16384))
        np.testing.assert_array_equal(y,oracle)

    def test_softmax_shift_invariance(self):
        # Mathematically identical probabilities under common shifts.
        x = np.array([[0,0],[100,100],[-100,-100]],dtype=md.bfloat16)
        y = ai.softmax_fprop(x).astype(float)
        print(json.dumps({"sdk":__version__,"case":"softmax_shift",
                          "input":x.astype(float).tolist(),"output":str(y.tolist())}),flush=True)
        np.testing.assert_array_equal(y,np.full((3,2),.5))

    def test_dft_quantization_decomposition(self):
        rng=np.random.default_rng(3303)
        x=rng.normal(size=(8,120))+1j*rng.normal(size=(8,120))
        q=x.astype(md.bcomplex32)
        q64=q.astype(np.complex128)
        exact=np.fft.fft(x)
        packed=np.fft.fft(q64)
        output_only=packed.astype(md.bcomplex32).astype(np.complex128)
        y=native.dft(q).astype(np.complex128)
        norm=np.linalg.norm(exact,axis=-1)
        e_input=np.linalg.norm(packed-exact,axis=-1)/norm
        e_output=np.linalg.norm(output_only-packed,axis=-1)/norm
        e_impl=np.linalg.norm(y-output_only,axis=-1)/norm
        e_all=np.linalg.norm(y-exact,axis=-1)/norm
        np.testing.assert_allclose(e_input,np.linalg.norm(q64-x,axis=-1)/np.linalg.norm(x,axis=-1),atol=1e-14)
        self.assertTrue(np.all(e_all<=e_input+e_output+e_impl+1e-14))
        print(json.dumps({"sdk":__version__,"case":"dft_rowwise","input":e_input.tolist(),
                          "output":e_output.tolist(),"implementation_vs_rounded_fp64":e_impl.tolist(),
                          "total":e_all.tolist()}),flush=True)

    def test_synthetic_router_tie(self):
        # Exact two-expert linear router, deterministic first-index tie break.
        x = np.array([[127/128, 1]], dtype=md.bfloat16)
        w = np.array([[129/128, -1], [0, 0]], dtype=md.bfloat16)
        for exponent in (-4, 0, 4):
            q = (w.astype(np.float32) * 2.0**exponent).astype(md.bfloat16)
            exact = [sum(Fraction(float(a))*Fraction(float(b))
                         for a, b in zip(x[0], row)) for row in q]
            y = native.linear_fprop(x, q).astype(float)[0]
            print(json.dumps({"sdk": __version__, "case": "synthetic_router",
                              "scale_power": exponent, "exact": list(map(str, exact)),
                              "sdk_logits": y.tolist(),
                              "exact_choice": max(range(2), key=exact.__getitem__),
                              "sdk_choice": int(np.argmax(y))}), flush=True)
            self.assertLess(exact[0], exact[1])
            np.testing.assert_array_equal(y, [0., 0.])
            self.assertEqual(int(np.argmax(y)), 0)

    def test_kan_accumulation(self):
        # Same mathematical invariant as the upstream v2.5.1 Rust regression.
        x = np.zeros((1, 512), dtype=md.bfloat16)
        phis = np.zeros((1, 512, 1), dtype=md.bfloat16)
        ampls = np.ones_like(phis)
        ks = np.array([0.5], dtype=md.bfloat16)
        result = ai.calc_kan_layer_fprop(x, phis, ampls, ks).astype(float)
        print(json.dumps({"sdk": __version__, "case": "kan_sum",
                          "expected": 512, "actual": result.tolist()}), flush=True)
        np.testing.assert_array_equal(result, [[512.]])

    def test_linear_batch_partition(self):
        rng=np.random.default_rng(3304)
        x=rng.normal(size=(16,120)).astype(md.bfloat16)
        w=rng.normal(size=(13,120)).astype(md.bfloat16)
        a=native.linear_fprop(x,w)
        b=np.concatenate([native.linear_fprop(x[i:i+1],w) for i in range(len(x))])
        p=rng.permutation(len(x))
        c=native.linear_fprop(x[p],w)[np.argsort(p)]
        np.testing.assert_array_equal(a,b)
        np.testing.assert_array_equal(a,c)
        print(json.dumps({"sdk":__version__,"case":"linear_partition","equal":True}),flush=True)


if __name__ == "__main__":
    unittest.main()
