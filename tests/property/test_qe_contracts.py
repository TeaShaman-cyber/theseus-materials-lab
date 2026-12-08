"""Generated abstract and implementation-contract checks (separate claims)."""
import math
import unittest
from fractions import Fraction

from compare_physical import compare
from fortran_crap import score
from hypothesis import given, settings
from hypothesis import strategies as st
from mutation_native import oracle_rejects

PROFILE = settings(max_examples=200, deadline=None, derandomize=True, database=None)
SMALL = st.integers(-4, 4)
GAUSSIAN = st.tuples(SMALL, SMALL).map(lambda p: complex(*p))


@st.composite
def overlap_cases(draw):
    n = draw(st.integers(2, 8))
    k = draw(st.integers(1, n))
    m = draw(st.integers(1, 4))
    r = draw(st.integers(1, 4))

    def matrix(rows, cols):
        return draw(st.lists(st.lists(GAUSSIAN, min_size=cols, max_size=cols),
                             min_size=rows, max_size=rows))

    return matrix(n, r), matrix(n, k), matrix(n, m), draw(st.integers(1, n-1))


def adj(a):
    return [list(row) for row in zip(*[[x.conjugate() for x in row] for row in a])]


def mul(a, b):
    return [[sum(x*y for x, y in zip(row, col, strict=True))
             for col in zip(*b)] for row in a]


def add(a, b):
    return [[x+y for x, y in zip(row, col, strict=True)]
            for row, col in zip(a, b, strict=True)]


class AbstractOverlap(unittest.TestCase):
    @PROFILE
    @given(overlap_cases())
    def test_partition_and_side_effect_identity(self, case):
        # Small Gaussian integer components, all intermediate integer
        # operations far below the FP64 exact-integer limit.
        # This is an abstract identity witness, NOT a Fortran/MPI test.
        v, e, h, cut = case
        s = add(mul(v, adj(v)), [[int(i == j) for j in range(len(v))]
                                  for i in range(len(v))])
        sh = mul(s, h)
        ps = mul(adj(e), sh)
        w = mul(s, e)
        b = mul(adj(v), e)
        self.assertEqual(ps, add(mul(adj(e[:cut]), sh[:cut]),
                                 mul(adj(e[cut:]), sh[cut:])))
        self.assertEqual(mul(s, mul(e, ps)), mul(w, ps))
        self.assertEqual(mul(adj(v), mul(e, ps)), mul(b, ps))


class QAContracts(unittest.TestCase):
    @PROFILE
    @given(st.integers(1, 100), st.lists(st.integers(0, 1000), max_size=50))
    def test_crap_exact_rational_reference(self, cc, counts):
        cov, crap = score(cc, counts)
        if not counts:
            self.assertEqual((cov, crap), (None, None))
            return
        expected = Fraction(sum(x != 0 for x in counts), len(counts))
        self.assertTrue(math.isclose(cov, float(expected), abs_tol=1e-14))
        self.assertTrue(math.isclose(crap, float(cc+cc**2*(1-expected)**3), rel_tol=1e-14))
        self.assertGreaterEqual(crap, cc)
        self.assertLessEqual(crap, cc+cc**2)
        self.assertLessEqual(score(cc, [max(1, x) for x in counts])[1], crap)

    @PROFILE
    @given(st.sampled_from(("phase", "sign")), st.integers(0, 125),
           st.integers(1, 6), st.sampled_from((0., 1e-15, 1e-12, 1e-10, 1., math.inf, math.nan)))
    def test_mutation_classification(self, name, rc, variant, error):
        log = f"FP128 case=1 variant={variant} scaled_error= {error:.17g}"
        self.assertEqual(oracle_rejects(name, rc, log),
                         rc == 6 and variant == 6 and math.isfinite(error) and error > 1e-12)

    @PROFILE
    @given(st.lists(st.integers(-10000, 10000), min_size=1, max_size=40),
           st.integers(1, 100))
    def test_physical_compare_cannot_ignore_changed_element(self, values, shift):
        self.assertEqual(compare(values, values, 0, 0), 0)
        changed = list(values)
        changed[-1] += shift
        with self.assertRaises(ValueError):
            compare(values, changed, 0, 0)


if __name__ == "__main__":
    unittest.main()
