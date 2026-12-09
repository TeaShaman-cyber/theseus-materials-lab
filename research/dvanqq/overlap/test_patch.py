"""Source-transfer contract for the narrow CPU CG path."""
import io
import re
import sys
import unittest
from contextlib import redirect_stdout
from pathlib import Path

from make_patch import HASHES, main, transform

ROOT = None


class Transfer(unittest.TestCase):
    def test_clock_reporting(self):
        if ROOT is None:
            self.skipTest("requires pinned QE files")
        report = transform("print_clock_ph", (ROOT.parent / "PHonon/PH/print_clock_ph.f90").read_text())
        def clocks(text, operation):
            return re.findall(r"(?im)^\s*call\s+"+operation+r"_clock\s*\(\s*'([^']+)'", text)

        starts, stops = set(), set()
        for name in ("ch_psi_all", "response_kernels"):
            old = (ROOT / (name+".f90")).read_text()
            new = transform(name, old)
            starts.update(set(clocks(new, "start")) - set(clocks(old, "start")))
            stops.update(set(clocks(new, "stop")) - set(clocks(old, "stop")))
        self.assertEqual(starts, {"ovlp_setup", "ovlp_apply"})
        self.assertEqual(starts, stops)
        self.assertLessEqual(starts, set(clocks(report, "print")))
        for clock in starts:
            self.assertEqual(clocks(report, "print").count(clock), 1)

    def test_reject_path_and_unknown_source(self):
        for args in ([], ["../response_kernels"], ["/tmp/source"], ["ch_psi_all", "extra"]):
            with self.assertRaises(ValueError), redirect_stdout(io.StringIO()):
                main(args, io.StringIO(""))

    def test_cli_exact_patch(self):
        if ROOT is None:
            self.skipTest("requires pinned QE files")
        output = io.StringIO()
        with redirect_stdout(output):
            for name in HASHES:
                path = (ROOT.parent / "PHonon/PH/print_clock_ph.f90"
                        if name == "print_clock_ph" else ROOT / (name+".f90"))
                main([name], io.StringIO(path.read_text()))
        expected = Path(__file__).resolve().parents[1] / "upstream/overlap.patch"
        self.assertEqual(output.getvalue(), expected.read_text())

    def test_hash_rejection(self):
        with self.assertRaises(ValueError):
            transform("ch_psi_all", "wrong")

    def test_preserved_beta_overlap(self):
        # Small exact Gaussian-integer fixture: V^H(E P)=(V^H E)P.
        def adj(a):
            return list(zip(*[[x.conjugate() for x in row] for row in a]))

        def mul(a, b):
            return [[sum(x*y for x,y in zip(row,col)) for col in zip(*b)] for row in a]

        v = [[1+2j, 2], [3j, 1-1j], [2, -1j]]
        e = [[1, 2j], [2+1j, 0], [1j, 3]]
        p = [[1-1j, 2], [3j, -2]]
        expected = mul(adj(v), mul(e,p))
        self.assertEqual(expected, mul(mul(adj(v),e),p))
        self.assertNotEqual(expected, mul(mul(list(zip(*v)),e),p))

    def test_pinned_sources(self):
        if ROOT is None:
            self.skipTest("requires pinned QE files")
        ch = transform("ch_psi_all", (ROOT / "ch_psi_all.f90").read_text())
        response = transform("response_kernels", (ROOT / "response_kernels.f90").read_text())
        self.assertIn("SUBROUTINE ch_psi_all (n, h, ah, e, ik, m)", ch)
        self.assertIn("CALL ch_psi_all_impl(n,h,ah,e,ik,m)", ch)
        self.assertIn("CALL myzgemm('N','N',n,m,k", ch)
        self.assertIn("becp%k, nkb", ch)
        self.assertIn("CALL prepare_overlap_cache(nbnd_occ(ikq), nbnd_occ(ikk), dpsi, &", response)
        call = response.index("CALL prepare_overlap_cache(")
        self.assertLess(response.index("CALL orthogonalize("), call)
        self.assertLess(call, response.index("dpsi(:, :) = (0.d0,0.d0)"))
        self.assertLess(call, response.index("CALL get_buffer(dpsi,"))
        helper = response.split("SUBROUTINE prepare_overlap_cache(", 1)[1].split(
            "END SUBROUTINE prepare_overlap_cache", 1)[0]
        self.assertIn(".NOT.cdfpt", helper)
        self.assertIn("basis_w = initial_basis(:,1:cache_k)", helper)
        self.assertIn("basis_b = becp%k(:,1:cache_k)", helper)
        self.assertLess(helper.index("CALL mp_min("), helper.index("ALLOCATE(basis_w"))
        self.assertNotIn("ALLOCATE(basis_w", response[:call])
        self.assertIn("CALL cgsolve_all(ch_psi_cached", response)
        self.assertIn("DEALLOCATE(basis_w,basis_b)", response)
        self.assertIn("CALL cgsolve_all(ch_psi_all,", response)


if __name__ == "__main__":
    ROOT = Path(sys.argv.pop())
    unittest.main()
