"""Small regression fixtures for source-bound Fortran coverage."""
import unittest

from fortran_crap import procedure_record, score, source_record


class ScoreTests(unittest.TestCase):
    def test_source_identity(self):
        files = [{"file": "/build/PHonon/PH/addusddens_pulay.f90"},
                 {"file": "/build/PHonon/PH/incdrhous.f90"}]
        self.assertEqual(source_record(files, "PHonon/PH/addusddens_pulay.f90"), files[0])
        with self.assertRaises(ValueError):
            source_record(files, "LR_Modules/addusddens_pulay.f90")

    def test_module_symbol(self):
        funcs = [{"name": "__response_kernels_MOD_sternheimer_kernel"},
                 {"name": "__response_kernels_MOD_sternheimer_kernel_freq"}]
        self.assertEqual(procedure_record(funcs, "sternheimer_kernel"), funcs[0])
        with self.assertRaises(ValueError):
            procedure_record(funcs, "sternheimer")

    def test_partial(self):
        self.assertEqual(score(4, [1, 0]), (0.5, 6.0))

    def test_no_evidence(self):
        self.assertEqual(score(4, []), (None, None))

    def test_invalid(self):
        with self.assertRaises(ValueError):
            score(3, [-1])


if __name__ == "__main__":
    unittest.main()
