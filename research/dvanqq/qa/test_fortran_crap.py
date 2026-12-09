"""Small regression fixtures for source-bound Fortran coverage."""
import unittest
from types import SimpleNamespace

from fortran_crap import measure, procedure_record, score, source_record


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

    def test_measurement_contract(self):
        path = "LR_Modules/response_kernels.f90"
        name = "__response_kernels_MOD_sternheimer_kernel"
        functions = [{"name": name, "start_line": 2, "end_line": 8, "execution_count": 3}]
        g = {"file": "/build/"+path, "functions": functions, "lines": [
            {"function_name": name, "branches": [{"count": 2}, {"count": 0}, {"count": 0, "throw": True}]},
            {"function_name": "other", "branches": [{"count": 0}]},
        ]}
        source_fn = SimpleNamespace(name="sternheimer_kernel", start_line=2,
                                    end_line=8, cyclomatic_complexity=4)
        report = {"files": [g], "gcc_version": "fixture"}
        result = measure([source_fn], report, path, source_fn.name)
        self.assertEqual(result["crap"], 6)
        self.assertEqual(result["branches_total"], 2)
        self.assertEqual(result["execution_count"], 3)
        source_fn.name = "response_kernels::sternheimer_kernel"
        self.assertEqual(measure([source_fn], report, path, "sternheimer_kernel")["crap"], 6)
        source_fn.name = "sternheimer_kernel"
        functions[0]["end_line"] = 20
        with self.assertRaisesRegex(ValueError, "boundaries"):
            measure([source_fn], report, path, source_fn.name)
        functions[0]["end_line"] = 8
        functions[0]["execution_count"] = 0
        with self.assertRaisesRegex(ValueError, "no executed"):
            measure([source_fn], report, path, source_fn.name)
        functions[0]["execution_count"] = 3
        with self.assertRaisesRegex(ValueError, "unmatched source procedure"):
            measure([], report, path, source_fn.name)

    def test_internal_procedure_names(self):
        path = "LR_Modules/response_kernels.f90"
        name = "prepare_overlap_cache.1"
        f = SimpleNamespace(
            name="response_kernels::response_kernels::sternheimer_kernel.prepare_overlap_cache",
            start_line=326, end_line=357, cyclomatic_complexity=4)
        g = {"file": path, "functions": [
            {"name": name, "start_line": 326, "end_line": 357, "execution_count": 2520}],
            "lines": [{"function_name": name, "branches": [{"count": 1}, {"count": 0}]}]}
        result = measure([f], {"files": [g]}, path, "prepare_overlap_cache")
        self.assertEqual(result["crap"], 6)
        g["functions"].append(dict(g["functions"][0], name="prepare_overlap_cache.2"))
        with self.assertRaisesRegex(ValueError, "unmatched gcov procedure"):
            measure([f], {"files": [g]}, path, "prepare_overlap_cache")

    def test_distinct_coverage_views(self):
        path = "PHonon/PH/dvanqq.f90"
        name = "dvanqq_"
        source = "subroutine dvanqq\nallocate(a(1))\nif (x) a=0\ndeallocate(a)\nend subroutine\n"
        rows = [
            {"line_number": 2, "count": 1, "function_name": name,
             "branches": [{"count": 1}, {"count": 0}]},
            {"line_number": 3, "count": 1, "function_name": name,
             "branches": [{"count": 1}, {"count": 1}, {"count": 0, "throw": True}]},
            {"line_number": 4, "count": 0, "function_name": name,
             "branches": [{"count": 0}, {"count": 0}]},
            {"line_number": 5, "count": 1, "function_name": name,
             "branches": [{"count": 1}, {"count": 0}]},
            {"line_number": 3, "count": 0, "function_name": name, "branches": []},
        ]
        fn = {"name": name, "start_line": 1, "end_line": 5, "execution_count": 1}
        f = SimpleNamespace(name="dvanqq", start_line=1, end_line=5, cyclomatic_complexity=4)
        g = {"file": path, "functions": [fn], "lines": rows}
        r = measure([f], {"files": [g]}, path, "dvanqq", source_text=source)
        self.assertEqual(r["crap"], r["crap_compiler_branch"])
        self.assertEqual(r["branches_total"], 8)
        self.assertEqual(r["branches_covered"], 4)
        self.assertEqual((r["lines_covered"], r["lines_total"]), (3, 4))
        self.assertEqual(r["crap_line"], 4.25)
        self.assertEqual(r["memory_lifecycle_line_branches"], {"covered": 2, "total": 6})
        self.assertIsNone(r["basis_path_coverage"])
        self.assertIsNone(r["crap1"])
        self.assertIsNone(r["source_decision_coverage"])
        rows[0]["line_number"] = 99
        with self.assertRaisesRegex(ValueError, "source line"):
            measure([f], {"files": [g]}, path, "dvanqq", source_text=source)

    def test_partial(self):
        self.assertEqual(score(4, [1, 0]), (0.5, 6.0))

    def test_no_evidence(self):
        self.assertEqual(score(4, []), (None, None))

    def test_invalid(self):
        with self.assertRaises(ValueError):
            score(3, [-1])


if __name__ == "__main__":
    unittest.main()
