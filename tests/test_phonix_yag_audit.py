import io
import tarfile
import tempfile
import unittest
from pathlib import Path

from experiments.phonix_yag_audit import (
    CM1_TO_MEV,
    RTA_TAU_PS_CM1,
    _resolve_archive,
    main,
    parse_gamma_blocks,
    parse_isotope_linewidths,
    parse_qpoint_weights,
    parse_temperature_grid,
    summarize_band_rows,
    summarize_mesh,
    weighted_median,
)


class PhonixYagAuditTests(unittest.TestCase):
    def test_qpoint_weights_are_read_from_result_grid(self):
        text = """#KPOINT
2 2 2
2
1: 0 0 0 0.25
2: 0.5 0.5 0.5 0.75
#END KPOINT
"""
        self.assertEqual(parse_qpoint_weights(text), {1: 0.25, 2: 0.75})

    def test_temperature_grid_maps_300k_to_sixth_value(self):
        text = """#TEMPERATURE
50 1000 50
#END TEMPERATURE
"""
        grid = parse_temperature_grid(text)
        self.assertEqual(grid[5], 300)
        self.assertEqual(grid[9], 500)

    def test_gamma_blocks_preserve_mode_and_temperature_axes(self):
        text = """#GAMMA_EACH
1 7
1
0 0 0
0.0
3.0
#END GAMMA_EACH
"""
        self.assertEqual(parse_gamma_blocks(text), {(1, 7): (0.0, 3.0)})

    def test_isotope_linewidths_parse_mode_keys(self):
        text = """# Irred. knum, mode num, frequency [cm^-1], Gamma_iso [cm^-1]
1 7 400.0 0.2
2 7 401.0 1000000000
"""
        self.assertEqual(
            parse_isotope_linewidths(text),
            {(1, 7): 0.2, (2, 7): 1_000_000_000.0},
        )

    def test_weighted_median_uses_qpoint_weights_once(self):
        self.assertEqual(weighted_median(((1.0, 0.25), (3.0, 0.75))), 3.0)

    def test_band_summary_flags_isotope_outlier_and_uses_rta_lifetime(self):
        frequency_cm1 = 50.0 / CM1_TO_MEV
        tau_q1 = RTA_TAU_PS_CM1 / (2.0 + 1_000_000.0)
        tau_q2 = RTA_TAU_PS_CM1 / (3.0 + 0.2)
        csv_text = (
            "ik,is,frequency[cm^-1],lifetime[ps],|velocity|[m/s],MFP[nm],multiplicity\n"
            f"1,7,{frequency_cm1},{tau_q1},1000,1,12\n"
            f"2,7,{frequency_cm1},{tau_q2},900,1,6\n"
        )
        result = summarize_band_rows(
            csv_text,
            qpoint_weights={1: 0.25, 2: 0.75},
            gamma3_by_mode={(1, 7): (2.0, 2.0), (2, 7): (3.0, 3.0)},
            isotope_by_mode={(1, 7): 1_000_000.0, (2, 7): 0.2},
            temperature_index=0,
            temperature_k=300,
        )
        self.assertEqual(result["rows"], 2)
        self.assertEqual(result["anomalous_isotope_rows"], 1)
        self.assertEqual(result["anomalous_qpoints"], [1])
        self.assertAlmostEqual(result["q_weighted_median_lifetime_ps"], tau_q2)
        self.assertAlmostEqual(result["q_weighted_median_clean_isotope_ps"], tau_q2)
        self.assertAlmostEqual(
            result["q_weighted_median_3ph_only_ps"],
            RTA_TAU_PS_CM1 / 3.0,
        )


    def test_mesh_summary_reads_archive_members_without_extracting_them(self):
        result_text = """#KPOINT
2 2 2
2
1: 0 0 0 0.25
2: 0.5 0.5 0.5 0.75
#END KPOINT
#TEMPERATURE
300 500 200
#END TEMPERATURE
#GAMMA_EACH
1 7
1
0 0 0
2.0
2.0
#END GAMMA_EACH
#GAMMA_EACH
2 7
1
0.5 0.5 0.5
3.0
3.0
#END GAMMA_EACH
"""
        isotope_text = "1 7 400.0 1000000\n2 7 400.0 0.2\n"
        frequency = 400.0
        tau_q1 = RTA_TAU_PS_CM1 / (2.0 + 1_000_000.0)
        tau_q2 = RTA_TAU_PS_CM1 / (3.0 + 0.2)
        csv_text = (
            "ik,is,frequency[cm^-1],lifetime[ps],|velocity|[m/s],MFP[nm],multiplicity\n"
            f"1,7,{frequency},{tau_q1},1000,1,12\n"
            f"2,7,{frequency},{tau_q2},900,1,6\n"
        )
        with tempfile.TemporaryDirectory() as directory:
            archive_path = Path(directory) / "fixture.tar.gz"
            with tarfile.open(archive_path, mode="w:gz") as archive:
                members = {
                    "fixture/kappa/3ph_lasso/7x7x7/Y3Al5O12.result": result_text,
                    "fixture/kappa/3ph_lasso/7x7x7/Y3Al5O12.self_isotope": isotope_text,
                    "fixture/kappa/3ph_lasso/7x7x7/tau_300K.csv": csv_text,
                    "fixture/kappa/3ph_lasso/7x7x7/tau_500K.csv": csv_text,
                }
                for name, content in members.items():
                    data = content.encode("utf-8")
                    info = tarfile.TarInfo(name)
                    info.size = len(data)
                    archive.addfile(info, io.BytesIO(data))
            with tarfile.open(archive_path, mode="r:gz") as archive:
                summary = summarize_mesh(archive, "7x7x7")
        self.assertEqual(summary["qpoints"], 2)
        self.assertAlmostEqual(summary["qpoint_weight_sum"], 1.0)
        self.assertEqual(summary["temperatures"]["300"]["anomalous_isotope_rows"], 1)
        self.assertAlmostEqual(
            summary["temperatures"]["300"]["q_weighted_median_lifetime_ps"],
            tau_q2,
        )



    def test_archive_path_rejects_parent_traversal_and_symlink_escape(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory) / "archives"
            root.mkdir()
            expected = root / "mp-3050.tar.gz"
            expected.write_bytes(b"fixture")
            self.assertEqual(_resolve_archive(root, "mp-3050.tar.gz"), expected.resolve())
            with self.assertRaises(ValueError):
                _resolve_archive(root, "../mp-3050.tar.gz")
            outside = Path(directory) / "outside.tar.gz"
            outside.write_bytes(b"outside")
            escaped = root / "mp-3050-volrelax.tar.gz"
            escaped.symlink_to(outside)
            with self.assertRaises(ValueError):
                _resolve_archive(root, "mp-3050-volrelax.tar.gz")



    def test_cli_rejects_caller_supplied_archive_paths(self):
        with self.assertRaises(SystemExit):
            main(["--archive-dir", "/tmp"])



if __name__ == "__main__":
    unittest.main()
