"""Local cache validity and recovery checks; never contact the cluster."""

import json
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import pipeline as p


class MultiwfnCacheTests(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name)
        self.exe = self.root / "Multiwfn.exe"
        self.exe.write_text("test executable")
        self.settings = self.root / "settings.ini"
        self.settings.write_text("test settings")
        self.out = self.root / "molecule.out"
        self.out.write_text("Excited State 1: Triplet-A 2.0000 eV\nNormal termination of Gaussian\n")
        self.fchk = self.out.with_suffix(".fchk")
        self.fchk.write_text("test wavefunction")
        self.config = {"_work_root": self.root, "multiwfn": {"executable": str(self.exe)}}
        self.metrics = {field: 0.5 for field in p.MULTIWFN_METRIC_FIELDS}
        self.metrics["hole_electron_overlap"] = self.metrics["Sr"]

    def analyze(self, **kwargs):
        return p.analyze_multiwfn_files([(self.out, self.fchk)], self.config, **kwargs)

    def root_result(self):
        return ({1: self.metrics}, 0.01)

    def seed(self):
        with patch.object(p, "_calculate_multiwfn_roots", return_value=self.root_result()):
            result = self.analyze(force=True)
        self.assertEqual(result["counts"]["complete"], 1)
        return next((self.root / "multiwfn_results" / ".cache").glob("*.multiwfn.json"))

    def test_new_batch_reuses_cache_even_with_different_worker_count_and_timeout(self):
        self.seed()
        progress = []
        with patch.object(p, "_calculate_multiwfn_roots") as calculate:
            result = self.analyze(workers=2, timeout=900, progress_callback=progress.append)
        calculate.assert_not_called()
        self.assertEqual(result["counts"], {"complete": 0, "cached": 1, "failed": 0})
        self.assertEqual(progress[-1]["counts"]["cached"], 1)
        self.assertTrue(Path(result["csv"]).is_file())

    def test_changed_inputs_settings_and_executable_invalidate_cache(self):
        for name in ("out", "fchk", "settings", "exe"):
            with self.subTest(name=name):
                self.seed()
                target = getattr(self, name)
                target.write_text(target.read_text() + "\nchanged\n")
                with patch.object(p, "_calculate_multiwfn_roots", return_value=self.root_result()) as calculate:
                    result = self.analyze()
                calculate.assert_called_once()
                self.assertEqual(result["counts"]["complete"], 1)

    def test_changed_grid_load_order_and_force_bypass_cache(self):
        for kwargs in ({"grid_quality": 3}, {"load_order": "out_first"}, {"force": True}):
            with self.subTest(kwargs=kwargs):
                self.seed()
                with patch.object(p, "_calculate_multiwfn_roots", return_value=self.root_result()) as calculate:
                    result = self.analyze(**kwargs)
                calculate.assert_called_once()
                self.assertEqual(result["counts"]["cached"], 0)

    def test_failed_calculation_is_not_cached(self):
        with patch.object(p, "_calculate_multiwfn_roots", side_effect=p.PipelineError("test failure")):
            failed = self.analyze()
        self.assertEqual(failed["counts"]["failed"], 1)
        self.assertFalse(list((self.root / "multiwfn_results" / ".cache").glob("*.multiwfn.json")))
        with patch.object(p, "_calculate_multiwfn_roots", return_value=self.root_result()) as calculate:
            result = self.analyze()
        calculate.assert_called_once()
        self.assertEqual(result["counts"]["complete"], 1)

    def test_invalid_cache_is_ignored_and_recomputed(self):
        for invalid in ("{broken json", "[]", "null", "42"):
            with self.subTest(invalid=invalid):
                sidecar = self.seed()
                sidecar.write_text(invalid)
                with patch.object(p, "_calculate_multiwfn_roots", return_value=self.root_result()) as calculate:
                    result = self.analyze()
                calculate.assert_called_once()
                self.assertEqual(result["counts"]["failed"], 0)

    def test_nonfinite_or_incomplete_metrics_are_recomputed(self):
        for field in ("triplet_Sr", "Sr", "delta_r_angstrom", "triplet_lambda_index"):
            with self.subTest(field=field):
                sidecar = self.seed()
                record = json.loads(sidecar.read_text())
                record[field] = float("nan")
                sidecar.write_text(json.dumps(record))
                with patch.object(p, "_calculate_multiwfn_roots", return_value=self.root_result()) as calculate:
                    result = self.analyze()
                calculate.assert_called_once()
                self.assertEqual(result["counts"]["complete"], 1)

    def test_legacy_root_cache_is_reused_and_promoted_to_shared_cache(self):
        sidecar = self.seed()
        record = json.loads(sidecar.read_text())
        record.pop("multiwfn_executable_signature", None)
        legacy = sidecar.parent.parent / sidecar.name
        legacy.write_text(json.dumps(record))
        sidecar.unlink()
        with patch.object(p, "_calculate_multiwfn_roots") as calculate:
            result = self.analyze()
        calculate.assert_not_called()
        self.assertEqual(result["counts"]["cached"], 1)
        self.assertTrue(sidecar.is_file())
        self.assertTrue((Path(result["output_dir"]) / sidecar.name).is_file())


if __name__ == "__main__":
    unittest.main()
