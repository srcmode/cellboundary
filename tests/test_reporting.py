import json, sys, tempfile, unittest
from pathlib import Path
from unittest import mock

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from cellboundary import reporting


class TestReporting(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        patcher = mock.patch.object(reporting, "ROOT", Path(self.tmp.name))
        patcher.start()
        self.addCleanup(patcher.stop)

    def test_rejects_path_traversal_ids_and_names(self):
        for bad in ("../CB-999", "CB/005", "", ".hidden", "..", "/absolute/x", None):
            with self.assertRaises(ValueError):
                reporting.Experiment(bad)
        exp = reporting.Experiment("CB-005")
        for bad in ("../metrics.json", "sub/metrics.json", "", ".."):
            with self.assertRaises(ValueError):
                exp.write_json(bad, {})

    def test_write_json_round_trips_and_leaves_no_part_files(self):
        exp = reporting.Experiment("CB-005")
        exp.write_json("metrics.json", {"accuracy": 0.5})
        written = json.loads((exp.out / "metrics.json").read_text())
        self.assertEqual(written, {"accuracy": 0.5})
        self.assertEqual(list(exp.out.glob("*.part")), [])

    def test_write_json_rejects_non_finite_metrics(self):
        exp = reporting.Experiment("CB-005")
        for bad in (float("nan"), float("inf"), float("-inf")):
            with self.assertRaises(ValueError):
                exp.write_json("metrics.json", {"accuracy": bad})
        self.assertFalse((exp.out / "metrics.json").exists())

    def test_finish_writes_all_artifacts_atomically(self):
        exp = reporting.Experiment("CB-005")
        runtime = exp.finish("Title", "Hypothesis", {"seed": 1}, "# Report\n")
        self.assertGreaterEqual(runtime, 0)
        for name in ("experiment_metadata.json", "environment.txt",
                     "analysis_report.md", "run.log"):
            self.assertTrue((exp.out / name).exists(), name)
        meta = json.loads((exp.out / "experiment_metadata.json").read_text())
        self.assertEqual(meta["experiment_id"], "CB-005")
        self.assertEqual(list(exp.out.glob("*.part")), [])


if __name__ == "__main__":
    unittest.main()
