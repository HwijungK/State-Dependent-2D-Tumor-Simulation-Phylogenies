import csv
import math
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest


SCRIPT = Path(__file__).resolve().parents[1] / "bin" / "calculate-predicted-birthrate.py"


class PredictedBirthrateTests(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.directory = Path(temporary.name)
        self.log = self.directory / "posterior.log"
        with self.log.open("w", newline="") as file:
            file.write("# BEAST posterior samples\n")
            writer = csv.writer(file, delimiter="\t")
            writer.writerow(("Sample", "birthRateSVCanonical.center", "birthRateSVCanonical.edge", "deathRateSVCanonical"))
            writer.writerows(((0, math.log(2), 0, 0), (1000, math.log(2), math.log(2), 0), (2000, math.log(4), math.log(2), 0)))

    def run_cli(self, *extra):
        output = self.directory / "predictions.tsv"
        result = subprocess.run(
            [sys.executable, str(SCRIPT), str(self.log), "--output", str(output), *extra],
            capture_output=True, text=True, timeout=20,
        )
        self.assertEqual(result.returncode, 0, result.stderr)
        summary = dict(csv.reader(result.stdout.splitlines(), delimiter="\t"))
        self.assertEqual(set(summary), {"mean_probability_center", "mean_probability_edge", "mean_center_minus_edge"})
        self.assertIn("Wrote", result.stderr)
        with output.open() as file:
            samples = list(csv.DictReader(file, delimiter="\t"))
        return samples, summary

    def test_cli_writes_predictions_and_machine_readable_summary(self):
        samples, summary = self.run_cli()
        self.assertEqual(len(samples), 3)
        self.assertAlmostEqual(float(summary["mean_center_minus_edge"]), 0.25)
        self.assertAlmostEqual(float(samples[0]["birth_probability_center"]), 0.5)
        self.assertEqual(float(samples[0]["birth_probability_edge"]), 0)
        self.assertEqual(samples[-1]["Sample"], "2000")

    def test_burnin_applies_to_both_predictions_and_summary(self):
        samples, summary = self.run_cli("--burnin", "0.34")
        self.assertEqual([row["Sample"] for row in samples], ["1000", "2000"])
        self.assertAlmostEqual(float(summary["mean_probability_center"]), 0.625)
        self.assertAlmostEqual(float(summary["mean_probability_edge"]), 0.5)
        self.assertAlmostEqual(float(summary["mean_center_minus_edge"]), 0.125)


if __name__ == "__main__":
    unittest.main()
