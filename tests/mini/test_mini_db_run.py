"""End-to-end run on the mini database (tests/mini/db, from pastForward's synthetic test set).

HistA: D. melanogaster plus ~2% human mito spike-in. ModB: D. melanogaster only.
Skipped when minimap2 or Rscript is not on PATH (activate the ECMSD env).
"""
import csv
import os
import shutil
import subprocess
import tempfile
import unittest

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
DB = os.path.join(ROOT, "tests", "mini", "db")


def run(sample, out):
    subprocess.run(["bash", os.path.join(ROOT, "shell", "ECMSD.sh"), "-m",
                    os.path.join(ROOT, "tests", "mini", "reads", sample + ".fastq.gz"),
                    "-o", out, "-d", DB, "-t", "2", "--force"],
                   check=True, capture_output=True, text=True)
    with open(os.path.join(out, "mapping", "Mito_calls.txt")) as f:
        return list(csv.DictReader((l for l in f if not l.startswith("#")), delimiter="\t"))


@unittest.skipUnless(shutil.which("minimap2") and shutil.which("Rscript"), "needs the ECMSD env")
class MiniDbRun(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, self.tmp)

    def test_fly_plus_human_spike_in(self):
        rows = {r["call"]: r for r in run("HistA", self.tmp)}
        self.assertEqual(set(rows), {"Drosophila melanogaster", "Homo sapiens"})
        self.assertTrue(all(r["status"] == "confident" for r in rows.values()))
        self.assertAlmostEqual(float(rows["Drosophila melanogaster"]["proportion"]), 0.70, delta=0.03)
        self.assertAlmostEqual(float(rows["Homo sapiens"]["proportion"]), 0.30, delta=0.03)

    def test_fly_only(self):
        rows = run("ModB", self.tmp)
        self.assertEqual([(r["call"], r["status"]) for r in rows],
                         [("Drosophila melanogaster", "confident")])


if __name__ == "__main__":
    unittest.main()
