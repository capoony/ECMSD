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


def ecmsd(*args):
    return subprocess.run(["bash", os.path.join(ROOT, "shell", "ECMSD.sh"), *args],
                          capture_output=True, text=True)


def run(sample, out, db=DB):
    r = ecmsd("-m", os.path.join(ROOT, "tests", "mini", "reads", sample + ".fastq.gz"),
              "-o", out, "-d", db, "-t", "2", "--force")
    if r.returncode:
        raise AssertionError(r.stdout + r.stderr)
    with open(os.path.join(out, "mapping", "Mito_calls.txt")) as f:
        return list(csv.DictReader((l for l in f if not l.startswith("#")), delimiter="\t")), r.stdout


@unittest.skipUnless(shutil.which("minimap2") and shutil.which("Rscript"), "needs the ECMSD env")
class MiniDbRun(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, self.tmp)

    def test_fly_plus_human_spike_in(self):
        rows = {r["call"]: r for r in run("HistA", self.tmp)[0]}
        self.assertEqual(set(rows), {"Drosophila melanogaster", "Homo sapiens"})
        self.assertTrue(all(r["status"] == "confident" for r in rows.values()))
        self.assertAlmostEqual(float(rows["Drosophila melanogaster"]["proportion"]), 0.70, delta=0.03)
        self.assertAlmostEqual(float(rows["Homo sapiens"]["proportion"]), 0.30, delta=0.03)

    def test_fly_only(self):
        rows = run("ModB", self.tmp)[0]
        self.assertEqual([(r["call"], r["status"]) for r in rows],
                         [("Drosophila melanogaster", "confident")])

    def test_deleted_extra_refs_do_not_keep_grouping_or_raise_max_alns(self):
        # db_info.txt still describes 28 haplotypes per taxid, but extra_refs.fna.gz was deleted
        db = os.path.join(self.tmp, "db")
        shutil.copytree(DB, db)
        with open(os.path.join(db, "db_info.txt"), "w") as f:
            f.write("max_refs_per_taxid\t28\nn_extra_references\t27\nextended\t2026-11-21\n")
        rows, log = run("ModB", os.path.join(self.tmp, "out"), db)
        self.assertIn("Grouping references by taxid: no", log)
        self.assertNotIn("--max-alns set to", log)
        self.assertEqual([(r["call"], r["status"]) for r in rows], [("Drosophila melanogaster", "confident")])


class Options(unittest.TestCase):
    def test_group_by_taxid_no_is_refused(self):
        # with several references of one taxid the outputs can only be per taxid
        r = ecmsd("--group-by-taxid", "no", "-m", "x", "-o", "y", "-d", DB)
        self.assertNotEqual(r.returncode, 0)
        self.assertIn("--group-by-taxid must be auto or yes", r.stderr)


if __name__ == "__main__":
    unittest.main()
