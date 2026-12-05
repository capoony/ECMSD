import gzip
import os
import sys
import tempfile
import unittest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import common


class OpenerTests(unittest.TestCase):

    def setUp(self):
        self.dir = tempfile.mkdtemp()

    def path(self, name):
        return os.path.join(self.dir, name)

    def test_reads_plain_and_gzipped_by_content(self):
        plain, gz = self.path("a.txt"), self.path("b.tmp")  # gzip with a name that does not say so
        open(plain, "w").write("plain\n")
        with gzip.open(gz, "wt") as fh:
            fh.write("zipped\n")
        for p, want in ((plain, "plain"), (gz, "zipped")):
            with common.opener(p) as fh:
                self.assertEqual(fh.read().strip(), want)

    def test_writes_gzip_for_gz_name(self):
        p = self.path("o.gz")
        with common.opener(p, "wt") as fh:
            fh.write("x\n")
        with gzip.open(p, "rt") as fh:
            self.assertEqual(fh.read(), "x\n")

    def test_dash_is_stdin_or_stdout(self):
        self.assertIs(common.opener("-"), sys.stdin)
        self.assertIs(common.opener("-", "wt"), sys.stdout)

    def test_ref_taxid(self):
        self.assertEqual((common.ref_taxid("7"), common.ref_taxid("7|NC_1")), ("7", "7"))

    def test_load_names_keeps_scientific_names_only(self):
        p = self.path("names.dmp")
        open(p, "w").write("10\t|\tAnimalia\t|\t\t|\tscientific name\t|\n10\t|\tMetazoa\t|\t\t|\tsynonym\t|\n")
        self.assertEqual(common.load_names(p), {"10": "Animalia"})


if __name__ == "__main__":
    unittest.main()
