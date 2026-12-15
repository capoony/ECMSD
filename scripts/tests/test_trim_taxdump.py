import contextlib
import io
import os
import sys
import tempfile
import unittest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import trim_taxdump as tt


def _write(d, name, text):
    p = os.path.join(d, name)
    with open(p, "w") as fh:
        fh.write(text)
    return p


class TrimTaxdumpTests(unittest.TestCase):

    def setUp(self):
        self.d = tempfile.mkdtemp()
        self.nodes = _write(self.d, "nodes.dmp", "".join(f"{t}\t|\t{p}\t|\tx\t|\n" for t, p in
                            [(1, 1), (2, 1), (3, 2), (4, 1)]))
        self.names = _write(self.d, "names.dmp", "".join(f"{t}\t|\tn{t}\t|\t\t|\tscientific name\t|\n" for t in range(1, 5)))

    def test_fasta_taxids_takes_first_word_before_pipe(self):
        f = _write(self.d, "a.fa", ">3|acc1 Some species name\nAC\n>3|acc2 other\nAC\n>4 x\nAC\n")
        self.assertEqual(tt.fasta_taxids([f]), {"3", "4"})

    def test_keeps_ancestors_and_reports_missing_taxids(self):
        f = _write(self.d, "a.fa", ">3|acc one\nAC\n>77|acc two\nAC\n")
        on, nn = os.path.join(self.d, "on"), os.path.join(self.d, "nn")
        out, err = io.StringIO(), io.StringIO()
        with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
            tt.main(["--nodes", self.nodes, "--names", self.names, "--out-nodes", on, "--out-names", nn, f])
        self.assertEqual([l.split("\t")[0] for l in open(on)], ["1", "2", "3"])
        self.assertEqual([l.split("\t")[0] for l in open(nn)], ["1", "2", "3"])
        self.assertEqual(out.getvalue(), "77\n")
        self.assertEqual(err.getvalue(), "Taxonomy trimmed to 3 taxa for 2 database taxids (1 not in the taxonomy).\n")
        self.assertFalse(os.path.exists(on + ".tmp"))

    def test_exits_with_the_file_names_when_no_taxids(self):
        f = _write(self.d, "empty.fa", "")
        g = _write(self.d, "empty2.fa", "")
        with self.assertRaises(SystemExit) as cm:
            tt.main(["--nodes", self.nodes, "--names", self.names, "--out-nodes", "a", "--out-names", "b", f, g])
        self.assertEqual(cm.exception.code, f"Error: no taxids found in {f}, {g}")


if __name__ == "__main__":
    unittest.main()
