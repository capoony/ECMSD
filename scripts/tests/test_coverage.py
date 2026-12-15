import gzip
import os
import sys
import tempfile
import unittest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import coverage as cov


def paf(read, ref, start, end, mapq=60, ref_len=100):
    return "\t".join(map(str, [read, 50, 0, 50, "+", ref, ref_len, start, end, 50, 50, mapq])) + "\n"


def run(lines, gz=True):
    d = tempfile.mkdtemp()
    p = os.path.join(d, "x.paf" + (".gz" if gz else ""))
    with (gzip.open if gz else open)(p, "wt") as fh:
        fh.writelines(lines)
    out = os.path.join(d, "cov.txt")
    cov.coverage(p, out)
    with open(out) as fh:
        return [l.rstrip("\n").split("\t") for l in fh][1:]


class CoverageTests(unittest.TestCase):

    def test_both_mates_count(self):
        # minimap2 names paired mates r/1 and r/2 in the PAF
        (row,) = run([paf("r/1", "A", 0, 50), paf("r/2", "A", 50, 100)])
        self.assertEqual(row, ["A", "100", "1.00", "0.00", "100.00"])

    def test_partial_coverage(self):
        (row,) = run([paf("r", "A", 0, 50, mapq=0)])
        self.assertEqual(row[2:], ["0.50", "0.50", "50.00"])

    def test_plain_file(self):
        (row,) = run([paf("r", "A", 0, 100)], gz=False)
        self.assertEqual(row[4], "100.00")

    def test_std_uses_squared_depth(self):
        # depth 2 on half of 100 positions: mean 1, variance (200/100 - 1) = 1
        (row,) = run([paf("r", "A", 0, 50), paf("s", "A", 0, 50)])
        self.assertEqual(row[2:], ["1.00", "1.00", "50.00"])

    def test_zero_length_reference_gives_zeros(self):
        (row,) = run([paf("r", "A", 0, 0, ref_len=0)])
        self.assertEqual(row, ["A", "0", "0.00", "0.00", "0.00"])

    def test_lines_with_fewer_than_12_fields_are_skipped_not_fatal(self):
        short = "\t".join(["x", "50", "0", "50", "+", "B", "100", "0", "50", "50", "50"]) + "\n"
        rows = run([short, paf("r", "A", 0, 100)])
        self.assertEqual([r[0] for r in rows], ["A"])


if __name__ == "__main__":
    unittest.main()
