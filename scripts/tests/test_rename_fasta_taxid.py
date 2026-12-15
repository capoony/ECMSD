import io
import os
import sys
import tempfile
import unittest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import renameFASTA_taxid as rft


def _tmp_file(content, suffix=".txt"):
    fh = tempfile.NamedTemporaryFile(mode="w", suffix=suffix, delete=False)
    fh.write(content)
    fh.close()
    return fh.name


class LoadTaxidDictTests(unittest.TestCase):

    def test_parses_name_taxid_pairs(self):
        fh = io.StringIO("seqA\t100\nseqB\t200\n")
        self.assertEqual(dict(rft.load_taxid_dict(fh)), {"seqA": "100", "seqB": "200"})


class RenameFastaTests(unittest.TestCase):

    def test_renames_header_to_taxid_and_keeps_sequence(self):
        fasta = ">seqA description here\nACGT\nACGT\n"
        out = io.StringIO()
        rft.rename_fasta(io.StringIO(fasta), out, {"seqA": "100"})
        self.assertEqual(out.getvalue(), ">100\nACGT\nACGT\n")

    def test_skips_sequence_for_name_not_in_taxid_dict(self):
        fasta = ">unknownSeq\nACGT\n>seqA\nTTTT\n"
        out = io.StringIO()
        rft.rename_fasta(io.StringIO(fasta), out, {"seqA": "100"})
        self.assertEqual(out.getvalue(), ">100\nTTTT\n")

    def test_dedups_by_taxid_keeping_only_first_sequence(self):
        # seqA and seqB both map to taxid 100 -> only the first is kept
        fasta = ">seqA\nAAAA\n>seqB\nCCCC\n"
        out = io.StringIO()
        rft.rename_fasta(io.StringIO(fasta), out, {"seqA": "100", "seqB": "100"})
        self.assertEqual(out.getvalue(), ">100\nAAAA\n")


class MainTests(unittest.TestCase):

    def setUp(self):
        self._cleanup = []

    def tearDown(self):
        for path in self._cleanup:
            if os.path.exists(path):
                os.remove(path)

    def test_exits_when_input_file_missing(self):
        tx = _tmp_file("seqA\t100\n")
        self._cleanup.append(tx)
        with self.assertRaises(SystemExit):
            rft.main(["--input", "/no/such/input.fasta", "--Taxid", tx, "--output", "/dev/null"])

    def test_exits_when_taxid_file_missing(self):
        fa = _tmp_file(">seqA\nACGT\n", suffix=".fasta")
        self._cleanup.append(fa)
        with self.assertRaises(SystemExit):
            rft.main(["--input", fa, "--Taxid", "/no/such/taxid.tsv", "--output", "/dev/null"])

    def test_end_to_end_writes_renamed_fasta(self):
        fa = _tmp_file(">seqA desc\nACGT\n>seqB\nTTTT\n", suffix=".fasta")
        tx = _tmp_file("seqA\t100\nseqB\t200\n")
        out_fh = tempfile.NamedTemporaryFile(suffix=".fasta", delete=False)
        out_fh.close()
        self._cleanup.extend([fa, tx, out_fh.name])
        rft.main(["--input", fa, "--Taxid", tx, "--output", out_fh.name])
        with open(out_fh.name) as f:
            self.assertEqual(f.read(), ">100\nACGT\n>200\nTTTT\n")

    def test_text_before_the_first_header_is_kept(self):
        out = io.StringIO()
        rft.rename_fasta(io.StringIO("; comment\n>seqA\nAC\n"), out, {"seqA": "1"})
        self.assertEqual(out.getvalue(), "; comment\n>1\nAC\n")


if __name__ == "__main__":
    unittest.main()
