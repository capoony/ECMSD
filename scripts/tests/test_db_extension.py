import contextlib
import gzip
import io
import json
import os
import sys
import tempfile
import unittest
from unittest import mock

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import call_species as cs
import extend_refs as er
import trim_taxdump as tt

# root 1 > 7214 (genus) > 7240 (D. simulans), 7226 (D. mauritiana); 99 is unrelated
NODES = "".join(f"{c}\t|\t{p}\t|\trank\t|\n" for c, p in
                [("1", "1"), ("7214", "1"), ("7240", "7214"), ("7226", "7214"), ("99", "1")])
NAMES = "".join(f"{t}\t|\tname{t}\t|\t\t|\tscientific name\t|\n" for t in ["1", "7214", "7240", "7226", "99"])
MERGED = "5555\t|\t7226\t|\n"


def write(path, text):
    with (gzip.open(path, "wt") if path.endswith(".gz") else open(path, "w")) as fh:
        fh.write(text)
    return path


class TrimTaxdumpTests(unittest.TestCase):

    def test_keeps_lineages_of_all_fastas_and_reports_missing(self):
        with tempfile.TemporaryDirectory() as d:
            nodes = write(os.path.join(d, "nodes.dmp.gz"), NODES)
            names = write(os.path.join(d, "names.dmp.gz"), NAMES)
            ref = write(os.path.join(d, "ref.fna.gz"), ">7240\nACGT\n")
            # gzipped under a .tmp name, as extend_database() passes it
            extra = os.path.join(d, "extra.fna.gz.tmp")
            os.rename(write(os.path.join(d, "x.gz"), ">7226|AF1.1\nACGT\n>424242|X.1\nAC\n"), extra)
            out_n, out_m = os.path.join(d, "n.dmp"), os.path.join(d, "m.dmp")
            stdout = io.StringIO()
            sys.stdout, old = stdout, sys.stdout
            try:
                tt.main(["--nodes", nodes, "--names", names, "--out-nodes", out_n,
                         "--out-names", out_m, ref, extra])
            finally:
                sys.stdout = old
            kept = {l.split("\t")[0] for l in open(out_n)}
            self.assertEqual(kept, {"1", "7214", "7240", "7226"})
            self.assertEqual({l.split("\t")[0] for l in open(out_m)}, kept)
            self.assertEqual(stdout.getvalue().split(), ["424242"])
            self.assertFalse(os.path.exists(out_n + ".tmp"))


class ExtendRefsTests(unittest.TestCase):

    def setUp(self):
        self.d = tempfile.TemporaryDirectory()
        nodes = write(os.path.join(self.d.name, "nodes.dmp.gz"), NODES)
        merged = write(os.path.join(self.d.name, "merged.dmp.gz"), MERGED)
        self.known, self.remap = er.load_taxonomy(nodes, merged)

    def tearDown(self):
        self.d.cleanup()

    def run_check(self, records, skip=()):
        return [(t, i, n) for t, i, _, n in er.check(records, self.known, self.remap, set(skip))]

    def test_merged_taxid_is_replaced(self):
        self.assertEqual(self.remap, {"5555": "7226"})
        out = self.run_check([("5555|AF2.1", "A" * 6000)])
        self.assertEqual(out[0][:2], ("7226", "AF2.1"))
        self.assertIn("merged into 7226", out[0][2])

    def test_rejects_bad_header_unknown_taxid_and_duplicates(self):
        recs = [("AF3.1", "A" * 6000), ("424242|AF4.1", "A" * 6000), ("7240|AF5.1", "A" * 6000),
                ("7240|AF5.1", "A" * 6000), ("7240|OLD.1", "A" * 6000)]
        out = self.run_check(recs, skip={"OLD.1"})
        self.assertEqual([i for _, i, _ in out], ["AF5.1"])
        self.assertEqual(out[0][2], "-")

    def test_taxid_already_in_database_is_noted(self):
        out = [(t, n) for t, _, _, n in er.check([("7240|A.1", "A" * 6000), ("7226|B.1", "A" * 6000)],
                                                  self.known, self.remap, set(), {"7240": 2})]
        self.assertIn("already has 2 reference(s)", out[0][1])
        self.assertEqual(out[1][1], "-")

    def test_short_and_refseq_records_are_kept_with_a_note(self):
        out = self.run_check([("7240|NC_1.1", "A" * 100)])
        self.assertIn("only 100 bp", out[0][2])
        self.assertIn("RefSeq NC_", out[0][2])

    def test_read_fasta_takes_first_header_token_and_joins_lines(self):
        recs = list(er.read_fasta(["> 7240|A.1 desc", ">7240|B.1 D. simulans", "AC", "GT", ""]))
        self.assertEqual(recs, [("7240|A.1", ""), ("7240|B.1", "ACGT")])

    def test_existing_ids_strip_taxid(self):
        p = write(os.path.join(self.d.name, "extra.fna.gz"), ">7240|AF1.1\nAC\n>7226|AF2.1\nAC\n")
        self.assertEqual(er.existing_ids(p), {"AF1.1", "AF2.1"})


def stderr_of(fn, *args, **kw):
    err = io.StringIO()
    with contextlib.redirect_stderr(err):
        res = fn(*args, **kw)
        if hasattr(res, "__next__"):
            res = list(res)
    return res, err.getvalue()


class CheckDetailTests(unittest.TestCase):

    known = {"1", "7214", "7240", "7226"}

    def check(self, records, remap=None, skip=(), have=None):
        return stderr_of(er.check, records, self.known, remap or {}, set(skip), have)

    def test_length_limit_is_inclusive(self):
        out, err = self.check([("7240|A.1", "A" * 5000), ("7240|B.1", "A" * 4999)])
        self.assertEqual([o[3] for o in out], ["-", "only 4999 bp, probably not a complete mitogenome"])
        self.assertEqual(err, "Warning B.1: only 4999 bp, probably not a complete mitogenome.\n")

    def test_notes_are_joined_and_use_the_current_taxid(self):
        out, err = self.check([("5555|NC_9.1", "A" * 10)], remap={"5555": "7226"}, have={"7226": 1, "5555": 9})
        self.assertEqual(out, [("7226", "NC_9.1", "A" * 10,
                                "taxid 5555 merged into 7226; taxid 7226 already has 1 reference(s) in the database; "
                                "only 10 bp, probably not a complete mitogenome; "
                                "RefSeq NC_ accession, probably already in the database")])
        self.assertEqual(err.count("Warning NC_9.1: "), 4)

    def test_taxid_without_references_gets_no_note(self):
        out, _ = self.check([("7240|A.1", "A" * 6000)], have={"7240": 0, "7226": 3})
        self.assertEqual(out[0][3], "-")

    def test_rejections_say_why(self):
        recs = [("7240|", "A" * 6000), ("x7240|A.1", "A" * 6000), ("424242|B.1", "A" * 6000),
                ("7240|C.1", ""), ("7240|D.1", "A" * 6000), ("7240|D.1", "A" * 6000), ("7240|E.1", "A" * 6000)]
        out, err = self.check(recs, skip={"E.1"})
        self.assertEqual([o[1] for o in out], ["D.1"])
        self.assertEqual(err.splitlines(), [
            "Rejected 7240|: header must be <taxid>|<id>.",
            "Rejected x7240|A.1: header must be <taxid>|<id>.",
            "Rejected B.1: taxid 424242 is not in the database taxonomy (newer than the stored taxdump? "
            "run ECMSD --update-db).",
            "Rejected C.1: empty sequence.",
            "Skipped D.1: already in the database or listed twice.",
            "Skipped E.1: already in the database or listed twice."])

    def test_an_id_rejected_for_its_taxid_is_not_counted_as_seen(self):
        out, _ = self.check([("424242|X.1", "A" * 6000), ("7240|X.1", "A" * 6000)])
        self.assertEqual([(o[0], o[1]) for o in out], [("7240", "X.1")])


class ReferenceFileTests(unittest.TestCase):

    def test_taxid_counts_adds_up_files_and_ignores_missing_ones(self):
        with tempfile.TemporaryDirectory() as d:
            a = write(os.path.join(d, "a.fna"), ">7240|A\nAC\n>7240|B\nAC\n>7226|C\nAC\n")
            b = write(os.path.join(d, "b.fna.gz"), ">7240|D\nAC\n>99|E\nAC\n")
            self.assertEqual(er.taxid_counts(a, None, b), {"7240": 3, "7226": 1, "99": 1})
            self.assertEqual(er.taxid_counts(None, None), {})

    def test_load_taxonomy_without_merged_file(self):
        with tempfile.TemporaryDirectory() as d:
            nodes = write(os.path.join(d, "nodes.dmp"), NODES)
            known, remap = er.load_taxonomy(nodes, None)
        self.assertEqual(known, {"1", "7214", "7240", "7226", "99"})
        self.assertEqual(remap, {})

    def test_read_fasta_header_of_one_or_two_characters(self):
        self.assertEqual(list(er.read_fasta([">", "AC", ">A", "GT"])), [("", "AC"), ("A", "GT")])

    def test_existing_ids_keep_everything_after_the_first_bar(self):
        with tempfile.TemporaryDirectory() as d:
            p = write(os.path.join(d, "x.fna"), ">7240|A|B\nAC\n")
            self.assertEqual(er.existing_ids(p), {"A|B"})

    def test_existing_ids(self):
        self.assertEqual(er.existing_ids(None), set())
        with tempfile.TemporaryDirectory() as d:
            p = write(os.path.join(d, "x.fna"), ">7240|A.1 desc\nAC\n>plain\nAC\n")
            self.assertEqual(er.existing_ids(p), {"A.1", "plain"})


class NcbiTests(unittest.TestCase):

    @staticmethod
    def reply(text):
        r = mock.MagicMock()
        r.__enter__.return_value.read.return_value = text.encode()
        return r

    def test_post_sends_form_data_and_returns_the_text(self):
        with mock.patch("urllib.request.urlopen", return_value=self.reply("hello")) as u:
            self.assertEqual(er.post("efetch.fcgi", id="A,B", retmode="text"), "hello")
        self.assertEqual(u.call_args.args[0], er.EUTILS + "efetch.fcgi")
        self.assertEqual(u.call_args.kwargs["timeout"], 120)
        self.assertEqual(sorted(u.call_args.kwargs["data"].decode().split("&")),
                         ["db=nuccore", "id=A%2CB", "retmode=text", "tool=ECMSD"])

    def test_post_retries_twice_then_succeeds(self):
        with mock.patch("urllib.request.urlopen", side_effect=[OSError("x"), OSError("y"), self.reply("ok")]) as u, \
                mock.patch("time.sleep") as sl:
            self.assertEqual(er.post("esummary.fcgi"), "ok")
        self.assertEqual(u.call_count, 3)
        self.assertEqual([c.args for c in sl.call_args_list], [(2,), (2,)])

    def test_post_gives_up_after_three_failures(self):
        with mock.patch("urllib.request.urlopen", side_effect=OSError("down")) as u, mock.patch("time.sleep"):
            with self.assertRaises(SystemExit) as cm:
                er.post("esummary.fcgi")
        self.assertEqual(u.call_count, 3)
        self.assertEqual(cm.exception.code, "Error: NCBI esummary.fcgi failed: down")

    def fake_post(self, calls):
        summary = {"result": {"uids": ["1", "2"],
                              "1": {"accessionversion": "AF1.1", "taxid": 7240},
                              "2": {"accessionversion": "AF2.2", "taxid": 7226}}}

        def post(tool, **kw):
            calls.append((tool, kw))
            if tool == "esummary.fcgi":
                return json.dumps(summary)
            return ">AF1.1 desc\nAC\nGT\n>AF2.2\nTT\n>OTHER.1\nGG\n"
        return post

    def test_fetch_accessions_pairs_taxids_with_sequences_and_warns_about_missing(self):
        calls = []
        with mock.patch.object(er, "post", self.fake_post(calls)), mock.patch("time.sleep"):
            out, err = stderr_of(er.fetch_accessions, ["AF1.1", "AF2.2", "GONE.1"])
        self.assertEqual(out, [("7240|AF1.1", "ACGT"), ("7226|AF2.2", "TT")])
        self.assertEqual(err, "Warning: GONE.1 not found at NCBI, skipped.\n")
        self.assertEqual(calls[0], ("esummary.fcgi", dict(retmode="json", id="AF1.1,AF2.2,GONE.1")))
        self.assertEqual(calls[1], ("efetch.fcgi", dict(rettype="fasta", retmode="text", id="AF1.1,AF2.2")))

    def test_fetch_accessions_works_in_batches_and_pauses_for_ncbi(self):
        calls = []
        with mock.patch.object(er, "BATCH", 2), mock.patch.object(er, "post", self.fake_post(calls)), \
                mock.patch("time.sleep") as sl:
            out, _ = stderr_of(er.fetch_accessions, ["AF1.1", "AF2.2", "AF1.9"])
        self.assertEqual([c[1]["id"] for c in calls if c[0] == "esummary.fcgi"], ["AF1.1,AF2.2", "AF1.9"])
        self.assertEqual(len(out), 4)  # the fake NCBI answers every batch with the same two records
        self.assertEqual([c.args for c in sl.call_args_list], [(0.4,)] * 4)

    def test_a_batch_is_200_accessions(self):
        calls = []
        with mock.patch.object(er, "post", self.fake_post(calls)), mock.patch("time.sleep"):
            stderr_of(er.fetch_accessions, [f"X{i}.1" for i in range(201)])
        ids = [c[1]["id"].count(",") + 1 for c in calls if c[0] == "esummary.fcgi"]
        self.assertEqual(ids, [200, 1])

    def test_a_version_difference_still_counts_as_found(self):
        with mock.patch.object(er, "post", self.fake_post([])), mock.patch("time.sleep"):
            _, err = stderr_of(lambda: list(er.fetch_accessions(["AF1.7"])))
        self.assertEqual(err, "")


class ExtendRefsMainTests(unittest.TestCase):

    def setUp(self):
        self.d = tempfile.TemporaryDirectory()
        j = lambda n: os.path.join(self.d.name, n)
        self.j = j
        write(j("nodes.dmp"), NODES)
        write(j("merged.dmp"), MERGED)
        self.base = ["--nodes", j("nodes.dmp"), "--merged", j("merged.dmp"),
                     "--output", j("out.fna"), "--log", j("log.tsv")]

    def tearDown(self):
        self.d.cleanup()

    def test_fasta_is_checked_wrapped_at_80_and_logged(self):
        seq = "ACGT" * 1500  # 6000 bp
        write(self.j("in.fna"), f">5555|AF1.1 x\n{seq}\n>424242|AF2.1\n{seq}\n>7240|S.1\nACGT\n")
        rc, err = stderr_of(er.main, ["--fasta", self.j("in.fna")] + self.base)
        self.assertEqual(rc, 0)
        self.assertTrue(err.endswith("2 of 3 records accepted.\n"))
        lines = open(self.j("out.fna")).read().splitlines()
        self.assertEqual(lines[0], ">7226|AF1.1")
        self.assertEqual({len(l) for l in lines[1:76]}, {80})
        self.assertEqual(lines[76], ">7240|S.1")
        self.assertEqual(open(self.j("log.tsv")).read().splitlines(),
                         ["AF1.1\t7226\t6000\ttaxid 5555 merged into 7226",
                          "S.1\t7240\t4\tonly 4 bp, probably not a complete mitogenome"])

    def test_existing_and_refs_files_skip_ids_and_note_taxids(self):
        seq = "A" * 6000
        write(self.j("in.fna"), f">7240|OLD.1\n{seq}\n>7240|NEW.1\n{seq}\n>7226|NEW2.1\n{seq}\n")
        write(self.j("extra.fna"), ">7226|OLD.1\nAC\n")
        write(self.j("refs.fna"), ">7240|R1\nAC\n>7240|R2\nAC\n")
        stderr_of(er.main, ["--fasta", self.j("in.fna"), "--existing", self.j("extra.fna"),
                            "--refs", self.j("refs.fna")] + self.base)
        self.assertEqual(open(self.j("log.tsv")).read().splitlines(),
                         ["NEW.1\t7240\t6000\ttaxid 7240 already has 2 reference(s) in the database",
                          "NEW2.1\t7226\t6000\ttaxid 7226 already has 1 reference(s) in the database"])

    def test_accession_list_skips_comments_blanks_and_repeats(self):
        write(self.j("acc.txt"), "AF1.1 extra\n# comment\n\nAF2.1\nAF1.1\n")
        got = []

        def fake(accs):
            got.append(accs)
            return [("7240|AF1.1", "A" * 6000)]
        with mock.patch.object(er, "fetch_accessions", fake):
            rc, err = stderr_of(er.main, ["--accessions", self.j("acc.txt")] + self.base)
        self.assertEqual(got, [["AF1.1", "AF2.1"]])
        self.assertTrue(err.endswith("1 of 1 records accepted.\n"))

    def test_nodes_output_and_log_are_required(self):
        full = ["--fasta", "x", "--nodes", "n", "--output", "o", "--log", "l"]
        for flag in ("--nodes", "--output", "--log"):
            args = list(full)
            i = args.index(flag)
            del args[i:i + 2]
            with contextlib.redirect_stderr(io.StringIO()), self.assertRaises(SystemExit):
                er.main(args)

    def test_a_source_is_required(self):
        with contextlib.redirect_stderr(io.StringIO()), self.assertRaises(SystemExit):
            er.main(self.base)


class CallReportTests(unittest.TestCase):

    def test_db_line_mentions_extensions_only_when_present(self):
        with tempfile.TemporaryDirectory() as d:
            p = write(os.path.join(d, "db_info.txt"),
                      "refseq_release\t238\nrefseq_downloaded\t2026-11-19\nbuilt\t2026-11-20\ntaxdump_downloaded\t2026-11-20\n"
                      "n_extra_references\t0\nextended\tnever\n")
            self.assertEqual(cs.db_line(p), "RefSeq release 238, downloaded 2026-11-19, built 2026-11-20, taxonomy 2026-11-20")
            write(p, "refseq_release\t238\nn_extra_references\t27\nextended\t2026-11-21\n")
            # extra_refs.fna.gz was deleted to undo the extensions: db_info.txt is stale
            self.assertNotIn("extra references", cs.db_line(p))
            write(os.path.join(d, "extra_refs.fna.gz"), "")
            self.assertIn("27 extra references (extended 2026-11-21)", cs.db_line(p))

    def test_report_warns_when_a_call_is_not_confident(self):
        rows = [["D. melanogaster", "confident", 0.6, 60, "1", "x", "-"],
                ["D. simulans", "poor_fit", 0.4, 40, "2", "y", "-"]]
        text = cs.report(rows, "some calls are not confident")
        self.assertIn("poor_fit", text)


if __name__ == "__main__":
    unittest.main()
