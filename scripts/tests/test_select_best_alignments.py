import contextlib
import io
import os
import sys
import tempfile
import unittest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import select_best_alignments as sba


def aln(read, ref, start, end, mapq=0, tp="P", AS=None, NM=None, ref_len=1000):
    f = [read, 50, 0, 50, "+", ref, ref_len, start, end, 50, end - start, mapq]
    if tp is not None:
        f.append(f"tp:A:{tp}")
    if NM is not None:
        f.append(f"NM:i:{NM}")
    if AS is not None:
        f.append(f"AS:i:{AS}")
    return "\t".join(map(str, f)) + "\n"


def run(lines, table=False, **opts):
    d = tempfile.mkdtemp()
    src, dst, tbl = (os.path.join(d, n) for n in ("in.paf", "out.paf", "t.tsv"))
    with open(src, "w") as fh:
        fh.writelines(lines)
    stats = sba.select_best(src, dst, tbl if table else None, **opts)
    with open(dst) as fh:
        out = [l.rstrip("\n").split("\t") for l in fh]
    if table:
        with open(tbl) as fh:
            return out, stats, [l.rstrip("\n").split("\t") for l in fh]
    return out, stats


class SelectBestTests(unittest.TestCase):

    def test_highest_AS_wins_even_if_secondary_and_mapq_zero(self):
        out, st = run([aln("r", "A", 0, 50, 0, "P", AS=80, NM=2),
                       aln("r", "B", 0, 50, 0, "S", AS=100, NM=0)])
        self.assertEqual([o[5] for o in out], ["B"])
        self.assertEqual(st["best_secondary"], 1)

    def test_mapq_is_not_used_for_ranking(self):
        out, _ = run([aln("r", "A", 0, 50, 60, "P", AS=70), aln("r", "B", 0, 50, 0, "S", AS=90)])
        self.assertEqual(out[0][5], "B")

    def test_AS_tie_on_one_reference_keeps_primary_then_lower_NM(self):
        out, st = run([aln("r", "A", 100, 150, 0, "S", AS=90, NM=0), aln("r", "A", 0, 50, 0, "P", AS=90, NM=1),
                       aln("r", "B", 0, 50, 0, "S", AS=90, NM=1)])
        self.assertEqual([(o[5], o[7]) for o in out], [("A", "0"), ("B", "0")])
        self.assertEqual(st["reads_AS_tie"], 1)
        out, _ = run([aln("r", "A", 100, 150, 0, "S", AS=90, NM=3), aln("r", "A", 0, 50, 0, "S", AS=90, NM=1)])
        self.assertEqual([o[7] for o in out], ["0"])

    def test_full_tie_on_one_reference_keeps_first_reported(self):
        out, _ = run([aln("r", "A", 100, 150, AS=90, NM=1), aln("r", "A", 0, 50, 0, "P", AS=90, NM=1)])
        self.assertEqual([o[7] for o in out], ["100"])

    def test_one_row_per_read_and_mates_are_separate_reads(self):
        out, st = run([aln("p/1", "A", 0, 50, AS=100), aln("p/1", "B", 0, 50, tp="S", AS=50),
                       aln("p/2", "A", 60, 110, AS=100)])
        self.assertEqual([o[0] for o in out], ["p/1", "p/2"])
        self.assertEqual(st["reads"], 2)

    def test_missing_AS_ranks_below_present_AS(self):
        out, st = run([aln("r", "A", 0, 50, 60, "P"), aln("r", "B", 0, 50, 0, "S", AS=10)])
        self.assertEqual(out[0][5], "B")
        self.assertEqual(st["missing_AS"], 1)

    def test_read_without_any_AS_falls_back_to_primary(self):
        out, st = run([aln("r", "B", 0, 50, tp="S"), aln("r", "A", 0, 50, tp="P"),
                       aln("q", "C", 0, 50, AS=40)])
        self.assertEqual(out[0][5], "A")
        self.assertEqual(st["reads_no_AS"], 1)

    def test_missing_tp_and_NM_are_counted(self):
        _, st = run([aln("r", "A", 0, 50, tp=None, AS=40)])
        self.assertEqual((st["missing_tp"], st["missing_NM"], st["missing_AS"]), (1, 1, 0))

    def test_main_fails_when_no_AS_anywhere(self):
        d = tempfile.mkdtemp()
        src = os.path.join(d, "in.paf")
        with open(src, "w") as fh:
            fh.write(aln("r", "A", 0, 50))
        with self.assertRaises(SystemExit):
            sba.main([src, os.path.join(d, "out.paf")])

    def test_log_lines_and_blank_lines_skipped_and_all_tags_kept(self):
        out, st = run(["minimap2 log line\n", "\n", aln("r", "A", 0, 50, AS=40, NM=1)])
        self.assertEqual(st["lines"], 1)
        self.assertIn("AS:i:40", out[0])

    def test_table_lists_all_alignments_with_delta(self):
        out, _, tbl = run([aln("r", "A", 0, 50, 0, "P", AS=80, NM=2), aln("r", "B", 5, 55, 0, "S", AS=100, NM=0)],
                          table=True)
        self.assertEqual(len(tbl), 3)
        hdr = tbl[0]
        rows = {r[hdr.index("ref")]: r for r in tbl[1:]}
        self.assertEqual(rows["B"][hdr.index("best")], "1")
        self.assertEqual(rows["A"][hdr.index("AS_delta")], "20")
        self.assertEqual(rows["A"][hdr.index("n_alignments")], "2")

    # ---- flush: margins, counters, table cells; rank_key ----

    def test_rank_key_orders_AS_then_primary_then_NM(self):
        rk = sba.rank_key
        self.assertEqual(rk("P", 80, 2), (0, -80, 0, 2))
        self.assertEqual(rk(None, None, None), (1, 0, 1, sba.INF))
        self.assertLess(rk("S", 90, 5), rk("P", 80, 0))   # higher AS beats everything below it
        self.assertLess(rk("P", 80, 5), rk("S", 80, 0))   # then primary
        self.assertLess(rk("S", 80, 1), rk("S", 80, 2))   # then fewer mismatches
        self.assertLess(rk("S", 80, 9), rk("S", 80, None))
        self.assertLess(rk("S", 1, None), rk(None, None, None))  # any AS beats none

    def test_margin_to_other_taxid_is_dt_when_it_differs_from_dm(self):
        out, _ = run([aln("r", "1|a", 0, 50, AS=100), aln("r", "1|b", 0, 50, tp="S", AS=95),
                      aln("r", "2|c", 0, 50, tp="S", AS=30)])
        self.assertEqual(out[0][12:], ["tp:A:P", "AS:i:100", "nc:i:1", "dm:i:5", "dt:i:70", "na:i:3"])

    def test_dt_is_minus_one_when_every_lower_hit_is_the_same_taxid(self):
        out, _ = run([aln("r", "1|a", 0, 50, AS=100), aln("r", "1|b", 0, 50, tp="S", AS=90)])
        self.assertEqual(out[0][14:], ["nc:i:1", "dm:i:10", "dt:i:-1", "na:i:2"])

    def test_no_dt_when_lower_hit_is_another_taxid_or_there_is_none(self):
        out, _ = run([aln("r", "1|a", 0, 50, AS=100), aln("r", "2|b", 0, 50, tp="S", AS=40)])
        self.assertEqual(out[0][14:], ["nc:i:1", "dm:i:60", "na:i:2"])
        out, _ = run([aln("r", "1|a", 0, 50, AS=100)])
        self.assertEqual(out[0][14:], ["nc:i:1", "na:i:1"])

    def test_alignments_tied_with_the_top_are_not_lower_competitors(self):
        # A and B tie at 100 (same taxid); C is 20 lower and a different taxid
        out, _ = run([aln("r", "1|a", 0, 50, AS=100), aln("r", "1|b", 0, 50, tp="S", AS=100),
                      aln("r", "2|c", 0, 50, tp="S", AS=80)])
        self.assertEqual(out[0][14:], ["nc:i:2", "dm:i:20", "na:i:3"])

    def test_multi_and_tie_counters(self):
        _, st = run([aln("r", "A", 0, 50, AS=100)])
        self.assertEqual((st["reads_multi"], st["reads_AS_tie"]), (0, 0))
        _, st = run([aln("r", "A", 0, 50, AS=100), aln("r", "B", 0, 50, tp="S", AS=90)])
        self.assertEqual((st["reads_multi"], st["reads_AS_tie"]), (1, 0))

    def test_table_cells_for_present_and_missing_tags(self):
        _, _, tbl = run([aln("r", "A", 0, 50, tp=None, AS=90), aln("r", "B", 0, 50, tp="S", AS=70)], table=True)
        hdr = tbl[0]
        a, b = tbl[1], tbl[2]
        self.assertEqual([a[hdr.index(c)] for c in ("tp", "AS", "NM", "AS_delta")], ["NA", "90", "NA", "0"])
        b = dict(zip(hdr, b))
        self.assertEqual((b["tp"], b["AS"], b["NM"], b["AS_delta"]), ("S", "70", "NA", "20"))
        _, _, tbl = run([aln("r", "A", 0, 50, AS=90, NM=3)], table=True)
        self.assertEqual([tbl[1][hdr.index(c)] for c in ("tp", "AS", "NM")], ["P", "90", "3"])

    def test_table_delta_is_NA_only_for_the_alignment_without_AS(self):
        _, _, tbl = run([aln("r", "A", 0, 50, AS=100), aln("r", "B", 0, 50, tp="S")], table=True)
        hdr = tbl[0]
        self.assertEqual([r[hdr.index("AS_delta")] for r in tbl[1:]], ["0", "NA"])
        self.assertEqual(tbl[2][hdr.index("AS")], "NA")

    def test_table_delta_is_a_difference_not_a_remainder(self):
        out, _, tbl = run([aln("r", "A", 0, 50, AS=100), aln("r", "B", 0, 50, tp="S", AS=30)], table=True)
        self.assertEqual(tbl[2][tbl[0].index("AS_delta")], "70")
        self.assertIn("dm:i:70", out[0])

    def test_table_row_has_every_paf_field_in_its_column(self):
        line = "\t".join(["rd", "101", "3", "97", "-", "B", "5000", "11", "107", "83", "96", "13",
                          "tp:A:P", "NM:i:4", "AS:i:70"]) + "\n"
        _, _, tbl = run([line], table=True)
        self.assertEqual(dict(zip(tbl[0], tbl[1])), {
            "read": "rd", "ref": "B", "ref_len": "5000", "ref_start": "11", "ref_end": "107", "query_len": "101",
            "query_start": "3", "query_end": "97", "strand": "-", "aligned_len": "96", "mapq": "13",
            "tp": "P", "AS": "70", "NM": "4", "best": "1", "AS_delta": "0", "n_alignments": "1"})

    def test_without_AS_the_primary_wins_whatever_the_name_NM_or_mapq(self):
        # S comes first and has the smaller name, fewer mismatches and lower mapq: only tp decides
        out, st = run([aln("r", "A", 0, 50, 0, "S", NM=0), aln("r", "B", 0, 50, 30, "P", NM=5)])
        self.assertEqual([o[5] for o in out], ["B"])
        self.assertEqual(st["best_secondary"], 0)

    def test_best_among_tied_alignments_is_the_primary_whatever_the_name_NM_or_mapq(self):
        out, st = run([aln("r", "A", 0, 50, 0, "S", AS=90, NM=0), aln("r", "B", 0, 50, 30, "P", AS=90, NM=5)])
        self.assertEqual(len(out), 2)
        self.assertEqual(st["best_secondary"], 0)

    def test_large_scores_give_the_same_margins_and_ties(self):
        # AS above 256 are not cached ints: a tie or equal margins must be compared by value
        out, st = run([aln("r", "1|a", 0, 50, AS=2000), aln("r", "2|b", 0, 50, tp="S", AS=2000),
                       aln("r", "3|c", 0, 50, tp="S", AS=1000)])
        self.assertEqual(len(out), 2)
        self.assertEqual(out[0][14:], ["nc:i:2", "dm:i:1000", "na:i:3"])

    # ---- main: summary and warnings ----

    @staticmethod
    def main_run(lines, *args, out="out.paf"):
        d = tempfile.mkdtemp()
        src = os.path.join(d, "in.paf")
        with open(src, "w") as fh:
            fh.writelines(lines)
        class Keep(io.StringIO):
            close = lambda self: None  # the "-" output closes sys.stdout
        o, e = Keep(), io.StringIO()
        with contextlib.redirect_stdout(o), contextlib.redirect_stderr(e):
            try:
                rc = sba.main([src, out if out == "-" else os.path.join(d, out), *args])
            except SystemExit as x:
                rc = x.code
        return rc, o.getvalue(), e.getvalue()

    def test_clean_run_prints_only_the_summary(self):
        rc, so, se = self.main_run([aln("r", "A", 0, 50, AS=100, NM=0), aln("r", "B", 0, 50, tp="S", AS=90, NM=1)])
        self.assertEqual((rc, se), (0, ""))
        self.assertEqual(so, "Alignments: 2 for 1 reads; 1 reads with several alignments (0 tied on AS between "
                             "references); 0 reads whose best-AS alignment is a secondary one. "
                             "Written: 1 alignments of 1 reads\n")

    def test_summary_goes_to_stderr_when_the_paf_goes_to_stdout(self):
        rc, so, se = self.main_run([aln("r", "A", 0, 50, AS=100, NM=0)], out="-")
        self.assertTrue(se.startswith("Alignments: 1 for 1 reads"))
        self.assertTrue(so.startswith("r\t50\t"))

    def test_low_mapq_drops_are_reported_in_the_summary(self):
        _, so, _ = self.main_run([aln("r", "A", 0, 50, 0, AS=100, NM=0)], "--min-mapq", "5")
        self.assertTrue(so.endswith("Written: 0 alignments of 0 reads; dropped 1 reads with low MAPQ\n"))

    def test_malformed_lines_are_warned_about(self):
        f = aln("r", "A", 0, 50, AS=100, NM=0).split("\t")
        f[7] = "x"
        bad = "\t".join(f)
        _, _, se = self.main_run([bad, aln("q", "A", 0, 50, AS=100, NM=0)])
        self.assertEqual(se, "WARNING: 1 malformed PAF lines skipped\n")

    def test_missing_tags_are_warned_about_in_order_with_counts(self):
        lines = [aln("a", "A", 0, 50, tp=None, AS=100), aln("b", "A", 0, 50, AS=100, NM=0), aln("c", "A", 0, 50, AS=90)]
        _, _, se = self.main_run(lines)
        self.assertEqual(se, "WARNING: 2 of 3 alignments lack the NM tag\n"
                             "WARNING: 1 of 3 alignments lack the tp tag\n")

    def test_reads_without_any_AS_are_warned_about(self):
        _, _, se = self.main_run([aln("a", "A", 0, 50, AS=100, NM=0), aln("b", "A", 0, 50, NM=0)])
        self.assertEqual(se, "WARNING: 1 of 2 alignments lack the AS tag\n"
                             "WARNING: 1 reads have no AS on any alignment; "
                             "their primary (or first) alignment was used\n")

    def test_no_AS_anywhere_exits_with_a_message_but_empty_input_is_fine(self):
        rc, _, _ = self.main_run([aln("a", "A", 0, 50, NM=0)])
        self.assertIn("no alignment has an AS tag", rc)
        self.assertEqual(self.main_run([])[0], 0)

    # ---- parse_tags ----

    def test_parse_tags_reads_each_tag_wherever_it_sits(self):
        pt = sba.parse_tags
        self.assertEqual(pt("tp:A:P\tNM:i:4\tAS:i:70"), ("P", 70, 4))
        self.assertEqual(pt("AS:i:123\tNM:i:12\ttp:A:S"), ("S", 123, 12))
        self.assertEqual(pt("AS:i:7\ttp:A:P"), ("P", 7, None))
        self.assertEqual(pt("NM:i:0"), (None, None, 0))   # a single tag, first and last
        self.assertEqual(pt("AS:i:-5"), (None, -5, None))
        self.assertEqual(pt("tp:A:P"), ("P", None, None))
        self.assertEqual(pt(""), (None, None, None))

    def test_parse_tags_ignores_tags_that_only_end_in_the_same_letters(self):
        # "dAS:i:" / "xNM:i:" / "ntp:A:" are other tags, not AS, NM, tp
        self.assertEqual(sba.parse_tags("dAS:i:9\txNM:i:8\tntp:A:S\tAS:i:7"), (None, 7, None))
        self.assertEqual(sba.parse_tags("dAS:i:9\txNM:i:8\tntp:A:S"), (None, None, None))

    def test_parse_tags_takes_the_whole_number_before_the_next_tab(self):
        self.assertEqual(sba.parse_tags("AS:i:1000\tNM:i:25\tde:f:0.1"), (None, 1000, 25))
        self.assertEqual(sba.parse_tags("AS:i:1000"), (None, 1000, None))

    # ---- compatible alignments (default mode) ----

    def test_all_tied_alignments_are_kept_with_nc_tag(self):
        out, st = run([aln("r", "A", 0, 50, AS=100), aln("r", "B", 0, 50, tp="S", AS=100),
                       aln("r", "C", 0, 50, tp="S", AS=90)])
        self.assertEqual([o[5] for o in out], ["A", "B"])
        for o in out:
            self.assertIn("nc:i:2", o)
            self.assertIn("dm:i:10", o)
        self.assertEqual((st["reads_out"], st["lines_out"], st["reads_AS_tie"]), (1, 2, 1))

    def test_unique_best_has_nc_1_and_margin_to_runner_up(self):
        out, _ = run([aln("r", "A", 0, 50, AS=100), aln("r", "B", 0, 50, tp="S", AS=94),
                      aln("r", "C", 0, 50, tp="S", AS=70)])
        self.assertEqual(len(out), 1)
        self.assertIn("nc:i:1", out[0])
        self.assertIn("dm:i:6", out[0])

    def test_no_margin_tag_without_a_lower_competitor(self):
        out, _ = run([aln("r", "A", 0, 50, AS=100)])
        self.assertIn("nc:i:1", out[0])
        self.assertFalse(any(t.startswith("dm:i:") for t in out[0]))

    def test_same_reference_twice_counts_once_for_nc(self):
        # two alignments of one read to the same reference (e.g. repeat) are one compatible reference
        out, _ = run([aln("r", "A", 0, 50, AS=100), aln("r", "A", 200, 250, tp="S", AS=100),
                      aln("r", "B", 0, 50, tp="S", AS=80)])
        self.assertEqual([o[5] for o in out], ["A"])
        self.assertIn("nc:i:1", out[0])

    def test_original_fields_unchanged_and_tags_appended(self):
        line = aln("r", "A", 0, 50, 7, "P", AS=100, NM=1)
        out, _ = run([line])
        self.assertEqual(out[0][:len(line.rstrip("\n").split("\t"))], line.rstrip("\n").split("\t"))

    # ---- MAPQ filter ----

    def test_min_mapq_applies_to_best_mapq_among_compatible(self):
        out, st = run([aln("r", "A", 0, 50, 0, AS=100), aln("r", "B", 0, 50, 3, "S", AS=100)], min_mapq=5)
        self.assertEqual(out, [])
        self.assertEqual(st["reads_low_mapq"], 1)
        out, _ = run([aln("r", "A", 0, 50, 0, AS=100), aln("r", "B", 0, 50, 9, "S", AS=100)], min_mapq=5)
        self.assertEqual(len(out), 2)

    def test_dropped_reads_are_flagged_zero_in_table(self):
        _, _, tbl = run([aln("r", "A", 0, 20, 0, AS=40)], table=True, min_mapq=5)
        hdr = tbl[0]
        self.assertEqual(tbl[1][hdr.index("best")], "0")


if __name__ == "__main__":
    unittest.main()
