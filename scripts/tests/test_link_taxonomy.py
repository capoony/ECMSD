import contextlib
import io
import os
import pathlib
import sys
import tempfile
import types
import unittest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import LinkTaxonomy as lt


def _tmp_file(lines):
    fh = tempfile.NamedTemporaryFile(mode="w", suffix=".tsv", delete=False)
    fh.write("\n".join(lines) + "\n")
    fh.close()
    return fh.name


class LoadCoverageTests(unittest.TestCase):

    def test_filters_by_threshold_and_skips_header(self):
        path = _tmp_file([
            "reference\tref_length\tmean_coverage\tstd_coverage\tpct_covered",
            "taxA\t100\t5.0\t1.0\t80.0",
            "taxB\t100\t1.0\t0.5\t10.0",
            "taxC\t100\t9.0\t2.0\t50.0",
        ])
        try:
            passing = lt.load_coverage(path, 50)
            self.assertEqual(passing, {"taxA", "taxC"})
        finally:
            os.remove(path)

    def test_skips_malformed_lines(self):
        path = _tmp_file([
            "header",
            "taxA\t100\t5.0\t1.0\tnot-a-number",
            "taxB\t100",
            "taxC\t100\t9.0\t2.0\t99.0",
        ])
        try:
            passing = lt.load_coverage(path, 50)
            self.assertEqual(passing, {"taxC"})
        finally:
            os.remove(path)


class EvidenceModeTests(unittest.TestCase):
    """load_evidence and compatible_hits."""

    def test_load_evidence_returns_only_credible_references_with_their_read_counts(self):
        path = _tmp_file(["reference\ttaxon_name\tdiscriminatory_reads\tcredible\treason",
                          "101\tA\t40\tyes\tpass", "102\tB\t3\tno\tfew_discriminatory_reads",
                          "201\tC\t25\tyes\tpass"])
        try:
            self.assertEqual(lt.load_evidence(path), {"101": 40, "201": 25})
        finally:
            os.remove(path)

    def test_load_evidence_rejects_other_tables(self):
        path = _tmp_file(["reference\tref_length\tmean_coverage", "101\t100\t2"])
        try:
            with self.assertRaises(SystemExit):
                lt.load_evidence(path)
        finally:
            os.remove(path)

    def test_compatible_hits_streams_one_read_at_a_time(self):
        line = lambda r, ref, mq: "\t".join([r, "50", "0", "50", "+", ref, "1000", "0", "50", "50", "50", str(mq)])
        path = _tmp_file([line("a", "101", 0), line("a", "102", 3), line("a", "101", 0),
                          line("b", "201", 0), "log line"])
        try:
            hits = lt.compatible_hits(path)
            self.assertFalse(isinstance(hits, (dict, list)))  # streamed: memory does not grow with the reads
            self.assertEqual(list(hits), [("a", ("50", "0"), ["101", "102"]), ("b", ("50", "0"), ["201"])])
        finally:
            os.remove(path)

    def test_shared_read_is_split_in_proportion_of_discriminatory_reads(self):
        credible = {"101": 30, "102": 10, "103": 0}
        self.assertEqual(lt.split_weights(["101"], credible), {"101": 1.0})
        self.assertEqual(lt.split_weights(["101", "102"], credible), {"101": 0.75, "102": 0.25})
        self.assertEqual(lt.split_weights(["103", "103b"], {"103": 0, "103b": 0}),
                         {"103": 0.5, "103b": 0.5})

    def test_there_is_no_lowest_common_ancestor_assignment(self):
        self.assertFalse(hasattr(lt, "lowest_common_ancestor"))


class TaxonTraceTests(unittest.TestCase):

    def setUp(self):
        lt.taxon_trace.cache_clear()
        lt.parents.clear()
        lt.rank_dict.clear()
        lt.names.clear()
        # root -> kingdom -> species, mimicking NCBI nodes.dmp/names.dmp shape
        lt.parents.update({"1": "1", "10": "1", "100": "10"})
        lt.rank_dict.update({"1": "domain", "10": "kingdom", "100": "species"})
        lt.names.update({"1": "root", "10": "Animalia", "100": "Homo sapiens"})

    def test_walks_path_from_node_to_root(self):
        node_path, name_path = lt.taxon_trace("100")
        self.assertEqual(node_path, "domain|kingdom|species")
        self.assertEqual(name_path, "root|Animalia|Homo sapiens")

    def test_exits_when_node_has_no_parent_and_is_not_root(self):
        # "999" is missing from the parents dict entirely (broken/truncated
        # nodes.dmp), so the walk to root can't continue
        lt.rank_dict["999"] = "species"
        with self.assertRaises(SystemExit):
            lt.taxon_trace("999")


class LoadTaxonomyTests(unittest.TestCase):
    """Covers load_taxonomy()'s parsing of nodes.dmp/names.dmp into the module-level
    parents/rank_dict/names dicts."""

    def setUp(self):
        lt.parents.clear()
        lt.rank_dict.clear()
        lt.names.clear()

    def test_parses_nodes_and_names_dmp(self):
        nodes_path = _tmp_file([
            "1\t|\t1\t|\troot\t|",
            "10\t|\t1\t|\tkingdom\t|",
            "100\t|\t10\t|\tspecies\t|",
        ])
        names_path = _tmp_file([
            "1\t|\troot\t|\t\t|\tscientific name\t|",
            "10\t|\tAnimalia\t|\t\t|\tscientific name\t|",
            "10\t|\tMetazoa\t|\t\t|\tsynonym\t|",
            "100\t|\tHomo sapiens\t|\t\t|\tscientific name\t|",
        ])
        try:
            lt.load_taxonomy(nodes_path, names_path)

            self.assertEqual(lt.parents, {"1": "1", "10": "1", "100": "10"})
            self.assertEqual(
                lt.rank_dict, {"1": "root", "10": "kingdom", "100": "species"})
            # the "synonym" line for taxid 10 must not override its
            # scientific name
            self.assertEqual(
                lt.names, {"1": "root", "10": "Animalia", "100": "Homo sapiens"})
        finally:
            os.remove(nodes_path)
            os.remove(names_path)


class FallbackLabelTests(unittest.TestCase):
    # name_path is ordered per lt.RANKS: domain..subspecies
    FULL = ["Eukaryota", "Animalia", "Chordata", "Mammalia", "Primates",
            "Hominidae", "Homo", "Homo sapiens", "NA"]

    def test_returns_requested_rank_when_populated(self):
        self.assertEqual(lt.fallback_label(self.FULL, "genus"), "Homo")

    def test_walks_up_to_next_populated_rank_when_na(self):
        # species unresolved (only genus known) -> falls back to genus, not "Unknown"
        path = ["Eukaryota", "Animalia", "Chordata", "Mammalia", "Primates",
                "Hominidae", "Homo", "NA", "NA"]
        self.assertEqual(lt.fallback_label(path, "species"), "Homo")

    def test_all_na_up_to_root_returns_unknown(self):
        path = ["NA"] * 9
        self.assertEqual(lt.fallback_label(path, "species"), "Unknown")

    def test_unknown_rank_exits(self):
        with self.assertRaises(SystemExit):
            lt.run(types.SimpleNamespace(TaxonomicHierarchy="bogus"))

    def test_walks_up_to_the_root_label(self):
        path = ["Eukaryota"] + ["NA"] * 8
        self.assertEqual(lt.fallback_label(path, "species"), "Eukaryota")


class ParsingEdgeTests(unittest.TestCase):

    def test_coverage_line_needs_five_columns_and_extra_columns_are_fine(self):
        path = _tmp_file(["h", "a\t1\t2\t3", "b\t1\t2\t3\t90\textra", "c\t1\t2\t3\t90"])
        try:
            self.assertEqual(lt.load_coverage(path, 50), {"b", "c"})
        finally:
            os.remove(path)

    def test_evidence_skips_short_lines_and_requires_exactly_yes(self):
        path = _tmp_file(["reference\tcredible\tdiscriminatory_reads",
                          "101\tyes", "102\tyes\t7", "103\tzzz\t8", "104\tno\t9"])
        try:
            self.assertEqual(lt.load_evidence(path), {"102": 7})
        finally:
            os.remove(path)

    def test_trace_stops_at_root_even_if_root_has_parents_entry(self):
        lt.taxon_trace.cache_clear()
        lt.parents.clear(); lt.rank_dict.clear(); lt.names.clear()
        lt.parents.update({"1": "0", "0": "1", "5": "1"})
        lt.rank_dict.update({"1": "domain", "0": "x", "5": "species"})
        self.assertEqual(lt.taxon_trace("5")[0], "domain|species")


class RunTests(unittest.TestCase):
    NODES = ["1\t|\t1\t|\tdomain\t|", "10\t|\t1\t|\tkingdom\t|",
             "20\t|\t10\t|\tspecies\t|", "21\t|\t10\t|\tspecies\t|",
             "22\t|\t21\t|\tsubspecies\t|", "99\t|\t10\t|\tspecies\t|"]
    NAMES = ["1\t|\troot\t|\t\t|\tscientific name\t|", "10\t|\tKing dom\t|\t\t|\tscientific name\t|",
             "20\t|\tAlpha one\t|\t\t|\tscientific name\t|", "21\t|\tBeta two\t|\t\t|\tscientific name\t|",
             "22\t|\tBeta sub\t|\t\t|\tscientific name\t|", "99\t|\tGamma\t|\t\t|\tscientific name\t|"]

    @staticmethod
    def paf(name, length, ref, mapq):
        return "\t".join([name, str(length), "0", "50", "+", ref, "1000", "0", "50", "50", "50", str(mapq)])

    def go(self, reads, evidence, cov, group=False):
        lt.taxon_trace.cache_clear()
        for dct in (lt.parents, lt.rank_dict, lt.names):
            dct.clear()
        files = {k: _tmp_file(v) for k, v in dict(nodes=self.NODES, names=self.NAMES, paf=reads,
                                                   cov=cov, ev=evidence).items()}
        out = tempfile.mkdtemp() + "/o"
        args = types.SimpleNamespace(Nodes=files["nodes"], Names=files["names"], PAF=files["paf"],
                                     Coverage=files["cov"], Evidence=files["ev"], output=out,
                                     CovThreshold=50, TaxonomicHierarchy="species", GroupByTaxid=group)
        buf = io.StringIO()
        try:
            with contextlib.redirect_stdout(buf):
                lt.run(args)
            read = lambda x: pathlib.Path(out + x).read_text()
            return buf.getvalue(), read(".txt"), read(".ref_summary.txt")
        finally:
            for f in files.values():
                os.remove(f)

    COV = ["reference\tref_length\tmean_coverage\tstd_coverage\tpct_covered"] + \
          [f"{r}\t100\t1\t1\t100" for r in ("10", "20", "22", "20|accA", "20|accB")]
    EV = ["reference\tdiscriminatory_reads\tcredible", "10\t5\tyes", "20\t30\tyes", "22\t10\tyes"]

    def test_run_writes_weights_summary_and_counts(self):
        reads = [self.paf("r1", 111, "20", 11), self.paf("r2", 222, "20", 5), self.paf("r2", 999, "22", 7),
                 self.paf("r3", 333, "22", 33), self.paf("r5", 555, "22", 44), self.paf("r6", 666, "10", 6),
                 self.paf("r4", 444, "99", 9)]
        stdout, table, summary = self.go(reads, self.EV, self.COV)
        row = lambda *f: "\t".join(f) + "\n"
        self.assertEqual(table, "SeqID\tTaxID\tLength\tMappingQuality\t" + "\t".join(lt.RANKS) + "\tWeight\n"
                         + row("r1", "20", "111", "11", "root", "King_dom", "NA", "NA", "NA", "NA", "NA", "Alpha_one", "NA", "1")
                         + row("r2", "20", "222", "5", "root", "King_dom", "NA", "NA", "NA", "NA", "NA", "Alpha_one", "NA", "0.75")
                         + row("r2", "22", "222", "5", "root", "King_dom", "NA", "NA", "NA", "NA", "NA", "Beta_two", "Beta_sub", "0.25")
                         + row("r3", "22", "333", "33", "root", "King_dom", "NA", "NA", "NA", "NA", "NA", "Beta_two", "Beta_sub", "1")
                         + row("r5", "22", "555", "44", "root", "King_dom", "NA", "NA", "NA", "NA", "NA", "Beta_two", "Beta_sub", "1")
                         + row("r6", "10", "666", "6", "root", "King_dom", "NA", "NA", "NA", "NA", "NA", "NA", "NA", "1"))
        self.assertEqual(summary, "ref_name\ttaxid\ttaxon_name\tspecies_name\tsubspecies_name\tread_count\n"
                         + row("22", "22", "Beta_two", "Beta_two", "Beta_sub", "3")
                         + row("20", "20", "Alpha_one", "Alpha_one", "NA", "2")
                         + row("10", "10", "King_dom", "Unknown_sp", "NA", "1"))
        self.assertIn("Reads assigned: 5, of which 1 are compatible with several credible references", stdout)
        self.assertIn("reads without a credible reference: 1\n", stdout)
        self.assertIn("passing the coverage threshold as well: 3\n", stdout)

    def test_run_counts_unassigned_and_shared_exactly(self):
        reads = [self.paf("a", 10, "99", 1), self.paf("b", 10, "98", 1), self.paf("c", 10, "20", 1),
                 self.paf("c", 10, "22", 1), self.paf("d", 10, "20", 1), self.paf("d", 10, "22", 1)]
        stdout, _, _ = self.go(reads, self.EV, self.COV)
        self.assertIn("Reads assigned: 2, of which 2 are", stdout)
        self.assertIn("reads without a credible reference: 2\n", stdout)

    def test_group_by_taxid_names_the_unit_by_its_best_reference(self):
        reads = [self.paf(f"g{i}", 10, ref, 1) for i, ref in
                 enumerate(["20|accA", "20|accA", "20|accB", "20|accB"])]
        stdout, table, summary = self.go(reads, self.EV, self.COV, group=True)
        self.assertEqual(summary.splitlines()[1].split("\t"),
                         ["20|accB", "20", "Alpha_one", "Alpha_one", "NA", "4"])
        self.assertEqual(table.count("\n"), 5)


if __name__ == "__main__":
    unittest.main()
