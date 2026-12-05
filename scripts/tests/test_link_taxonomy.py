import os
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
    """load_evidence and load_compatible_hits."""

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

    def test_load_compatible_hits_groups_references_per_read(self):
        line = lambda r, ref, mq: "\t".join([r, "50", "0", "50", "+", ref, "1000", "0", "50", "50", "50", str(mq)])
        path = _tmp_file([line("a", "101", 0), line("a", "102", 3), line("a", "101", 0),
                          line("b", "201", 0), "log line"])
        try:
            reads = lt.load_compatible_hits(path, min_mapq=0)
            self.assertEqual(reads["a"], (("50", "0"), ["101", "102"]))
            self.assertEqual(reads["b"][1], ["201"])
            # MAPQ filter is on the best MAPQ among a read's compatible alignments
            self.assertEqual(set(lt.load_compatible_hits(path, min_mapq=2)), {"a"})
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


if __name__ == "__main__":
    unittest.main()
