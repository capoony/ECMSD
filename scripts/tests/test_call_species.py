import os
import sys
import unittest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import call_species as cs

CALLS = {"1": ("Drosophila mauritiana", "poor_fit", "G1", "x"),
         "2": ("Drosophila simulans", "poor_fit", "G1", "y"),
         "3": ("Drosophila melanogaster", "confident", "-", "-")}


class CallSpeciesTests(unittest.TestCase):

    def test_group_is_one_row_and_proportions_sum_to_one(self):
        rows, verdict = cs.make_calls(CALLS, {"1": 30, "2": 20, "3": 50},
                                      {"1": "Drosophila", "2": "Drosophila", "3": "Drosophila"})
        self.assertEqual(len(rows), 2)
        self.assertAlmostEqual(sum(r[2] for r in rows), 1.0)
        grp = next(r for r in rows if r[4] == "1,2")
        self.assertEqual(grp[1], "poor_fit")
        self.assertTrue(grp[0].startswith("Drosophila group (G1): D. mauritiana / D. simulans"))
        self.assertEqual(verdict, "some calls are not confident")

    def test_all_poor_fit_in_one_genus_falls_back_to_genus(self):
        _, verdict = cs.make_calls(CALLS, {"1": 30, "2": 20}, {"1": "Drosophila", "2": "Drosophila"})
        self.assertIn("unsampled Drosophila species", verdict)

    def test_mixed_group_is_ambiguous(self):
        calls = dict(CALLS, **{"3": ("Drosophila melanogaster", "confident", "G1", "-")})
        rows, _ = cs.make_calls(calls, {"1": 30, "3": 50}, {"1": "Drosophila", "3": "Drosophila"})
        self.assertEqual(rows[0][1], "ambiguous")

    def test_group_row_fields_and_row_order(self):
        # weights decide the member order inside the group and the order of the rows
        rows, _ = cs.make_calls(CALLS, {"1": 20, "2": 30, "3": 40},
                                {"1": "Drosophila", "2": "Drosophila", "3": "Drosophila"})
        grp, single = rows
        self.assertEqual(grp[:2], ["Drosophila group (G1): D. simulans / D. mauritiana", "poor_fit"])
        self.assertAlmostEqual(grp[2], 50 / 90)
        self.assertEqual(grp[3:], [50, "2,1", "Drosophila simulans|Drosophila mauritiana",
                                   "D. simulans: poor_fit y; D. mauritiana: poor_fit x"])
        self.assertEqual(single, ["Drosophila melanogaster", "confident", 40 / 90, 40, "3",
                                  "Drosophila melanogaster", "-"])

    def test_ungrouped_references_stay_separate(self):
        calls = {r: (f"Genus sp{r}", "confident", "-", "-") for r in "abc"}
        rows, verdict = cs.make_calls(calls, {"a": 20, "b": 50, "c": 30}, {r: "Genus" for r in "abc"})
        self.assertEqual([r[4] for r in rows], ["b", "c", "a"])
        self.assertEqual(verdict, "all calls confident")

    def test_group_across_genera_has_no_genus_in_its_head(self):
        calls = {"1": ("Aus x", "ambiguous", "G1", "-"), "2": ("Bus y", "ambiguous", "G1", "-")}
        rows, _ = cs.make_calls(calls, {"1": 1, "2": 1}, {"1": "Aus", "2": "Bus"})
        self.assertTrue(rows[0][0].startswith("group (G1): "))

    def test_poor_fit_verdict_needs_one_known_genus(self):
        for gens in ({"1": "NA", "2": "NA"}, {"1": "Aus", "2": "Bus"}):
            _, verdict = cs.make_calls(CALLS, {"1": 30, "2": 20}, gens)
            self.assertEqual(verdict, "some calls are not confident")

    def test_no_weights_and_zero_weights(self):
        self.assertEqual(cs.make_calls(CALLS, {}, {}), ([], "no species reported"))
        rows, _ = cs.make_calls(CALLS, {"3": 0}, {"3": "Drosophila"})
        self.assertEqual(rows[0][2], 0.0)

    def test_fraction_of_all_reads_column(self):
        import tempfile
        d = tempfile.mkdtemp()
        ev, sm = d + "/ev.txt", d + "/sum.txt"
        open(ev, "w").write("reference\tcredible\ttaxon_name\tcall_status\tcall_group\tcall_reason\n"
                            "7\tyes\tA_b\tconfident\t-\t-\n")
        open(sm, "w").write("TaxID\tgenus\tWeight\n7\tA\t1\n" * 1 + "7\tA\t1\n")
        for extra, want in (([], "NA"), (["--total-reads", "1000"], "0.002")):
            out = d + "/calls.txt"
            cs.main(["--Evidence", ev, "--Summary", sm, "--output", out] + extra)
            lines = [l for l in open(out) if not l.startswith("#")]
            row = dict(zip(lines[0].split("\t"), lines[1].split("\t")))
            self.assertEqual(row["fraction_of_all_reads"], want)

    def test_reference_named_taxid_accession_is_found_by_its_taxid(self):
        import tempfile
        d = tempfile.mkdtemp()
        ev, sm = d + "/ev.txt", d + "/sum.txt"
        open(ev, "w").write("reference\tcredible\ttaxon_name\tcall_status\tcall_group\tcall_reason\n"
                            "7|NC_1\tyes\tA_b\tpoor_fit\t-\tedit_distance_decline<0.9\n")
        open(sm, "w").write("TaxID\tgenus\tWeight\n7\tA\t1\n")
        rows, _ = cs.make_calls(cs.load_calls(ev), *cs.load_weights(sm))
        self.assertEqual((rows[0][0], rows[0][1]), ("A b", "poor_fit"))

    def test_reference_missing_from_the_evidence_is_an_error_not_confident(self):
        with self.assertRaises(SystemExit):
            cs.make_calls(CALLS, {"99": 5}, {"99": "Drosophila"})


if __name__ == "__main__":
    unittest.main()
