"""Sensitivity of heuristic label rankings to equivalent marker representations."""
import csv
import io
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

import y_rank_sensitivity as sensitivity
import y_branch_score as branch


HERE = Path(__file__).resolve().parent


def marker(pos, name, label, ref="C", alt="T", aa="C", status="derived", isogg="."):
    # Hold the biological state fixed when swapping the reference or strand.
    gt = str(int((ref == aa) == (status == "derived"))) if status in ("derived", "ancestral") else "."
    return ["chrY", pos, name, ref, alt, aa, label, isogg, gt, 50, 10, "vcf", status, "."]


class RankingTest(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)

    def invoke(self, rows, *options):
        with (self.root / "input.tsv").open("w") as out:
            csv.writer(out, delimiter="\t").writerows(rows)
        return subprocess.run([sys.executable, HERE / "y_path_rank.py", "--input", "input.tsv",
                               "--out", "paths.tsv", *options], cwd=self.root, text=True,
                              capture_output=True)

    def rank(self, rows, *options):
        run = self.invoke(rows, *options)
        self.assertEqual(run.returncode, 0, run.stderr)
        with (self.root / "paths.tsv").open() as f:
            return {r["candidate"]: r for r in csv.DictReader(f, delimiter="\t")}

    def report(self, rows, *options):
        self.rank(rows, *options, "--clade-report", "clades.tsv")
        with (self.root / "clades.tsv").open() as f:
            return {r["clade"]: r for r in csv.DictReader(f, delimiter="\t")}

    def test_strand_complement_preserves_rows_but_swap_changes_damage_discount(self):
        for ref, alt, aa, score, count in (("C", "T", "C", "0.500", "1"),
                                           ("T", "C", "C", "1.000", "0")):
            with self.subTest(ref=ref):
                rev = str.maketrans("ACGT", "TGCA")
                row = marker(1, "M1", "G2", ref, alt, aa)
                expected = self.rank([row])
                other = marker(2, "M1", "G2", ref.translate(rev), alt.translate(rev), aa.translate(rev))
                self.assertEqual(self.rank([other]), expected)
                self.assertEqual(set(expected), {"G", "G2", "G-M1"})
                for r in expected.values():
                    self.assertEqual((r["score"], r["derived_deamination"]), (score, count))

    def test_swap_can_change_winner_and_equal_weights_remove_difference(self):
        other = marker(2, "M2", "R")
        original = [marker(1, "M1", "G"), other]
        swapped = [marker(1, "M1", "G", "T", "C", "C"), other]
        self.assertEqual(self.rank(original, "--auto-clade"), {})
        self.assertEqual(next(iter(self.rank(swapped, "--auto-clade"))), "G")
        opts = ("--auto-clade", "--deam-derived-weight", "1")
        self.assertEqual(self.rank(original, *opts), self.rank(swapped, *opts))

    def test_swap_leaves_ancestral_conflict_and_transversion_unchanged(self):
        for status in ("ancestral", "filtered", "nocall", "ambiguous", "derived"):
            with self.subTest(status=status):
                alt = "G" if status == "derived" else "T"
                a = self.rank([marker(1, "M1", "G", "C", alt, "C", status)])
                b = self.rank([marker(1, "M1", "G", alt, "C", "C", status)])
                self.assertEqual(a, b)
                expected = {"derived": "1.000", "ancestral": "-1.000"}
                self.assertEqual(a["G"]["score"], expected.get(status, "0.000"))

    def test_alias_rows_add_support_but_repeated_labels_in_one_row_do_not(self):
        original = marker(1, "M1", "G2", isogg="G2")
        alias = marker(1, "M2", "G2")
        a = self.rank([original])
        b = self.rank([original, alias])
        self.assertEqual((a["G2"]["score"], a["G2"]["derived_dp_sum"]), ("0.500", "10"))
        self.assertEqual((b["G2"]["score"], b["G2"]["derived_dp_sum"]), ("1.000", "20"))
        self.assertEqual(a["G-M1"], b["G-M1"])
        self.assertEqual(next(iter(b)), "G2")

    def test_only_direct_ancestors_and_the_endpoint_contribute(self):
        for prefix in ("R", "I", "G"):
            rows = [marker(1, "M1", prefix+"1a"), marker(2, "M2", prefix+"1a2"),
                    marker(3, "M3", "H")]
            rows.extend(marker(i, "S"+str(i), prefix+"1a20", status="ancestral") for i in range(4, 50))
            result = self.rank(rows, "--auto-clade")
            self.assertEqual(list(result), [prefix+"1a2", prefix+"1a"])
            self.assertEqual(result[prefix+"1a2"]["score"], "1.000")
            self.assertEqual(result[prefix+"1a2"]["ancestral_total"], "0")
            rows[0][-2] = "ancestral"
            self.assertEqual(list(self.rank(rows, "--auto-clade")), ["H"])

    def test_auto_report_counts_distinct_loci_and_ignores_nocall_weight(self):
        rows = [marker(1, "M1", "R1a", isogg="R1a"), marker(1, "M2", "R1a"),
                marker(2, "M3", "R", status="ancestral"),
                marker(3, "M4", "R", status="filtered"), marker(4, "M5", "G")]
        report = self.report(rows, "--auto-clade", "--nocall-weight", "2")
        self.assertEqual(report["R"]["derived_votes"], "1")
        self.assertEqual(report["R"]["vote_score"], "-0.500")
        self.assertEqual(report["G"]["selected"], "1")
        self.assertEqual(report["G"]["vote_score"], "0.500")

    def test_unresolved_outputs_have_no_selected_clade_or_path(self):
        for rows, reason in [
            ([], "no_callable_path"),
            ([marker(1, "M1", "R", status="nocall")], "no_callable_path"),
            ([marker(1, "M1", "M241", isogg="J")], "no_callable_path"),
            ([marker(1, "M1", "G", status="ancestral")], "no_derived"),
            ([marker(1, "M1", "R1"), marker(2, "M2", "R", status="ancestral")], "nonpositive"),
            ([marker(1, "M1", "R1"), marker(2, "M2", "G1")], "tie"),
            ([marker(1, "M1", "R1a"), marker(2, "M2", "R1b")], "tie"),
        ]:
            with self.subTest(reason=reason):
                report = self.report(rows, "--auto-clade", "--nocall-weight", "2")
                self.assertEqual({r["selected"] for r in report.values()}, {"0"})
                self.assertEqual({r["decision"] for r in report.values()}, {reason})
                self.assertEqual(len((self.root / "paths.tsv").read_text().splitlines()), 1)

    def test_manual_report_does_not_claim_a_winner(self):
        rows = [marker(1, "M1", "R1a"), marker(2, "M2", "G1a")]
        for prefix, n in (("R1", "1"), ("I", "0")):
            row = self.report(rows, "--clade-prefix", prefix)[prefix]
            self.assertEqual((row["selected"], row["decision"], row["callable_loci"]), ("0", "manual", n))

    def test_explicit_topology_does_not_pool_siblings_or_promote_an_unsupported_child(self):
        def score(state):
            calls = [(branch.Site(("root", "A"), False), "derived"),
                     (branch.Site(("root", "A", "B"), False), state)]
            calls += [(branch.Site(("root", "X"), False), "ancestral")] * 10
            return branch.decide(calls)
        self.assertEqual(score("ancestral").winner.label, "A")
        self.assertEqual(score("derived").winner.label, "B")
        self.assertEqual(score("derived").winner.score, 2)
        self.assertEqual(score("nocall").winner.label, "A")
        self.assertEqual(branch.decide([(branch.Site(("A",), False), "derived")], normal=0).reason,
                         "nonpositive")

    def test_explicit_empty_mapping_never_borrows_a_label(self):
        rows = [marker(1, "M1", "R")]
        self.assertEqual(list(branch.observations(rows, {})), [])
        self.assertEqual(branch.label_path("G2a-L1", "G2a"), ("G", "G2", "G2a", "G2a-L1"))
        self.assertFalse(branch.label_path("R1a", "R1b"))
        self.assertFalse(branch.label_path("BT", "unknown"))

    def test_local_tree_uses_defining_markers_and_blocks_contradicted_descendants(self):
        (self.root / "tree.tsv").write_text(
            "node\tparent\tstatus\tdefining\tequivalent\tevidence\n"
            "G\t-\tpublished\tROOT\t-\t.\n"
            "G-A\tG\tpublished\tA1,A2\tEQ\t.\n"
            "G-B\tG\tpublished\tB1,B2,B3\t-\t.\n")
        opts = ("--auto-clade", "--tree", "tree.tsv")
        rows = [marker(1, "A1", "J", alt="G"), marker(2, "A2", "J", alt="G"),
                marker(3, "B1", "J", status="ancestral"), marker(4, "B2", "J", status="ancestral"),
                marker(5, "B3", "J", status="ancestral"), marker(6, "EQ", "J", status="ancestral")]
        self.assertEqual(self.rank(rows, *opts)["G-A"]["score"], "2.000")
        rows.append(marker(7, "ROOT", "J", status="ancestral"))
        self.assertEqual(self.report(rows, *opts)["G"]["decision"], "tree_conflict")

    def test_report_cannot_overwrite_input_or_rankings(self):
        for name in ("input.tsv", "paths.tsv"):
            run = self.invoke([marker(1, "M1", "G")], "--clade-report", name)
            self.assertNotEqual(run.returncode, 0)
            self.assertIn("overwrite", run.stderr)
            self.assertIn("M1", (self.root / "input.tsv").read_text())
            self.assertFalse((self.root / "paths.tsv").exists())

    def test_sensitivity_matches_ranker_for_both_weight_choices(self):
        rows = [marker(1, "M1", "G1a"), marker(2, "M2", "R2", "C", "G"),
                marker(2, "M3", "R2", "C", "G"), marker(3, "M4", "R", status="ancestral"),
                marker(4, "M5", "G2", status="nocall"), marker(5, "M6", "R1", status="filtered")]
        summary, scores = io.StringIO(), io.StringIO()
        counts, _ = sensitivity.tally(rows)
        sensitivity.path_report("hg38", rows, None, counts, csv.writer(summary), csv.writer(scores))
        entries = csv.DictReader(io.StringIO(summary.getvalue()), fieldnames=sensitivity.SUMMARY)
        for weight, entry in zip((0.5, 1), entries, strict=True):
            report = self.report(rows, "--auto-clade", "--deam-derived-weight", str(weight))
            self.assertEqual(entry["decision"], "resolved")
            winner = report[entry["selected_clade"]]
            self.assertEqual(winner["selected"], "1")
            self.assertEqual(winner["vote_score"], entry["clade_score"])
            self.assertEqual(winner["path"], entry["top_candidate"])


class SensitivityTest(unittest.TestCase):
    def test_locus_counts_shared_labels_once_and_does_not_transfer_calls(self):
        rows = [marker(1, "M1", "G2"), marker(2, "M2", "unknown"),
                marker(1, "M3", "G2", isogg="G2"), marker(1, "M4", "R1"),
                marker(1, "M5", "G3", status="filtered"), marker(3, "M6", "R", status="nocall")]
        for data in (rows, reversed(rows)):
            counts, models = sensitivity.tally(data)
            self.assertEqual(counts, {"callable_rows": 4, "callable_loci": 2,
                                      "voting_loci": 1, "multi_clade_loci": 1})
            self.assertEqual(models["candidate"].paths["G"]["G2"].derived, 2)
            locus = models["locus"]
            self.assertEqual(locus.clades["G"].derived, 1)
            self.assertEqual(locus.clades["R"].derived, 1)
            self.assertEqual(locus.paths["G"]["G2"].derived, 1)
            self.assertEqual(locus.paths["G"]["G3"].derived, 0)
            self.assertEqual(locus.paths["G"]["G-M5"].derived, 0)

    def test_conflicting_calls_or_definitions_fail_even_for_unlabelled_aliases(self):
        for other in (marker(1, "M2", "unknown", status="ancestral"),
                      marker(1, "M2", "G", aa="T"),
                      marker(1, "M2", "R", alt="A", status="nocall")):
            with self.assertRaises(ValueError):
                sensitivity.tally([marker(1, "M1", "G"), other])

    def test_score_tie_can_be_resolved_by_counts_or_only_by_label(self):
        votes = {"R": sensitivity.Votes(2, 1), "J": sensitivity.Votes(1),
                 "I": sensitivity.Votes(1)}
        ranked = list(sensitivity.ranking(votes, 1))
        self.assertEqual([(r.label, r.score_tie_size, r.evidence_tie_size) for r in ranked],
                         [("R", 3, 1), ("J", 3, 2), ("I", 3, 2)])

    def reports(self, rows):
        summary, scores = io.StringIO(), io.StringIO()
        sensitivity.report("hs1", *sensitivity.tally(rows), csv.writer(summary), csv.writer(scores))
        return (list(csv.DictReader(io.StringIO(s.getvalue()), fieldnames=fields))
                for s, fields in ((summary, sensitivity.SUMMARY), (scores, sensitivity.SCORES)))

    def test_deltas_compare_to_candidate_default_even_after_a_winner_change(self):
        summary, scores = self.reports([marker(1, "M1", "G2"), marker(2, "M2", "R")])
        self.assertEqual([r["pooled_first"] for r in summary], ["G", "G", "R", "R"])
        self.assertEqual({r["selected_clade"] for r in summary}, {"."})
        self.assertEqual(summary[-1]["clade_evidence_tie_size"], "2")
        changes = [(r["score_delta"], r["rank_delta"]) for r in scores
                   if r["label"] == "R" and r["level"] == "clade"]
        self.assertEqual(changes, [("0.000", "0"), ("1.000", "0"),
                                   ("-0.500", "-1"), ("0.000", "-1")])

    def test_no_voting_labels_reports_no_winner(self):
        summary, scores = self.reports([marker(1, "M1", "unknown"), marker(2, "M2", "G", status="nocall")])
        self.assertEqual(len(summary), 4)
        self.assertTrue(all(r["selected_clade"] == "." and r["voting_loci"] == "0" for r in summary))
        self.assertEqual(scores, [])


if __name__ == "__main__":
    unittest.main()
