"""Sensitivity of heuristic label rankings to equivalent marker representations."""
import csv
import io
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

import y_rank_sensitivity as sensitivity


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
        self.assertEqual(next(iter(self.rank(original, "--auto-clade"))), "R-M2")
        self.assertEqual(next(iter(self.rank(swapped, "--auto-clade"))), "G-M1")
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

    def test_auto_and_explicit_prefixes_expand_the_same_hierarchy(self):
        for prefix in ("R", "I", "G"):
            with self.subTest(prefix=prefix):
                rows = [marker(1, "M1", prefix + "1a2-M1"), marker(2, "M2", prefix + "1a3")]
                explicit = self.rank(rows, "--clade-prefix", prefix)
                self.assertEqual(next(iter(explicit)), prefix + "1a")
                self.assertEqual(self.rank(rows, "--auto-clade"), explicit)
                self.assertEqual(self.rank(rows, "--clade-prefix", "J", "--auto-clade"), explicit)

    def test_auto_report_counts_candidates_rows_and_sites_separately(self):
        rows = [marker(1, "M1", "R1a", isogg="R1a"), marker(1, "M2", "R1a"),
                marker(2, "M3", "R", status="ancestral"),
                marker(3, "M4", "R", status="filtered"), marker(4, "M5", "G")]
        report = self.report(rows, "--auto-clade", "--nocall-weight", "2")
        self.assertEqual(report["R"], dict(clade="R", selected="1", callable_rows="3",
                         callable_loci="2", derived_votes="8", ancestral_votes="2", vote_score="2.000"))
        self.assertEqual(report["G"]["selected"], "0")
        self.assertEqual(report["G"]["vote_score"], "1.000")

    def test_auto_winner_uses_symmetric_expansion_and_preserves_tie_break(self):
        rows = [marker(1, "M1", "R1a"), marker(2, "M2", "G1a")]
        for options in ([], ["--clade-prefix", "R"]):
            report = self.report(rows, "--auto-clade", *options)
            self.assertEqual(report["R"]["vote_score"], report["G"]["vote_score"])
            self.assertEqual(report["R"]["selected"], "1")

    def test_manual_report_handles_subclade_and_empty_ranking_without_votes(self):
        rows = [marker(1, "M1", "R1a"), marker(2, "M2", "G1a")]
        for prefix, n in (("R1", "1"), ("I", "0")):
            report = self.report(rows, "--clade-prefix", prefix)
            self.assertEqual(report, {prefix: dict(clade=prefix, selected="1", callable_rows=n,
                             callable_loci=n, derived_votes=".", ancestral_votes=".", vote_score=".")})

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
        _, models = sensitivity.tally(rows)
        candidate = models["candidate"]
        for weight in (0.5, 1):
            options = ("--auto-clade", "--deam-derived-weight", str(weight))
            clades = self.report(rows, *options)
            runs = list(sensitivity.ranking(candidate.clades, weight))
            self.assertEqual(clades[runs[0].label]["selected"], "1")
            for entry in runs:
                self.assertEqual(float(clades[entry.label]["vote_score"]), entry.score)
            paths = self.rank(rows, *options)
            ranked = list(sensitivity.ranking(candidate.paths[runs[0].label], weight))
            self.assertEqual(list(paths), [r.label for r in ranked])
            self.assertEqual([float(r["score"]) for r in paths.values()], [r.score for r in ranked])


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
        self.assertEqual([r["selected_clade"] for r in summary], ["G", "G", "R", "R"])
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
