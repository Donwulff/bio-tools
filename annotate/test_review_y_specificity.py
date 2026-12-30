"""Synthetic catalogue specificity and omission checks."""
import unittest

import review_y_specificity as review
from y_branch_score import Site


def vote(path, state="derived"):
    return Site(tuple(path), False), state


class SpecificityTest(unittest.TestCase):
    def test_require_incomparable_nodes_and_exact_change(self):
        parents = {"R": set(), "A": {"R"}, "B": {"A", "R"}, "C": {"R"}}
        rows = {1: [("m", "R", "C", "T"), ("n", "B", "C", "T")],
                2: [("m", "A", "C", "T"), ("n", "C", "C", "T")],
                3: [("m", "A", "C", "T"), ("n", "C", "C", "G")]}
        broad = {x: ((), {"hg38": ["chrY", str(x), "T", "C", "C"]}) for x in rows}
        self.assertEqual(review.split_sites(broad, rows, parents), {2})

    def test_public_ids_and_no_inferred_position(self):
        change = {"position": 42, "variant": "M", "ancestral": "G", "derived": "T"}
        data = {"allNodes": {"1": {"haplogroupId": 1, "variants": [change]},
                             "2": {"haplogroupId": 2, "parentId": 1,
                                   "variants": [{}, dict(change, position=-42)]}}}
        rows, parents = review.public_tree(data)
        self.assertEqual(rows, {42: [("M", 1, "G", "T")]})
        self.assertEqual(parents, {1: set(), 2: {1}})
        data["allNodes"]["2"]["parentId"] = 3
        with self.assertRaisesRegex(ValueError, "unknown parent"):
            review.public_tree(data)

    def test_single_vote_past_split(self):
        counts = review.sensitivity({1: vote("A"), 2: vote("AB")}, {2}, tuple("AC"))
        for key in ("sole_endpoint", "sole_beyond_expected_path", "above",
                    "single_changes_winner", "decisive_derived"):
            self.assertEqual(counts[key], 1)

    def test_simultaneous_removal_can_cost_more(self):
        entries = {1: vote("A"), 2: vote("AB"), 3: vote("AB")}
        counts = review.sensitivity(entries, {2, 3}, None)
        self.assertEqual(counts["above"], 1)
        self.assertEqual(counts["single_changes_winner"], 0)

    def test_ancestral_vote_can_suppress_competitor(self):
        entries = {1: vote("AB"), 2: vote("AC"), 3: vote("AC", "ancestral")}
        counts = review.sensitivity(entries, {3}, None)
        self.assertEqual(counts["decisive_ancestral"], 1)
        self.assertEqual(counts["lost"], 1)
        self.assertEqual(counts["after_tie"], 1)

    def test_ties_never_count_as_original_winners(self):
        entries = {1: vote("AB"), 2: vote("AC")}
        counts = review.sensitivity(entries, {2}, None)
        self.assertEqual(counts["gained"], 1)
        self.assertEqual(counts["before_tie"], 1)
        self.assertEqual(counts["single_changes_winner"], 0)
        self.assertEqual(review.sensitivity(entries, set(), None)["still_unresolved"], 1)


if __name__ == "__main__":
    unittest.main()
