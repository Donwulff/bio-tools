"""Synthetic checks for the retrospective branch review."""
from contextlib import redirect_stdout
import io
import unittest

import review_y_divergence as review


class DivergenceTest(unittest.TestCase):
    def test_only_below_split(self):
        tree = {"root": ["P"], "P": ["A", "B"], "A": ["A1", "A2"], "B": ["B1"]}
        self.assertEqual(review.arms(tree, "A1", "B1"), ({"A", "A1"}, {"B", "B1"}))
        with self.assertRaisesRegex(ValueError, "distinct branches"):
            review.arms(tree, "A", "A1")

    def test_shortcut_above_split_does_not_assign_shared_trunk_to_one_side(self):
        tree = {"root": ["P"], "P": ["A", "B"], "A": ["A1"], "root2": ["A", "P"]}
        self.assertEqual(review.arms(tree, "A1", "B"), ({"A", "A1"}, {"B"}))

    def test_match_exact_alleles_and_polarity_across_aliases(self):
        rows = {42: [("m", "A", "G", "A"), ("another", "B", "G", "A"),
                     ("other", "C", "G", "T"), ("swap", "D", "A", "G")]}
        marker = {"hg38": ["chrY", "42", "A", "G", "G"]}
        self.assertEqual(review.nodes(rows, marker), {"A", "B"})

    def setUp(self):
        def locus(x, path):
            return path, {b: ["chrY", str(x), "A", "G", "A"] for b in review.BUILDS}

        self.broad = {1: locus(1, ("P",)), 2: locus(2, ("P", "B")),
                      3: locus(3, ("P", "A")), 4: locus(4, ("P", "A", "A1"))}
        self.masks = {"site_holdout": {1, 2}, "terminal_mask": {1, 2, 3, 4}}
        self.rows = {2: [("m", "A1", "A", "G"), ("m", "B", "A", "G")]}
        self.calls = {b: {x: bytes([2, 0]) for x in self.broad} for b in review.BUILDS}
        self.expected = [("P", "A"), ("P", "A")]

    def test_new_markers_cannot_enter_either_ranking(self):
        extra = {5: ("A1", {}), 6: ("B", {})}
        for b in review.BUILDS:
            self.calls[b][5] = bytes([2, 0])
        with redirect_stdout(io.StringIO()) as out:
            review.report(self.broad, self.masks, self.expected, self.calls, self.rows, extra, 2)
        text = out.getvalue()
        self.assertIn("('site_holdout', False, 'divergent')", text)
        self.assertIn("('site_holdout', True, 'above')", text)
        self.assertIn("('terminal_mask', True, 'below')", text)
        self.assertIn("('A1', 'derived', 'derived')", text)
        self.assertIn("('B', 'nocall', 'nocall')", text)

    def test_different_cases_across_builds_fail(self):
        self.calls["hs1"] = {x: bytes([0, 2]) for x in self.broad}
        with redirect_stdout(io.StringIO()), self.assertRaisesRegex(ValueError, "different cases"):
            review.report(self.broad, self.masks, self.expected, self.calls, self.rows, {}, 2)


if __name__ == "__main__":
    unittest.main()
