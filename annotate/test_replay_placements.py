"""Small synthetic checks for the aggregate placement replays."""
from collections import Counter
from contextlib import redirect_stdout
import io
from pathlib import Path
import tempfile
import unittest

from check_marker_flanks import reverse, scan
import replay_placements as replay
from review_bigtree_control import support_indices
from y_branch_score import Site, decide


class PlacementTest(unittest.TestCase):
    def setUp(self):
        self.pair = ("A" * replay.WIDTH, "C" * replay.WIDTH)
        self.rc = reverse(self.pair)
        self.site = Site(("K", "NO", "O"), False)

    def state(self, seq):
        hits = scan(seq, {self.pair, self.rc}, replay.WIDTH)
        return replay.call(seq, hits, (self.pair, self.rc, "AG", "A", self.site))[1]

    def test_strand_and_center(self):
        self.assertEqual(self.state("A".join(self.pair)), "ancestral")
        self.assertEqual(self.state("C".join(self.rc)), "derived")
        for center in "NT":
            self.assertEqual(self.state(center.join(self.pair)), "other_base")

    def test_multiple_contigs_and_strands(self):
        with tempfile.TemporaryDirectory() as d:
            path = Path(d) / "test.fa"
            path.write_text(">a\n" + self.pair[0] + "\n>b\nG" + self.pair[1] + "\n")
            self.assertEqual(self.state(replay.read_sequence(path)), "absent")
            path.write_text(">a\n" + "A".join(self.pair) + "\n>b\n" + "C".join(self.rc) + "\n")
            self.assertEqual(self.state(replay.read_sequence(path)), "multiple")

    def test_relations_respect_intermediate_nodes(self):
        path = self.site.path
        self.assertEqual(replay.relation(path, path), "exact")
        self.assertEqual(replay.relation(path, path[:-1]), "below")
        self.assertEqual(replay.relation(path[:-1], path), "above")
        self.assertEqual(replay.relation(("K", "K-other"), path[:-1]), "divergent")
        self.assertEqual(replay.relation(("K", "NO", "N"), path), "divergent")

    def test_mask_only_on_path_support(self):
        entries = [(Site(("R",), True), "derived"), (self.site, "derived"),
                   (Site(("K",), False), "nocall")]
        self.assertEqual(support_indices(entries, decide(entries).winner), [1])
        self.assertEqual(decide(entries, discount=1).reason, "tie")
        self.assertEqual(decide(entries[:1] + entries[2:]).winner.label, "R")

    def test_exclude_terminals_globally_before_measuring_coverage(self):
        primary = {1: (("O",), None), 2: (("R",), None), 3: (("O", "O-a"), None)}
        broad = {**primary, 4: (("R",), None)}
        with redirect_stdout(io.StringIO()) as out:
            masks = replay.panel_masks(primary, broad, {"a": ("O",), "b": ("R",)}, {1, 2})
        self.assertEqual(masks, {"primary": {3}, "broad": {3, 4}})
        self.assertIn("represented 0 at or below 1 of 2", out.getvalue())
        self.assertIn("represented 1 at or below 2 of 2", out.getvalue())

    def test_tied_nodes_are_separate_from_resolved_counts(self):
        sites = [(Site(("O", n), False), "derived") for n in ("O-a", "O-b")]
        counts = Counter(derived=2)
        outcome = replay.record(counts, decide(sites), "O", ("O",))
        self.assertEqual(outcome, ("tie", None))
        results = replay.summary(counts, 1, 2)
        self.assertEqual(results["unresolved"], 1)
        self.assertEqual(results["tied_below"], 2)
        self.assertEqual(results["ties_all_expected_letter"], 1)
        self.assertEqual(counts["same_letter"], 0)

    def test_mixed_tie_cannot_be_broken_by_expected_label(self):
        sites = [(Site((n,), False), "derived") for n in ("O", "R")]
        counts = Counter(derived=2)
        self.assertEqual(replay.record(counts, decide(sites), "O", ("O",)), ("tie", None))
        self.assertEqual(counts["ties_all_expected_letter"], 0)
        self.assertEqual(counts["tied_divergent"], 1)
        with self.assertRaisesRegex(ValueError, "missing calls"):
            replay.summary(counts, 1, 3)

    def test_manifest_binds_content_and_size(self):
        with tempfile.TemporaryDirectory() as d:
            path = Path(d) / "test.fa"
            entry = ("test.fa", "3", "900150983cd24fb0d6963f7d28e17f72")
            path.write_bytes(b"abc")
            self.assertTrue(replay.verified_file(path, entry))
            for content in (b"abd", b"ab"):
                path.write_bytes(content)
                self.assertFalse(replay.verified_file(path, entry))


if __name__ == "__main__":
    unittest.main()
