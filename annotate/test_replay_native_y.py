"""Synthetic coverage, family and call filters for the native Y comparison."""
from collections import Counter
from contextlib import redirect_stdout
import gzip
import io
from pathlib import Path
import tempfile
import unittest

import replay_native_y as native
from y_branch_score import Site, decide


class NativeTest(unittest.TestCase):
    def test_family_component_includes_transitive_and_reverse_links(self):
        old = {"one": ["F", "one"], "two": ["F", "two"], "three": ["G", "three"]}
        new = {"two": ["parent", "0"], "cousin": ["parent", "0"], "three": ["0", "0"]}
        graph = native.family_graph(old, new)
        self.assertEqual(native.relatives(graph, {"one"}) & {"cousin", "three"}, {"cousin"})

    def test_quality_boundaries_and_ploidy(self):
        for gt in (b"1", b"1/1", b"1|1"):
            self.assertEqual(native.genotype(gt + b":20:5", (0, 2, 1), 0), 2)
            self.assertEqual(native.genotype(gt + b":20:5", (0, 2, 1), 1), 1)
        for value in (b"1:4:20", b"1:5:19", b"1:.:50", b"1:10:.", b"1:5",
                      b"0/1:8:40", b"1|0:8:40", b"./.:8:40", b"1/.:8:40", b"2:8:40"):
            self.assertEqual(native.genotype(value, (0, 1, 2), 0), 0)

    def test_full_record_identity_and_sample_order(self):
        definitions = {j: (j+100, "A", "G", "G") for j in range(1, 9)}
        with tempfile.TemporaryDirectory() as d:
            path = Path(d) / "calls.gz"
            with gzip.open(path, "wt") as f:
                f.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tb\ta\n")
                for pos, ref, alt, filt, fmt in (
                    (1, "A", "G", "PASS", "GT:DP:GQ"),
                    (2, "A", "G", "PASS", "GT:DP:GQ"),
                    (2, "A", "C", "FAIL", "GT:DP:GQ"),
                    (3, "A", "G", ".", "GT:DP:GQ"),
                    (4, "A", "G,T", "PASS", "GT:DP:GQ"),
                    (5, "G", "A", "PASS", "GT:DP:GQ"),
                    (6, "A", "G", "PASS", "GT:DP:DP"),
                    (7, "A", "G", "PASS", "GT:AD:GQ"),
                ):
                    f.write(f"chrY\t{pos}\t.\t{ref}\t{alt}\t.\t{filt}\t.\t{fmt}\t0:9:30\t1/1:6:22\n")
            self.assertEqual(native.native_calls(path, definitions, ["a", "b"]), {101: bytes([1, 2])})

    def test_unmapped_stays_in_letter_total(self):
        c = Counter()
        w = decide([(Site(("R",), False), "derived")])
        native.outcome(c, w, "R", None)
        self.assertEqual(c["same_letter"], 1)
        self.assertEqual(c["no_mapping"], 1)
        self.assertEqual(c["exact"], 0)

    def test_unresolved_kept_separate(self):
        c = Counter()
        native.outcome(c, decide([]), "R", ("R",))
        self.assertEqual(c["no_callable_path"], 1)
        self.assertEqual(c["mapped_unresolved"], 1)
        self.assertEqual(c["different_letter"], 0)

    def test_native_margins_exclude_followup_and_joint_uses_only_callable_pairs(self):
        marker = {"hg38": ["chrY", "1", "A", "G", "A"], "hs1": ["chrY", "2", "T", "C", "T"]}
        # The second genotype belongs to the separate assembly follow-up.
        calls = {"hg38": {1: bytes([2, 1])}, "hs1": {1: bytes([0, 2])}}
        with redirect_stdout(io.StringIO()) as out:
            native.compare({1}, {1: (("R",), marker)}, calls, {"a": ("R", "x")}, {"a": ("R",)})
        report = out.getvalue()
        self.assertIn("'hg38_calls': 1", report)
        self.assertIn("'hs1_calls': 0", report)
        self.assertIn("'joint': 0", report)
        self.assertIn("'hg38_only': 1", report)
        self.assertIn("'neither': 1", report)

    def test_support_summarizes_endpoints_once(self):
        calls = {1: bytes([2]), 2: bytes([1]), 3: bytes([0])}
        for sites, state in (([], "no_marker"), ([3, 4], "uncalled"), ([1, 2], "mixed"),
                             ([1, 3], "derived"), ([2], "ancestral")):
            self.assertEqual(native.support(sites, calls, 0), state)


if __name__ == "__main__":
    unittest.main()
