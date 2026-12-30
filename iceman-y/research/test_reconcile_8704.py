"""Cross-check the published 8704 counts offline, without BAMs or the remote tree."""
from collections import Counter
import unittest

import reconcile_8704 as audit


def rows(filename):
    return list(audit.table(audit.RESULTS / "ftdna8704" / filename))


class AncientComparison(unittest.TestCase):
    def setUp(self):
        self.by_group = {group: {} for group in audit.GROUPS}
        for row in rows("otzi.tsv"):
            for key in ("hg38", "ftdna_pos", "depth", "anc_reads", "der_reads",
                        "other_reads", "raw", "mq0", "mq60"):
                row[key] = int(row[key])
            group = self.by_group[row["group"]]
            self.assertNotIn(row["hg38"], group)
            group[row["hg38"]] = row
        self.pool = self.by_group["pooled"]

    def test_partition_and_qc(self):
        self.assertEqual(len(self.pool), 66)
        audit.verify(self.by_group)
        for group in self.by_group.values():
            self.assertEqual(group.keys(), self.pool.keys())
            for p, r in group.items():
                self.assertEqual(r["depth"], r["anc_reads"] + r["der_reads"] + r["other_reads"])
                if r["ftdna_pos"] < 0:
                    self.assertIn(r["marker"], ("Z6483", "Z6208"))
                    self.assertEqual(r["support"], "local_only")
                    continue
                self.assertEqual(r["ftdna_pos"], p)
                for record in (r, self.pool[p]):
                    if record["mq60"] == 0 or record["mq0"] * 10 >= record["raw"] * 3:
                        self.assertEqual(r["support"], "no_decision")
                if r["support"] in ("D", "A"):
                    self.assertEqual(r["support"], "A" if r["block"] == "G-Z6215" else "D")
                    self.assertGreaterEqual(r["anc_reads"] + r["der_reads"], 2)
                    self.assertEqual(min(r["anc_reads"], r["der_reads"]), 0)

    def test_strong_site_counts(self):
        for group, totals, transversions in (
            ("pooled", [16, 8, 6, 8, 6], [3, 2, 1, 4, 3]),
            ("1412E2", [11, 6, 5, 4, 3], [3, 2, 1, 2, 2]),
            ("1412E3", [16, 8, 6, 7, 6], [3, 2, 1, 4, 3]),
        ):
            for block, count, tv in zip(audit.BLOCKS, totals, transversions, strict=True):
                calls = [r for r in self.by_group[group].values() if r["block"] == block
                         and r["support"] in ("A", "D")]
                self.assertEqual(len(calls), count)
                self.assertEqual(sum(r["mutation"] == "transversion" for r in calls), tv)

    def test_individuals_and_power(self):
        matrix = rows("ancient.tsv")
        for r in matrix:
            r["intermediate"] = {"True": True, "False": False}[r["intermediate"]]
        self.assertEqual(audit.ancient(self.pool), matrix)
        mid = [r for r in matrix if r["intermediate"]]
        self.assertEqual({r["sample"] for r in mid},
                         {"MX210", "Aesch12", "Aesch13", "Aesch23", "SNPRA62"})
        calls = Counter(r[m].split()[1] for r in mid for m in ("FGC5696", "S19530", "FT191098"))
        self.assertEqual(calls, {"no_coverage": 13, "low_power_1read_ancestral": 2})

    def test_fragment_evidence(self):
        reads = rows("reads.tsv")
        for counts in rows("templates.tsv"):
            group = counts["group"]
            libs = audit.LIBS if group == "pooled" else audit.EXTRACTS.get(group, (group,))
            left, right = [{r["template"] for r in reads if r["library"] in libs
                            and r["marker"] == marker and r["base"] == "A"}
                           for marker in ("L166", "L167")]
            self.assertEqual([len(left), len(right), len(left & right), len(left | right)],
                             [int(counts[k]) for k in ("L166", "L167", "shared", "distinct")])
        aesch = [r for r in reads if r["sample"] == "Aesch7"]
        self.assertEqual(len({r["template"] for r in aesch}), 1)
        self.assertEqual({(r["marker"], r["base"], r["dist_3p"]) for r in aesch},
                         {("L166", "C", "19"), ("L167", "A", "0")})
        z = [r for r in reads if r["sample"] == "I5118" and r["marker"] == "Z6134"]
        self.assertEqual(len({r["start"] for r in z if r["base"] == "T"}), 3)
        self.assertEqual({r["strand"] for r in z}, {"+", "-"})
        self.assertEqual(min(int(r[k]) for r in z for k in ("dist_3p", "dist_5p")), 6)


if __name__ == "__main__":
    unittest.main()
