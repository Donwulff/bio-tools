"""Synthetic chrY SNP crosswalk, resolver and comparison tests."""
import csv
import gzip
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

import marker_crosswalk as crosswalk
from marker_provenance import fingerprint

try:
    import pysam
except ImportError:
    pysam = None


HERE = Path(__file__).resolve().parent
FORWARD = """chain 100 chrY 10 + 0 5 chrY 12 + 2 8 1
2 1 2
2

chain 90 chrY 10 + 6 10 chrY 12 - 0 4 2
4
"""
REVERSE = """chain 100 chrY 12 + 2 8 chrY 10 + 0 5 1
2 2 1
2

chain 90 chrY 12 + 8 12 chrY 10 - 0 4 2
4
"""
HEADER = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"


class ChainTest(unittest.TestCase):
    def hits(self, content):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "chain.gz"
            path.write_text(content)
            return crosswalk.chain_hits(path, range(1, 11), 10, 12)

    def test_gap_offsets_endpoints_and_negative_query_strand(self):
        hits = self.hits(FORWARD)
        self.assertEqual({k: v[0][1] for k, v in hits.items()},
                         {1: 3, 2: 4, 4: 7, 5: 8, 7: 12, 8: 11, 9: 10, 10: 9})
        self.assertEqual(hits[10], [("chrY", 9, "-")])

    def test_competing_blocks_even_to_other_chromosome_are_retained(self):
        for target in ("chrY", "chrX"):
            hits = self.hits(FORWARD + f"chain 1 chrY 10 + 0 1 {target} 12 + 2 3 3\n1\n")
            self.assertEqual(len(hits[1]), 2)

    def test_invalid_or_incomplete_chain_fails(self):
        for bad in ("", REVERSE, FORWARD[:-2], FORWARD.replace("2 1 2", "2 1 1"),
                    FORWARD.replace("2 1 2", "2 -1 2"), FORWARD.replace("10 +", "10 -"),
                    FORWARD.replace("2 1 2", "0 1 2"), FORWARD + "1\n"):
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                self.hits(bad)


@unittest.skipUnless(pysam, "indexed FASTA needs pysam")
class CrosswalkTest(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.table = self.root / "audit.tsv"
        self.ids = self.root / "ids"
        self.ids.write_text("# panel\nSWAP\nREV\nPAL\nALIAS\nMISSING\n")
        self.forward = self.root / "forward"
        self.reverse = self.root / "reverse"
        self.forward.write_bytes(gzip.compress(FORWARD.encode()))
        self.reverse.write_text(REVERSE)
        self.hg = [(1, "SWAP", "A", "G", "A"), (1, "ALIAS", "A", "G", "A"),
                   (7, "REV", "G", "A", "G"), (8, "PAL", "T", "A", "T")]
        self.hs = [(3, "SWAP", "G", "A", "A"), (3, "ALIAS", "G", "A", "A"),
                   (11, "PAL", "A", "T", "A"), (12, "REV", "C", "T", "C")]
        for build, seq in (("hg38", "ACGTACGTAC"), ("hs1", "TTGCTTGTGTAC")):
            ref = self.root / (build + ".fa")
            ref.write_text(">chrY\n" + seq + "\n")
            pysam.faidx(str(ref))

    def run_tool(self, name, *args, ok=True):
        result = subprocess.run([sys.executable, HERE / (name + ".py"), *args], cwd=self.root,
                                capture_output=True, text=True)
        self.assertEqual(result.returncode == 0, ok, result.stderr)
        self.assertNotIn("Traceback", result.stderr)
        return result.stderr

    def build(self, ok=True):
        for build, rows in (("hg38", self.hg), ("hs1", self.hs)):
            records = [f"chrY\t{p}\t{m}\t{r}\t{a}\t.\tPASS\tAA={aa}" for p, m, r, a, aa in rows]
            (self.root / (build + ".vcf")).write_text("\n".join([HEADER, *records]) + "\n")
        error = self.run_tool("marker_crosswalk", "--id-list", "ids", "--markers-hg38", "hg38.vcf",
                              "--markers-hs1", "hs1.vcf", "--ref-hg38", "hg38.fa", "--ref-hs1", "hs1.fa",
                              "--chain-hg38-to-hs1", "forward", "--chain-hs1-to-hg38", "reverse",
                              "--out", self.table, ok=ok)
        if not ok:
            return error
        with self.table.open() as handle:
            return {r["id"]: r for r in csv.DictReader(handle, delimiter="\t")}

    def resolve(self, build, name):
        call = "1\t.\tA\tG\t.\tPASS\t.\tGT:DP\t1:10" if build == "hg38" else "3\t.\tG\tA\t.\tPASS\t.\tGT:DP\t0:10"
        (self.root / "sample.vcf").write_text(HEADER + "\tFORMAT\tSYNTHETIC\nchrY\t" + call + "\n")
        self.run_tool("y_haplo_from_markers", "-i", "sample.vcf", "--markers", build + ".vcf", "-o", name)

    def prepare(self):
        self.build()
        self.resolve("hg38", "a")
        self.resolve("hs1", "b")

    def compare(self, *extra, ok=False, allow=True):
        error = self.run_tool("compare_marker_status_sets", "--input", "a=a.marker_status.tsv",
                              "--input", "b=b.marker_status.tsv", "--out-prefix", "comparison",
                              "--key-mode", "id", "--crosswalk", self.table,
                              "--assembly", "a=hg38", "--assembly", "b=hs1",
                              *(["--allow-reverse-complement"] if allow else []), *extra, ok=ok)
        if not ok:
            self.assertFalse(list(self.root.glob("comparison.*")))
        return error

    def test_reciprocal_swaps_aliases_and_reverse_strand(self):
        rows = self.build()
        self.assertEqual([m for m in rows if rows[m]["result"] == "verified"], ["ALIAS", "PAL", "REV", "SWAP"])
        self.assertEqual(rows["REV"]["strand"], "-")
        self.assertEqual(rows["MISSING"]["result"], "absent_hg38")
        self.assertEqual(rows["SWAP"]["hs1_ref"], "G")
        meta = json.loads(crosswalk.companion(self.table).read_text())
        self.assertEqual(meta["table"], fingerprint(self.table))
        self.assertEqual(meta["inputs"]["chain_from_hg38"]["sha256"], fingerprint(self.forward)["sha256"])

    def test_unchanged_aa_on_reverse_strand_including_palindromes_is_unsafe(self):
        self.hs[2:] = [(11, "PAL", "A", "T", "T"), (12, "REV", "C", "T", "G")]
        rows = self.build()
        self.assertEqual(rows["PAL"]["allele_check"], "ancestral_mismatch")
        self.assertEqual(rows["REV"]["allele_check"], "invalid_aa")
        self.assertEqual(rows["PAL"]["result"], "allele_mismatch")

    def test_ambiguous_definitions_and_missing_ids_never_match(self):
        self.hg.append(self.hg[0])
        self.hs.append((4, "ALIAS", "C", "T", "C"))
        self.hs.pop(3)
        self.hg[-2] = (8, "PAL", "T", "A,G", "T")
        rows = self.build()
        self.assertEqual(rows["SWAP"]["result"], "duplicate_hg38")
        self.assertEqual(rows["ALIAS"]["result"], "duplicate_hs1")
        self.assertEqual(rows["PAL"]["result"], "unsupported_hg38")
        self.assertEqual(rows["REV"]["result"], "absent_hs1")

    def test_reference_mismatch_unsupported_and_invalid_ancestral(self):
        self.hg[0] = (1, "SWAP", "T", "G", "T")
        self.hs[1] = (3, "ALIAS", "A", "G", "A")
        self.hg[2] = (7, "REV", "G", "GA", "G")
        self.hg[3] = (8, "PAL", "T", "A", "T;AA=T")
        rows = self.build()
        self.assertEqual(rows["SWAP"]["result"], "ref_mismatch_hg38")
        self.assertEqual(rows["ALIAS"]["result"], "ref_mismatch_hs1")
        self.assertEqual(rows["REV"]["result"], "unsupported_hg38")
        self.assertEqual(rows["PAL"]["allele_check"], "invalid_aa")

    def test_same_id_and_alleles_at_wrong_coordinates_fail(self):
        self.hs[0] = (7, "SWAP", "G", "A", "A")
        self.hs[1] = (3, "ALIAS", "G", "C", "G")
        rows = self.build()
        self.assertEqual(rows["SWAP"]["result"], "coordinate_mismatch_hg38")
        self.assertEqual(rows["ALIAS"]["allele_check"], "contrast_mismatch")

    def test_nonreciprocal_and_allele_failure_are_both_visible(self):
        self.reverse.write_text(REVERSE.replace("10 - 0 4", "10 - 1 5"))
        self.hs[3] = (12, "REV", "C", "T", "G")
        row = self.build()["REV"]
        self.assertEqual(row["result"], "coordinate_mismatch_hs1")
        self.assertEqual(row["allele_check"], "invalid_aa")

    def test_return_strand_disagreement_and_ambiguous_mapping(self):
        self.reverse.write_text(REVERSE.split("chain 90")[0] +
                                "chain 90 chrY 12 + 11 12 chrY 10 + 6 7 2\n1\n" +
                                "chain 80 chrY 12 + 2 3 chrX 10 + 0 1 3\n1\n")
        rows = self.build()
        self.assertEqual(rows["REV"]["result"], "strand_mismatch")
        self.assertEqual(rows["PAL"]["result"], "unmapped_hs1")
        self.assertEqual(rows["SWAP"]["result"], "ambiguous_hs1")

    def test_duplicate_requested_id_and_overwrite_refused(self):
        self.ids.write_text("SWAP\nSWAP\n")
        self.assertIn("unique", self.build(ok=False))
        self.ids.write_text("SWAP\n")
        self.build()
        self.assertIn("fresh", self.build(ok=False))

    def test_three_way_comparison_pins_panel_and_retains_alias_denominators(self):
        self.prepare()
        self.resolve("hg38", "c")
        (self.root / "expected").write_text("SWAP\tderived\nREV\tancestral\n")
        self.compare("--input", "c=c.marker_status.tsv", "--assembly", "c=hg38",
                     "--expected-states", "expected", ok=True)
        meta = json.loads((self.root / "comparison.provenance.json").read_text())
        self.assertEqual(meta["crosswalk"]["selected"], 4)
        self.assertEqual(meta["crosswalk"]["table"], fingerprint(self.table))
        self.assertTrue(meta["selection"]["require_provenance"])
        with (self.root / "comparison.pairwise.tsv").open() as handle:
            pairs = list(csv.DictReader(handle, delimiter="\t"))
        self.assertEqual(len(pairs), 3)
        self.assertEqual(pairs[0]["reverse_complemented_keys"], "2")
        self.assertEqual(pairs[1]["reverse_complemented_keys"], "0")
        self.assertEqual(pairs[0]["callable_same"], "2")
        self.assertEqual(pairs[0]["callable_unique_locus_pairs"], "1")
        with (self.root / "comparison.matrix.tsv").open() as handle:
            rows = {r["ID"]: r for r in csv.DictReader(handle, delimiter="\t")}
        self.assertEqual(rows["PAL"]["crosswalk_strand"], "-")
        self.assertEqual(rows["SWAP"]["b.GT"], "0")
        self.assertEqual(rows["SWAP"]["a.GT"], "1")

    def test_explicit_assembly_and_complement_policies(self):
        self.prepare()
        self.assertIn("reverse", self.compare(allow=False))
        self.assertIn("duplicate", self.compare("--assembly", "b=hs1"))
        self.assertIn("assembly", self.compare("--assembly", "extra=hg38"))
        self.assertIn("key-mode", self.compare("--key-mode", "locusid"))
        self.assertIn("unique", self.compare("--duplicate-policy", "collapse-identical"))
        self.compare("--id-regex", "^SWAP$", allow=False, ok=True)

    def test_no_silent_shrinking_of_requested_or_expected_panel(self):
        self.prepare()
        (self.root / "expected").write_text("MISSING\tderived\n")
        self.assertIn("excluded", self.compare("--expected-states", "expected"))
        self.assertIn("outside", self.compare("--id-list", "ids"))
        self.assertIn("no verified", self.compare("--id-regex", "^MISSING$"))

    def test_stale_crosswalk_or_invalid_resource_bindings(self):
        self.prepare()
        original = self.table.read_text()
        self.table.write_text(original.replace("SWAP", "FAKE"))
        self.assertIn("binding", self.compare())
        self.table.write_text(original)
        path = crosswalk.companion(self.table)
        data = json.loads(path.read_text())
        del data["inputs"]["ref_hg38"]
        path.write_text(json.dumps(data))
        self.assertIn("resource", self.compare())

    def test_no_unbound_or_substituted_catalogue(self):
        self.prepare()
        (self.root / "b.provenance.json").unlink()
        self.assertIn("provenance required", self.compare())
        self.resolve("hg38", "b")
        self.assertIn("marker source", self.compare())

    def test_all_excluded_audit_is_kept_but_cannot_be_compared(self):
        self.ids.write_text("MISSING\n")
        self.prepare()
        self.assertIn("no verified", self.compare())

    def test_force_cannot_overwrite_audit_through_hardlink(self):
        self.prepare()
        alias = self.root / "other.matrix.tsv"
        alias.hardlink_to(self.table)
        original = self.table.read_bytes()
        self.assertIn("overwrite", self.compare("--force", "--out-prefix", "other"))
        self.assertEqual(self.table.read_bytes(), original)

    def test_consumer_rechecks_even_rebound_palindromic_alleles(self):
        self.prepare()
        lines = self.table.read_text().splitlines()
        for i, line in enumerate(lines):
            if line.startswith("PAL\t"):
                lines[i] = line[:-1] + "T"
        self.table.write_text("\n".join(lines) + "\n")
        path = crosswalk.companion(self.table)
        data = json.loads(path.read_text())
        data["table"] = fingerprint(self.table)
        path.write_text(json.dumps(data))
        self.assertIn("inconsistent verified", self.compare())

    def test_definition_mismatch_even_for_nocall_rows_with_valid_table_binding(self):
        self.prepare()
        path = self.root / "b.provenance.json"
        original = json.loads(path.read_text())
        markers = self.root / "hs1.vcf"
        markers.write_text(markers.read_text().replace("chrY\t12", "chrY\t8"))
        self.resolve("hs1", "b")
        # Simulate a bad regional index/parser: correct source hash, wrong emitted coordinate.
        data = json.loads(path.read_text())
        data["marker_sources"] = original["marker_sources"]
        path.write_text(json.dumps(data))
        self.assertIn("mismatched crosswalk definition", self.compare())


if __name__ == "__main__":
    unittest.main()
