"""Synthetic source-record / Picard reject bindings, resolver and comparator CLI tests."""

import csv
import gzip
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

from liftover_backend import Backend
from liftover_rejects import lift_vcf, sidecar
from marker_provenance import fingerprint

HERE = Path(__file__).resolve().parent
HEADER = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"
MARKER = "chrY\t2\tTEST\tA\tG\t.\tPASS\tAA=A"
CALL = "chrY\t2\t.\tA\tT,G\t.\tRefCall\t.\tGT:DP\t2:7"


class RejectTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.chain = self.root / "test chain"
        self.chain.write_text("test")
        self.ref = self.root / "ref"
        self.ref.write_text("synthetic")
        self.calls = self.root / "ordinary.vcf"
        self.markers = self.root / "panel.vcf"
        self.catalogue = [MARKER, MARKER.replace("TEST", "ALIAS"),
                          MARKER.replace("2\tTEST", "3\tEMPTY")]
        self.inputs = [CALL]
        self.panel = self.root / "panel.tsv"
        self.panel.write_text("TEST\tderived\nABSENT\tancestral\n")

    def prepare(self, kind="marker", reasons=None, hash_input=True, alter=None):
        self.markers.write_text(HEADER + "\n" + "\n".join(self.catalogue) + "\n")
        self.calls.write_text(HEADER + "\tFORMAT\tFAKE\n" + "\n".join(self.inputs) + "\n")
        self.source = self.calls if kind == "sample" else self.markers
        self.reject = self.root / "reject.vcf.gz"
        accepted = self.root / "accepted.vcf.gz"
        reasons = {0: "NoTarget"} if reasons is None else reasons

        def run(argv, updates):
            lines = self.source.read_text().splitlines(keepends=True)
            good, bad = lines[:2], lines[:2]
            for i, record in enumerate(lines[2:]):
                if i not in reasons:
                    good.append(record)
                    continue
                fields = record.split("\t")
                fields[6] = reasons[i]
                if alter:
                    alter(fields)
                bad.append("\t".join(fields))
            accepted.write_bytes(gzip.compress("".join(good).encode()))
            self.reject.write_bytes(gzip.compress("".join(bad).encode()))

        backend = Backend("picard-cli", "/synthetic", None, ())
        lift_vcf(kind, backend, self.source, self.chain, self.ref, accepted, self.reject, run)
        self.manifest = sidecar(self.reject)
        self.prefix = self.root / "resolver"
        command = [sys.executable, str(HERE / "y_haplo_from_markers.py"), "-i", str(self.calls),
                   "--markers", str(self.markers), "--site-filter-mode", "pass", "-o", str(self.prefix)]
        if hash_input:
            command.append("--hash-input")
        subprocess.run(command, cwd=self.root, capture_output=True, check=True)

    def compare(self, *extra, ok=True, dataset="src"):
        cmd = [sys.executable, str(HERE / "compare_marker_status_sets.py"),
               "--input", f"src={self.prefix}.marker_status.tsv",
               "--reject-evidence", dataset, str(self.source), str(self.reject),
               "--out-prefix", "comparison", *extra]
        result = subprocess.run(cmd, cwd=self.root, text=True, capture_output=True)
        if ok:
            self.assertEqual(result.returncode, 0, result.stderr)
            return self.report("matrix")
        self.assertNotEqual(result.returncode, 0)
        self.assertFalse(list(self.root.glob("comparison.*")))
        self.assertNotIn("Traceback", result.stderr)
        return result.stderr

    def report(self, name):
        with (self.root / f"comparison.{name}.tsv").open() as handle:
            return {r["ID"]: r for r in csv.DictReader(handle, delimiter="\t")}

    def change_json(self, path, **changes):
        path.write_text(json.dumps({**json.loads(path.read_text()), **changes}))

    def test_exact_marker_not_alias_and_missing_expected_not_rejected(self):
        self.prepare()
        rows = self.compare("--key-mode", "id", "--expected-states", str(self.panel))
        self.assertEqual(rows["TEST"]["src.marker_source_reject"], "NoTarget")
        self.assertEqual(rows["ALIAS"]["src.marker_source_reject"], "no_exact_reject")
        expected = self.report("expected")
        self.assertEqual(expected["TEST"]["status"], "filtered")
        self.assertEqual(expected["TEST"]["comparison"], "unresolved")
        self.assertEqual(expected["TEST"]["source_reject"], "NoTarget")
        self.assertEqual(expected["ABSENT"]["source_reject"], "not_assessable")
        self.assertEqual(expected["ABSENT"]["status"], "missing")
        data = json.loads((self.root / "comparison.provenance.json").read_text())
        audit = data["datasets"][0]["reject_evidence"]
        self.assertEqual(audit["manifest"], fingerprint(self.manifest))
        self.assertEqual(audit["run"]["direction"], "hg38_to_hs1")

    def test_sample_uses_record_alleles_not_marker_or_filter(self):
        self.prepare("sample", {0: "RefCall;MismatchedRefAllele"})
        rows = self.compare()
        for marker in ("TEST", "ALIAS"):
            self.assertEqual(rows[marker]["src.sample_source_reject"], "RefCall;MismatchedRefAllele")
            self.assertEqual(rows[marker]["src.status"], "filtered")
        self.assertEqual(rows["EMPTY"]["src.sample_source_reject"], "not_assessable")

    def test_comparison_does_not_transfer_evidence_to_another_dataset(self):
        self.prepare()
        other = self.root / "other.tsv"
        other.write_text("")
        rows = self.compare("--input", f"other={other}", "--expected-states", str(self.panel))
        self.assertEqual(rows["TEST"]["other.status"], "missing")
        self.assertNotIn("other.marker_source_reject", rows["TEST"])
        self.assertEqual(self.report("expected")["TEST"]["source_reject"], "not_requested")

    def test_no_marker_evidence_for_gff3(self):
        self.prepare()
        self.change_json(self.prefix.with_suffix(".provenance.json"), marker_parser={"format": "gff3"})
        self.assertIn("source VCF panel", self.compare(ok=False))

    def test_force_cannot_clobber_reject_companion(self):
        self.prepare()
        original = self.manifest.read_bytes()
        error = self.compare("--out-prefix", str(self.reject), "--force", ok=False)
        self.assertIn("overwrite", error)
        self.assertEqual(self.manifest.read_bytes(), original)

    def test_different_sample_alt_order_is_not_a_match(self):
        self.inputs += [CALL.replace("T,G", "G,T")]
        self.prepare("sample", {1: "CannotLiftOver"})
        self.assertEqual(self.compare()["TEST"]["src.sample_source_reject"], "no_exact_reject")

    def test_same_id_other_locus_not_a_match(self):
        self.catalogue.append(MARKER.replace("chrY", "chrX"))
        self.prepare(reasons={3: "NoTarget"})
        self.assertEqual(self.compare()["TEST"]["src.marker_source_reject"], "no_exact_reject")

    def test_source_duplicates_even_if_only_one_rejected(self):
        self.inputs += [CALL.replace("\t.\tA", "\tOTHER\tA")]
        self.prepare("sample")
        self.assertEqual(self.compare()["TEST"]["src.sample_source_reject"], "ambiguous_duplicate")

    def test_collapsing_status_rows_cannot_resolve_source_duplicates(self):
        self.catalogue.append(MARKER)
        self.prepare()
        rows = self.compare("--duplicate-policy", "collapse-identical")
        self.assertEqual(rows["TEST"]["src.marker_source_reject"], "ambiguous_duplicate")

    def test_symbolic_alleles_withheld(self):
        self.inputs = [CALL.replace("T,G", "<DEL>")]
        self.prepare("sample")
        self.assertEqual(self.compare()["TEST"]["src.sample_source_reject"], "not_assessable")

    def test_interval_spellings_preserved(self):
        self.prepare(reasons={0: "IndelStraddlesMultipleIntevals", 1: "IndelStraddlesMultipleIntervals"})
        rows = self.compare()
        self.assertEqual(rows["TEST"]["src.marker_source_reject"], "IndelStraddlesMultipleIntevals")
        self.assertEqual(rows["ALIAS"]["src.marker_source_reject"], "IndelStraddlesMultipleIntervals")

    def test_empty_reject_set(self):
        self.prepare(reasons={})
        self.assertEqual(self.compare()["TEST"]["src.marker_source_reject"], "no_exact_reject")

    def test_unchanged_id_wrong_reject_file_fails_even_outside_filter(self):
        self.prepare()
        self.reject.write_bytes(self.reject.read_bytes() + gzip.compress(b""))
        self.assertIn("reject file", self.compare("--id-regex", "ALIAS", ok=False))

    def test_changed_source_fails(self):
        self.prepare()
        self.source.write_text(self.source.read_text().replace("AA=A", "AA=G"))
        self.assertIn("source does not match", self.compare(ok=False))

    def test_changed_reject_id_cannot_be_attributed_to_source_variant(self):
        self.prepare("sample", alter=lambda f: f.__setitem__(2, "FOREIGN"))
        self.assertIn("no corresponding source", self.compare(ok=False))

    def test_no_sample_binding(self):
        self.prepare("sample", hash_input=False)
        self.assertIn("--hash-input", self.compare(ok=False))

    def test_no_legacy_inference(self):
        self.prepare()
        self.prefix.with_suffix(".provenance.json").unlink()
        self.assertIn("verified source", self.compare(ok=False))

    def test_missing_manifest(self):
        self.prepare()
        self.manifest.unlink()
        self.assertIn("provenance.json", self.compare(ok=False))

    def test_bad_manifest(self):
        self.prepare()
        original = self.manifest.read_text()
        for change in ({"schema": "unknown"}, {"kind": "other"}, {"direction": "hs1_to_hg38"},
                       {"source": {}}, {"filter_counts": {"NoTarget": True}}, {"filter_counts": {}}):
            with self.subTest(change=change):
                self.manifest.write_text(original)
                self.change_json(self.manifest, **change)
                self.compare(ok=False)
        self.manifest.write_text('{"schema":"X","schema":"Y"}')
        self.assertIn("duplicate", self.compare(ok=False))

    def test_bad_dataset(self):
        self.prepare()
        self.assertIn("unknown or duplicate", self.compare(ok=False, dataset="unknown"))
        self.assertIn("unknown or duplicate", self.compare("--reject-evidence", "src",
                      str(self.source), str(self.reject), ok=False))

    def test_source_with_reject_tag_already_present(self):
        self.catalogue[0] = MARKER.replace("PASS", "NoTarget")
        self.prepare()
        self.assertIn("already carries", self.compare(ok=False))


if __name__ == "__main__":
    unittest.main()
