#!/usr/bin/env python3
"""Synthetic comparator regressions. Run this file directly; no sample inputs."""
from __future__ import annotations

import csv
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

from marker_schema import AD_COLUMNS, OUTPUT_COLUMNS, V1_COLUMNS
from allele_depth import AD_POLICY
from marker_provenance import PanelHash, RESOLVER_SCHEMA, V1_RESOLVER_SCHEMA, companion_path, fingerprint, write_json

HERE = Path(__file__).resolve().parent


def row(pos=1, marker="SYNTHETIC1", status="derived", ref="A", alt="C", aa="A", reason="."):
    return ["chrY", str(pos), marker, ref, alt, aa, "G-SYNTHETIC", "G2",
            "1" if status == "derived" else "0", "40", "10", "variant", status, reason]


class ComparatorTest(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory(prefix="marker-comparator-test-")
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        self.a, self.b = self.root / "a.tsv", self.root / "b.tsv"
        self.out = self.root / "comparison"
        self.write(self.a, [row()])
        self.write(self.b, [row()])

    @staticmethod
    def write(path, rows):
        with path.open("w", newline="") as fh:
            csv.writer(fh, delimiter="\t").writerows(rows)

    def run_cli(self, *args, ok=True, inputs=None):
        cmd = [sys.executable, str(HERE / "compare_marker_status_sets.py")]
        for name, path in inputs or [("a", self.a), ("b", self.b)]:
            cmd.extend(["--input", f"{name}={path}"])
        cmd.extend(["--out-prefix", str(self.out), *args])
        result = subprocess.run(cmd, text=True, capture_output=True, cwd=self.root)
        if ok:
            self.assertEqual(result.returncode, 0, result.stderr)
        else:
            self.assertNotEqual(result.returncode, 0)
        return result

    def report(self, suffix):
        with Path(f"{self.out}.{suffix}.tsv").open() as fh:
            return list(csv.DictReader(fh, delimiter="\t"))

    def assert_no_reports(self):
        self.assertFalse(list(self.root.glob("comparison.*.tsv")))
        self.assertFalse(Path(f"{self.out}.provenance.json").exists())

    def provenance(self):
        return json.loads(Path(f"{self.out}.provenance.json").read_text())

    def verified_inputs(self, rows_a=None, rows_b=None):
        self.a, self.b = self.root / "a.marker_status.tsv", self.root / "b.marker_status.tsv"
        source = self.root / "synthetic-catalogue.txt"
        source.write_text("synthetic catalogue bytes, not biological data\n")
        for path, rows in ((self.a, rows_a or [row()]), (self.b, rows_b or [row()])):
            self.write(path, rows)
            panel = PanelHash()
            for fields in rows:
                panel.add(fields)
            extended = len(rows[0]) == len(OUTPUT_COLUMNS)
            write_json(companion_path(path), {"schema": RESOLVER_SCHEMA if extended else V1_RESOLVER_SCHEMA,
                "status_columns": list(OUTPUT_COLUMNS if extended else V1_COLUMNS),
                "allele_depth_policy": AD_POLICY if extended else None, "status_table": fingerprint(path),
                "marker_sources": [fingerprint(source)], "panel": panel.description()})

    def test_comparison_provenance_marks_legacy_and_binds_every_report(self):
        self.run_cli()
        metadata = self.provenance()
        self.assertEqual(metadata["schema"], "bio-tools.marker-comparison/v2")
        self.assertEqual(metadata["datasets"][0]["status_table"], fingerprint(self.a))
        self.assertEqual({r["resolver_provenance"]["state"] for r in metadata["datasets"]}, {"missing_legacy"})
        for kind, record in metadata["reports"].items():
            self.assertEqual(record, fingerprint(Path(f"{self.out}.{kind}.tsv")))

    def test_resolver_binding_is_verified_before_comparison(self):
        self.verified_inputs()
        self.run_cli("--require-provenance")
        metadata = self.provenance()
        self.assertEqual({r["resolver_provenance"]["state"] for r in metadata["datasets"]}, {"verified_table_binding"})
        self.assertTrue(metadata["selection"]["require_provenance"])

    def test_require_provenance_never_silently_accepts_legacy_tables(self):
        result = self.run_cli("--require-provenance", ok=False)
        self.assertIn("provenance required", result.stderr)
        self.assert_no_reports()

    def test_stale_resolver_sidecar_is_rejected_even_when_changed_row_is_filtered_out(self):
        self.verified_inputs()
        self.write(self.a, [row(status="ancestral")])
        result = self.run_cli("--id-regex", "^NOT_SELECTED$", ok=False)
        self.assertIn("does not match", result.stderr)
        self.assert_no_reports()

    def test_malformed_present_companion_is_not_treated_as_legacy(self):
        self.verified_inputs()
        companion_path(self.a).write_text("malformed JSON\n")
        self.run_cli(ok=False)
        self.assert_no_reports()

    def test_selected_panel_hash_ignores_calls_and_input_order_but_not_definitions(self):
        first, second = row(), row(2, "SECOND")
        self.verified_inputs([first, second], [row(2, "SECOND", "ancestral"), row(status="ancestral")])
        self.run_cli("--require-provenance")
        a, b = self.provenance()["datasets"]
        self.assertEqual(a["selected_panel"], b["selected_panel"])
        self.assertNotEqual(a["status_table"]["sha256"], b["status_table"]["sha256"])
        self.assertNotEqual(a["resolver_provenance"]["resolver"]["panel"],
                            b["resolver_provenance"]["resolver"]["panel"])

    def test_filter_and_expected_state_sources_are_hashed_with_relative_paths(self):
        ids = self.root / "ids.txt"
        ids.write_text("SYNTHETIC1\n")
        expected = self.root / "expected.tsv"
        expected.write_text("id\tstatus\nSYNTHETIC1\tderived\n")
        self.write(self.a, [row(), row(2, "NOT_SELECTED")])
        self.run_cli("--id-list", "./ids.txt", "--id-regex", "^SYNTHETIC", "--expected-states", "./expected.tsv")
        metadata = self.provenance()
        self.assertEqual(metadata["selection"]["id_list"]["sha256"], fingerprint(ids)["sha256"])
        self.assertEqual(metadata["selection"]["id_regex"], "^SYNTHETIC")
        self.assertEqual(metadata["expected_states"]["file"]["sha256"], fingerprint(expected)["sha256"])
        self.assertEqual(metadata["expected_states"]["panel"]["rows"], 1)
        self.assertEqual(metadata["datasets"][0]["selected_panel"]["rows"], 1)
        self.assertIn("expected", metadata["reports"])

    def test_force_never_overwrites_input_provenance(self):
        self.verified_inputs()
        original = companion_path(self.a).read_bytes()
        self.out = self.root / "a"
        self.run_cli("--force", ok=False)
        self.assertEqual(companion_path(self.a).read_bytes(), original)
        self.assertFalse(Path(f"{self.out}.matrix.tsv").exists())

    def test_missing_input_companion_name_is_reserved_against_comparison_manifest(self):
        renamed = self.root / "a.marker_status.tsv"
        self.a.rename(renamed)
        self.a = renamed
        self.out = self.root / "a"
        self.run_cli(ok=False)
        self.assertFalse(companion_path(self.a).exists())
        self.assertFalse(Path(f"{self.out}.matrix.tsv").exists())

    def test_force_never_overwrites_input_via_report_hardlink(self):
        import os
        os.link(self.a, Path(f"{self.out}.pairwise.tsv"))
        original = self.a.read_bytes()
        self.run_cli("--force", ok=False)
        self.assertEqual(self.a.read_bytes(), original)
        self.assertFalse(Path(f"{self.out}.matrix.tsv").exists())

    def test_existing_comparison_manifest_is_guarded_even_without_tsvs(self):
        path = Path(f"{self.out}.provenance.json")
        path.write_text("previous manifest\n")
        self.run_cli(ok=False)
        self.assertEqual(path.read_text(), "previous manifest\n")
        self.assertFalse(Path(f"{self.out}.matrix.tsv").exists())
        self.run_cli("--force")
        self.assertEqual(self.provenance()["schema"], "bio-tools.marker-comparison/v2")

    def test_real_resolver_outputs_have_automatically_accepted_companions(self):
        self.resolve_inputs()
        self.run_cli("--require-provenance")
        self.assertEqual(self.report("pairwise")[0]["callable_same"], "1")

    def test_quoted_marker_labels_pass_producer_consumer_binding(self):
        self.resolve_inputs('AA=A;HG="G-SYNTHETIC";ISOGG="G2"')
        self.run_cli("--require-provenance")
        self.assertEqual(self.report("pairwise")[0]["callable_same"], "1")
        self.assertEqual(self.report("matrix")[0]["a.HG"], '"G-SYNTHETIC"')

    def resolve_inputs(self, info="AA=A"):
        source = self.root / "markers.vcf"
        source.write_text("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
                          f"chrY\t1\tSYNTHETIC1\tA\tC\t.\t.\t{info}\n")
        calls = self.root / "calls.vcf"
        calls.write_text("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSYNTHETIC\n"
                         "chrY\t1\t.\tA\tC\t40\tPASS\t.\tGT:GQ:DP\t1:40:10\n")
        self.a, self.b = self.root / "a.marker_status.tsv", self.root / "b.marker_status.tsv"
        for prefix in (self.root / "a", self.root / "b"):
            result = subprocess.run([sys.executable, str(HERE / "y_haplo_from_markers.py"),
                "-i", str(calls), "--markers", str(source), "-o", str(prefix)],
                capture_output=True, text=True, cwd=self.root)
            self.assertEqual(result.returncode, 0, result.stderr)

    def test_conflicting_duplicate_rejected_before_output(self):
        self.write(self.a, [row(), row(status="ancestral")])
        result = self.run_cli(ok=False)
        self.assertIn("duplicate", result.stderr.lower())
        self.assert_no_reports()

    def test_identical_duplicate_requires_explicit_policy(self):
        self.write(self.a, [row(), row()])
        self.run_cli(ok=False)
        result = self.run_cli("--duplicate-policy", "collapse-identical")
        self.assertIn("collapsed", result.stderr.lower())
        self.assertEqual(self.report("pairwise")[0]["callable_both"], "1")

    def test_conflicting_duplicate_never_collapsed(self):
        self.write(self.a, [row(), row(status="ancestral")])
        self.run_cli("--duplicate-policy", "collapse-identical", ok=False)
        self.assert_no_reports()

    def test_duplicate_dataset_names_are_rejected(self):
        result = self.run_cli(inputs=[("same", self.a), ("same", self.b)], ok=False)
        self.assertIn("dataset", result.stderr.lower())
        self.assert_no_reports()

    def test_empty_dataset_path_is_rejected(self):
        self.run_cli(inputs=[("a", ""), ("b", self.b)], ok=False)

    def test_incompatible_alleles_rejected_even_when_statuses_agree(self):
        self.write(self.b, [row(alt="G")])
        result = self.run_cli(ok=False)
        self.assertIn("allele", result.stderr.lower())
        self.assert_no_reports()

    def test_ref_alt_swap_with_same_ancestral_derived_alleles_is_compatible(self):
        self.write(self.b, [row(ref="C", alt="A", aa="A")])
        self.run_cli()
        self.assertEqual(self.report("pairwise")[0]["callable_same"], "1")

    def test_complement_requires_explicit_cross_assembly_option(self):
        self.write(self.b, [row(pos=8, ref="T", alt="G", aa="T")])
        self.run_cli("--key-mode", "id", ok=False)
        self.run_cli("--key-mode", "id", "--allow-reverse-complement")
        self.assertEqual(self.report("pairwise")[0]["reverse_complemented_keys"], "1")

    def test_reverse_complement_option_not_allowed_for_same_locus_keys(self):
        self.run_cli("--allow-reverse-complement", ok=False)

    def test_same_id_at_multiple_positions_rejected_in_id_mode(self):
        self.write(self.a, [row(), row(pos=2)])
        self.run_cli("--key-mode", "id", ok=False)

    def test_anonymous_id_rejected_in_id_mode(self):
        self.write(self.a, [row(marker=".")])
        self.run_cli("--key-mode", "id", ok=False)

    def test_conflicting_alias_calls_at_same_locus_are_rejected(self):
        self.write(self.a, [row(), row(marker="SYNTHETIC_ALIAS", status="ancestral")])
        self.run_cli(ok=False)
        self.assert_no_reports()

    def test_aliases_do_not_inflate_unique_locus_count(self):
        rows = [row(), row(marker="SYNTHETIC_ALIAS")]
        self.write(self.a, rows)
        self.write(self.b, rows)
        self.run_cli()
        report = self.report("pairwise")[0]
        self.assertEqual(report["callable_both"], "2")
        self.assertEqual(report["callable_unique_locus_pairs"], "1")

    def test_callable_denominator_excludes_matching_nocalls(self):
        common = [row(i, f"SYNTHETIC{i}", "nocall") for i in range(1, 4)]
        self.write(self.a, common + [row(4, "SYNTHETIC4")])
        self.write(self.b, common + [row(4, "SYNTHETIC4", "ancestral")])
        self.run_cli()
        report = self.report("pairwise")[0]
        self.assertEqual(report["same_status"], "3")
        self.assertEqual(report["callable_both"], "1")
        self.assertEqual(report["callable_different"], "1")
        self.assertEqual(report["callable_agreement_pct"], "0.000000")

    def test_zero_callable_denominator_is_na(self):
        self.write(self.a, [row(status="filtered", reason="low_gq")])
        self.write(self.b, [row(status="nocall", reason="missing_gt")])
        self.run_cli()
        self.assertEqual(self.report("pairwise")[0]["callable_agreement_pct"], "NA")
        self.assertEqual(self.report("matrix")[0]["a.reason"], "low_gq")

    def test_third_dataset_missing_pairs_do_not_inflate_callability(self):
        third = self.root / "c.tsv"
        self.write(third, [row(2, "SYNTHETIC2")])
        self.run_cli(inputs=[("a", self.a), ("b", self.b), ("c", third)])
        report = self.report("pairwise")[0]
        self.assertEqual(report["keys_global_union"], "2")
        self.assertEqual(report["keys_pair_union"], "1")
        self.assertEqual(report["callable_both"], "1")

    def test_malformed_rows_are_not_silently_skipped(self):
        self.write(self.a, [["chrY", "1", "SYNTHETIC1"]])
        self.run_cli(ok=False)
        self.assert_no_reports()

    def test_invalid_positions_and_states_are_rejected(self):
        for bad in (row(pos=0), row(pos="bad"), row(status="typo")):
            with self.subTest(bad=bad):
                self.write(self.a, [bad])
                self.run_cli(ok=False)

    def test_comment_header_and_legacy_13_columns_are_supported(self):
        self.write(self.a, [["# comment"],
                           ["CHROM", "POS", "ID", "REF", "ALT", "AA", "HG", "ISOGG", "GT", "GQ", "DP", "SOURCE", "STATUS"],
                           row()[:13]])
        self.run_cli()
        self.assertEqual(self.report("pairwise")[0]["callable_same"], "1")

    def test_output_prefix_suffix_is_not_lost(self):
        self.out = self.root / "run.version1"
        self.run_cli()
        self.assertTrue(Path(f"{self.out}.matrix.tsv").exists())
        self.assertFalse((self.root / "run.matrix.tsv").exists())

    def test_existing_output_refused_unless_force(self):
        self.run_cli()
        self.run_cli(ok=False)
        self.run_cli("--force")

    def test_expected_panel_includes_missing_and_filtered_markers(self):
        expected = self.root / "expected.tsv"
        expected.write_text("id\tstatus\nSYNTHETIC1\tderived\nSYNTHETIC2\tancestral\nSYNTHETIC3\tderived\n")
        self.write(self.a, [row(), row(2, "SYNTHETIC2", "filtered", reason="low_dp")])
        self.write(self.b, [row(status="ancestral")])
        self.run_cli("--expected-states", str(expected))
        details = self.report("expected")
        a = {r["ID"]: r for r in details if r["dataset"] == "a"}
        b = {r["ID"]: r for r in details if r["dataset"] == "b"}
        self.assertEqual(a["SYNTHETIC1"]["comparison"], "match")
        self.assertEqual(a["SYNTHETIC2"]["status"], "filtered")
        self.assertEqual(a["SYNTHETIC3"]["status"], "missing")
        self.assertEqual(b["SYNTHETIC1"]["comparison"], "conflict")

    def test_expected_panel_conflicts_and_excluded_ids_are_rejected(self):
        expected = self.root / "expected.tsv"
        expected.write_text("SYNTHETIC1\tderived\nSYNTHETIC1\tancestral\n")
        self.run_cli("--expected-states", str(expected), ok=False)
        expected.write_text("SYNTHETIC1\tderived\n")
        self.run_cli("--expected-states", str(expected), "--id-regex", "^NOT_INCLUDED$", ok=False)

    def test_expected_id_at_multiple_loci_is_not_arbitrarily_picked(self):
        expected = self.root / "expected.tsv"
        expected.write_text("SYNTHETIC1\tderived\n")
        self.write(self.a, [row(), row(pos=2)])
        self.run_cli("--expected-states", str(expected), ok=False)
        self.assert_no_reports()

    def test_callable_row_without_allele_definition_rejected(self):
        self.write(self.a, [row(aa=".")])
        self.run_cli(ok=False)
        self.assert_no_reports()

    def test_unknown_alleles_are_retained_for_noncallable_rows(self):
        self.write(self.a, [row(aa=".", status="unknown")])
        self.write(self.b, [row(aa=".", status="unknown")])
        self.run_cli()
        metrics = self.report("pairwise")[0]
        self.assertEqual(metrics["unverified_allele_keys"], "1")
        self.assertEqual(metrics["callable_both"], "0")

    def test_force_never_overwrites_input_files(self):
        self.a = self.root / "comparison.matrix.tsv"
        self.write(self.a, [row()])
        before = self.a.read_bytes()
        self.run_cli("--force", ok=False)
        self.assertEqual(self.a.read_bytes(), before)

    def test_output_directory_collision_detected_before_writing(self):
        Path(f"{self.out}.summary.tsv").mkdir()
        self.run_cli("--force", ok=False)
        self.assertFalse(Path(f"{self.out}.matrix.tsv").exists())

    def test_old_expected_report_cannot_silently_survive_partial_rerun(self):
        expected = self.root / "expected.tsv"
        expected.write_text("SYNTHETIC1\tderived\n")
        self.run_cli("--expected-states", str(expected))
        self.run_cli("--force", ok=False)

    def test_mixed_v1_v2_verified_tables_export_ad_without_dp_substitution(self):
        fields = ["1", "A", "C", "2,8", "2", "8", "."]
        self.verified_inputs([row() + fields], [row()])
        self.run_cli("--require-provenance")
        matrix = self.report("matrix")[0]
        self.assertEqual([matrix[f"a.{name}"] for name in AD_COLUMNS], fields)
        self.assertEqual([matrix[f"b.{name}"] for name in AD_COLUMNS], ["."] * 6 + ["not_exported_legacy"])
        self.assertEqual(self.report("pairwise")[0]["callable_same"], "1")

    def test_expected_report_preserves_filtered_depth_and_missingness(self):
        expected = self.root / "expected.tsv"
        expected.write_text("SYNTHETIC1\tderived\nSECOND\tancestral\n")
        fields = ["1", "A", "C", "2,8", "2", "8", "."]
        self.write(self.a, [row(status="filtered", reason="low_gq") + fields])
        self.run_cli("--expected-states", str(expected))
        rows = self.report("expected")
        a = {r["ID"]: r for r in rows if r["dataset"] == "a"}
        self.assertEqual(a["SYNTHETIC1"]["comparison"], "unresolved")
        self.assertEqual(a["SYNTHETIC1"]["ad_derived"], "8")
        self.assertEqual(a["SYNTHETIC1"]["reason"], "low_gq")
        self.assertEqual(a["SECOND"]["ad_derived"], ".")
        self.assertEqual(a["SECOND"]["ad_reason"], "missing_marker")

    def test_complement_permission_does_not_reorder_native_ad_vectors(self):
        self.write(self.a, [row() + ["1", "A", "C", "2,8", "2", "8", "."]])
        self.write(self.b, [row(pos=8, ref="T", alt="G", aa="T") + ["8", "G", "T", "8,2", "2", "8", "."]])
        self.run_cli("--key-mode", "id", "--allow-reverse-complement")
        matrix = self.report("matrix")[0]
        self.assertEqual((matrix["a.ad"], matrix["b.ad"]), ("2,8", "8,2"))
        self.assertEqual((matrix["a.ad_derived"], matrix["b.ad_derived"]), ("8", "8"))

    def test_invalid_mapped_depth_is_not_silently_exported(self):
        self.write(self.a, [row() + ["1", "A", "C", "2,8", "-2", "8", "."]])
        self.run_cli("--id-regex", "^NOT_SELECTED$", ok=False)
        self.assert_no_reports()

    def test_unknown_extra_columns_are_not_guessed_to_be_ad(self):
        self.write(self.a, [row() + ["not AD"]])
        self.run_cli()
        self.assertEqual(self.report("matrix")[0]["a.ad"], ".")
        self.assertEqual(self.report("matrix")[0]["a.ad_reason"], "unrecognized_extension")

    def test_schema_width_mismatch_is_rejected_before_filtered_comparison(self):
        self.verified_inputs([row() + ["1", "A", "C", "2,8", "2", "8", "."]], [row()])
        path = companion_path(self.a)
        data = json.loads(path.read_text())
        data["schema"] = V1_RESOLVER_SCHEMA
        data["status_columns"] = list(V1_COLUMNS)
        write_json(path, data)
        self.run_cli("--id-regex", "^NOT_SELECTED$", ok=False)
        self.assert_no_reports()


if __name__ == "__main__":
    unittest.main()
