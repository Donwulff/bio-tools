#!/usr/bin/env python3
"""Synthetic provenance/hash contract tests, with no reference or sample downloads."""
import csv
import gzip
import hashlib
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from marker_schema import OUTPUT_COLUMNS
from allele_depth import AD_POLICY
import marker_provenance as provenance


def row(pos="1", marker="SYNTHETIC", alt="C", status="derived"):
    return ["chrY", pos, marker, "A", alt, "A", "G-SYNTHETIC", "G2",
            "1", "40", "10", "variant", status, ".",
            pos, "A", alt, "2,8", "2", "8", "."]


class ProvenanceTest(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory(prefix="marker-provenance-")
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        self.table = self.root / "synthetic.marker_status.tsv"
        self.table.write_text("\t".join(row()) + "\n")
        self.source = self.root / "markers.vcf"
        self.source.write_text("synthetic source bytes\n")

    def panel(self, rows):
        result = provenance.PanelHash()
        for fields in rows:
            result.add(fields)
        return result.description()

    def manifest(self):
        return {"schema": provenance.RESOLVER_SCHEMA, "status_columns": list(OUTPUT_COLUMNS),
                "allele_depth_policy": AD_POLICY,
                "status_table": provenance.fingerprint(self.table),
                "marker_sources": [provenance.fingerprint(self.source)],
                "panel": self.panel([row()])}

    def verify(self, data=None, **kwargs):
        if data is not None:
            provenance.write_json(provenance.companion_path(self.table), data)
        counts = kwargs.pop("column_counts", {len(row())})
        return provenance.verify_companion(self.table, provenance.fingerprint(self.table),
                                           self.panel([row()]), counts, **kwargs)

    def test_hash_framing_and_columns_have_a_fixed_byte_contract(self):
        header = b'["bio-tools.marker-definitions/v1",["chrom","pos","id","ref","alt","aa","hg","isogg"]]\n'
        body = b'["chrY","1","SYNTHETIC","A","C","A","G-SYNTHETIC","G2"]\n'
        self.assertEqual(self.panel([row()])["ordered_sha256"], hashlib.sha256(header + body).hexdigest())

    def test_state_depth_and_reason_do_not_change_definition_hash(self):
        modified = row(status="ancestral")
        modified[8:] = ["0", "20", "3", "gvcf_block", "ancestral", "new_reason"]
        self.assertEqual(self.panel([row()]), self.panel([modified]))

    def test_every_definition_column_is_hashed(self):
        for index in range(8):
            with self.subTest(column=index):
                modified = row()
                modified[index] += "changed"
                self.assertNotEqual(self.panel([row()]), self.panel([modified]))

    def test_duplicates_and_order_are_preserved_in_emitted_panel(self):
        self.assertNotEqual(self.panel([row()]), self.panel([row(), row()]))
        other = row("2", "SECOND")
        self.assertNotEqual(self.panel([row(), other]), self.panel([other, row()]))
        self.assertEqual(provenance.selected_panel({("one",): row(), ("two",): other}),
                         provenance.selected_panel({("two",): other, ("one",): row()}))

    def test_empty_panel_is_not_an_absent_fingerprint(self):
        self.assertEqual(self.panel([])["rows"], 0)
        self.assertEqual(len(self.panel([])["ordered_sha256"]), 64)

    def test_labels_and_allele_representation_are_not_biological_equivalence(self):
        swapped = row()
        swapped[3:5] = ["C", "A"]
        self.assertNotEqual(self.panel([row()]), self.panel([swapped]))

    def test_json_framing_handles_tabs_newlines_and_unicode(self):
        special = row()
        special[2] = 'SYNTHETIC\t\n"\u00e4'
        self.assertEqual(self.panel([special]), self.panel([special.copy()]))
        self.assertNotEqual(self.panel([special]), self.panel([row()]))

    def test_invalid_definition_shape_is_not_silently_hashed(self):
        for invalid in (row()[:7], [None] + row()[1:]):
            with self.subTest(invalid=invalid), self.assertRaises(ValueError):
                self.panel([invalid])

    def test_expected_panel_is_order_independent_and_state_sensitive(self):
        expected = {"SYNTHETIC": "derived", "SECOND": "ancestral"}
        self.assertEqual(provenance.expected_panel(expected),
                         provenance.expected_panel(dict(reversed(list(expected.items())))))
        self.assertNotEqual(provenance.expected_panel(expected),
                            provenance.expected_panel({"SYNTHETIC": "ancestral", "SECOND": "ancestral"}))

    def test_raw_fingerprint_tracks_compression_headers_even_if_content_matches(self):
        paths = [self.root / "one.gz", self.root / "two.gz"]
        for index, path in enumerate(paths):
            path.write_bytes(gzip.compress(self.source.read_bytes(), mtime=index))
        self.assertEqual(gzip.decompress(paths[0].read_bytes()), gzip.decompress(paths[1].read_bytes()))
        self.assertNotEqual(provenance.fingerprint(paths[0])["sha256"],
                            provenance.fingerprint(paths[1])["sha256"])

    def test_snapshot_change_is_rejected(self):
        before = provenance.snapshot(self.source)
        self.source.write_text("changed source\n")
        with self.assertRaisesRegex(ValueError, "changed"):
            provenance.assert_unchanged(self.source, before)

    def test_csv_writer_hashes_exact_output_bytes_without_a_second_read(self):
        with provenance.DigestWriter(self.table) as out:
            csv.writer(out, delimiter="\t").writerow(["synthetic", "tab\tquoted", "line\nbreak", "\u00e4"])
            with self.assertRaisesRegex(ValueError, "close"):
                out.description()
        self.assertEqual(out.description(), provenance.fingerprint(self.table))

    def test_changed_output_size_is_not_described_as_original(self):
        with provenance.DigestWriter(self.table) as out:
            out.write("synthetic\n")
        self.table.write_text("changed output with different size\n")
        with self.assertRaisesRegex(ValueError, "size changed"):
            out.description()

    def test_output_aliases_and_hardlinks_never_overwrite_inputs(self):
        for kind in ("symlink", "hardlink"):
            alias = self.root / kind
            if kind == "symlink":
                alias.symlink_to(self.source)
            else:
                import os
                os.link(self.source, alias)
            with self.assertRaisesRegex(ValueError, "overwrite"):
                provenance.protect_outputs([alias], [self.source])
        with self.assertRaisesRegex(ValueError, "overwrite"):
            provenance.protect_outputs([self.table, self.table], [])

    def test_legacy_missing_companion_is_explicit_or_required(self):
        self.assertEqual(self.verify()["state"], "missing_legacy")
        with self.assertRaisesRegex(ValueError, "required"):
            self.verify(required=True)
        self.assertIsNone(provenance.companion_path(self.root / "legacy.tsv"))

    def test_valid_companion_verifies_binding_without_reading_original_source(self):
        manifest = self.manifest()
        self.source.unlink()
        verified = self.verify(manifest)
        self.assertEqual(verified["state"], "verified_table_binding")
        self.assertEqual(verified["resolver"], manifest)

    def test_stale_call_or_definition_binding_is_rejected(self):
        manifest = self.manifest()
        self.verify(manifest)
        self.table.write_text("\t".join(row(status="ancestral")) + "\n")
        with self.assertRaisesRegex(ValueError, "status table"):
            self.verify()
        manifest["status_table"] = provenance.fingerprint(self.table)
        manifest["panel"] = self.panel([row(alt="G")])
        with self.assertRaisesRegex(ValueError, "definitions"):
            self.verify(manifest)

    def test_bad_versions_and_source_records_are_rejected(self):
        for key, value in (("schema", "future/v2"), ("marker_sources", []),
                           ("marker_sources", [{"sha256": "invalid"}]), ("status_columns", [])):
            with self.subTest(key=key):
                data = self.manifest()
                data[key] = value
                with self.assertRaises(ValueError):
                    self.verify(data)
        data = self.manifest()
        data["panel"]["rows"] = True
        with self.assertRaises(ValueError):
            self.verify(data)

    def test_duplicate_json_keys_and_malformed_companions_are_rejected(self):
        path = provenance.companion_path(self.table)
        for text in ('{"schema":"one","schema":"two"}', 'not JSON', '[]'):
            with self.subTest(text=text):
                path.write_text(text)
                with self.assertRaises(ValueError):
                    self.verify()

    def test_failed_json_publication_preserves_old_file_and_cleans_temporary(self):
        path = provenance.companion_path(self.table)
        path.write_text("previous\n")
        with patch.object(provenance.os, "replace", side_effect=OSError("synthetic failure")):
            with self.assertRaises(OSError):
                provenance.write_json(path, self.manifest())
        self.assertEqual(path.read_text(), "previous\n")
        self.assertFalse(list(self.root.glob("*.tmp")))

    def test_v1_fourteen_column_companions_remain_verifiable(self):
        from marker_schema import V1_COLUMNS
        self.table.write_text("\t".join(row()[:14]) + "\n")
        data = self.manifest()
        data["schema"] = provenance.V1_RESOLVER_SCHEMA
        data["status_columns"] = list(V1_COLUMNS)
        data.pop("allele_depth_policy")
        self.assertEqual(self.verify(data, column_counts={14})["state"], "verified_table_binding")

    def test_v2_cannot_claim_a_legacy_width_even_when_filtered_out(self):
        with self.assertRaisesRegex(ValueError, "definitions/schema"):
            self.verify(self.manifest(), column_counts={14})

    def test_v1_cannot_claim_the_new_ad_schema(self):
        data = self.manifest()
        data["schema"] = provenance.V1_RESOLVER_SCHEMA
        with self.assertRaisesRegex(ValueError, "definitions/schema"):
            self.verify(data)

    def test_v2_requires_the_known_ad_policy(self):
        for policy in (None, "future/v3"):
            with self.subTest(policy=policy):
                data = self.manifest()
                data["allele_depth_policy"] = policy
                with self.assertRaisesRegex(ValueError, "allele-depth"):
                    self.verify(data)


if __name__ == "__main__":
    unittest.main()
