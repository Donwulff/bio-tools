#!/usr/bin/env python3
"""Synthetic allele-depth projection/CLI tests; no sample files or downloads."""
import csv
from dataclasses import replace
import importlib.util
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest

from allele_depth import format_declaration, project_ad
from marker_schema import AD_COLUMNS, OUTPUT_COLUMNS, ad_fields
from y_haplo_from_markers import MarkerRow, SampleRow, classify_marker, sample_rows


HERE = Path(__file__).resolve().parent
AD_HEADER = '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allele depths">\n'
HEADER = ('##fileformat=VCFv4.2\n##contig=<ID=chrY,length=16>\n'
          '##INFO=<ID=END,Number=1,Type=Integer,Description="End">\n'
          '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
          '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">\n'
          '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Quality">\n')
COLUMNS = '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSYNTHETIC\n'


def marker(anc="A", der="C", ref=None, alt=None):
    return MarkerRow("chrY", 1, "SYNTHETIC", ref or anc, alt or der, anc, der, "G-SYNTHETIC", "G2")


def sample(**changes):
    base = SampleRow("chrY", 1, 1, "PASS", "A", "C", "1", "40", "100", False, "2,8", ".")
    return replace(base, **changes)


class AlleleDepthTest(unittest.TestCase):
    def test_standard_ref_alt_order_and_raw_context(self):
        self.assertEqual(project_ad(marker(), sample()), ["1", "A", "C", "2,8", "2", "8", "."])

    def test_sample_ref_alt_swap_reverses_which_vector_component_is_derived(self):
        self.assertEqual(project_ad(marker(), sample(ref="C", alt="A", ad="8,2"))[4:], ["2", "8", "."])

    def test_marker_representation_swap_does_not_reverse_ancestral_roles(self):
        self.assertEqual(project_ad(marker(ref="C", alt="A"), sample())[4:], ["2", "8", "."])

    def test_multiple_alternates_use_the_matching_allele_not_first_alt(self):
        self.assertEqual(project_ad(marker(der="G"), sample(alt="C,G", ad="2,3,5"))[4:], ["2", "5", "."])

    def test_reference_can_be_neither_marker_allele_for_a_snp(self):
        self.assertEqual(project_ad(marker(), sample(ref="G", alt="A,C", ad="4,2,8"))[4:], ["2", "8", "."])

    def test_symbolic_placeholder_never_substitutes_for_a_specific_base(self):
        result = project_ad(marker(), sample(alt="G,<NON_REF>", ad="2,3,0"))
        self.assertEqual(result[4:], ["2", ".", "derived_allele_absent"])
        result = project_ad(marker(), sample(alt="C,<NON_REF>", ad="2,8,4"))
        self.assertEqual(result[4:], ["2", "8", "."])

    def test_no_alt_record_does_not_fabricate_zero_derived_support(self):
        self.assertEqual(project_ad(marker(), sample(alt=".", ad="10"))[4:], ["10", ".", "derived_allele_absent"])

    def test_true_zero_is_distinct_from_unavailable(self):
        self.assertEqual(project_ad(marker(), sample(ad="0,8"))[4:], ["0", "8", "."])
        self.assertEqual(project_ad(marker(), sample(ad=".,8"))[4:], [".", "8", "partial_ad"])

    def test_partial_vector_keeps_known_components(self):
        self.assertEqual(project_ad(marker(), sample(ad="2,."))[4:], ["2", ".", "partial_ad"])
        self.assertEqual(project_ad(marker(), sample(ad=".,."))[4:], [".", ".", "partial_ad"])

    def test_invalid_vector_values_never_become_counts(self):
        for raw in ("-1,8", "2.0,8", "2,NaN", "2,", "2, 8", "true,8", "+2,8"):
            with self.subTest(raw=raw):
                result = project_ad(marker(), sample(ad=raw))
                self.assertEqual(result[3], raw)
                self.assertEqual(result[4:], [".", ".", "invalid_ad_value"])

    def test_incorrect_cardinality_is_not_padded_or_truncated(self):
        for raw in ("8", "2,8,1"):
            with self.subTest(raw=raw):
                self.assertEqual(project_ad(marker(), sample(ad=raw))[4:], [".", ".", "invalid_ad_length"])

    def test_missing_ad_does_not_use_dp_or_genotype(self):
        self.assertEqual(project_ad(marker(), sample(ad=".", dp="999"))[4:], [".", ".", "missing_ad"])
        self.assertEqual(project_ad(marker(), None), ["."] * 6 + ["missing_record"])

    def test_block_depth_is_not_exported_as_marker_ad_even_at_anchor(self):
        for position in (1, 2):
            with self.subTest(position=position):
                result = project_ad(replace(marker(), pos=position), sample(is_block=True, end=8))
                self.assertEqual(result[:4], ["1", "A", "C", "2,8"])
                self.assertEqual(result[4:], [".", ".", "gvcf_block"])

    def test_different_locus_is_not_projected(self):
        for m in (replace(marker(), pos=2), replace(marker(), chrom="chr1")):
            self.assertEqual(project_ad(m, sample())[4:], [".", ".", "different_locus"])

    def test_unknown_or_identical_marker_alleles_are_not_a_contrast(self):
        for m in (marker(anc="."), marker(der="."), marker(anc="N"), marker(der="A")):
            self.assertEqual(project_ad(m, sample())[4:], [".", ".", "unknown_marker_alleles"])

    def test_duplicate_sample_alleles_are_ambiguous_not_summed(self):
        for s in (sample(alt="C,C", ad="2,3,5"), sample(alt="A", ad="2,8")):
            self.assertEqual(project_ad(marker(), s)[4:], [".", ".", "duplicate_sample_alleles"])

    def test_exact_indel_contrast_can_be_exported_in_either_ref_orientation(self):
        m = marker(anc="A", der="AT")
        self.assertEqual(project_ad(m, sample(alt="AT"))[4:], ["2", "8", "."])
        self.assertEqual(project_ad(m, sample(ref="AT", alt="A", ad="8,2"))[4:], ["2", "8", "."])

    def test_partial_indel_or_different_span_does_not_match_an_anchor_only(self):
        cases = [(marker(anc="AG", der="A"), sample(alt="AA")),
                 (marker(), sample(ref="AG", alt="C")),
                 (marker(anc="A", der="AT"), sample(ref="AG", alt="A,AT", ad="1,2,8"))]
        for m, s in cases:
            with self.subTest(marker=m, sample=s):
                self.assertEqual(project_ad(m, s)[4:], [".", ".", "allele_representation_mismatch"])

    def test_reference_checks_are_independent_of_filtered_or_missing_gt(self):
        for s in (sample(filt="LowQual"), sample(gt="."), sample(gt="0/1")):
            self.assertEqual(project_ad(marker(), s, reference=lambda *_: "T")[4:], [".", ".", "reference_mismatch"])
        def unavailable(*_):
            raise KeyError("missing")
        self.assertEqual(project_ad(marker(), sample(), reference=unavailable)[-1], "reference_unavailable")

    def test_counts_do_not_change_calls_or_require_ad_sum_to_equal_dp(self):
        s = sample(gt="0/1", ad="2,8", dp="100")
        before = classify_marker(marker(), s)
        self.assertEqual(project_ad(marker(), s)[4:6], ["2", "8"])
        self.assertEqual(classify_marker(marker(), s), before)
        self.assertEqual(before[1], "ambiguous")

    def test_incompatible_or_missing_declarations_withhold_mapped_counts(self):
        for reason in ("missing_ad_definition", "unsupported_ad_definition", "duplicate_ad_definition",
                       "duplicate_format_ad", "invalid_format_definition"):
            self.assertEqual(project_ad(marker(), sample(ad_definition=reason))[4:], [".", ".", reason])

    def test_format_attributes_respect_quoted_commas_and_escaped_quotes(self):
        text = '##FORMAT=<Description="text, ID=OTHER, and \\"quotes\\"",Type=Integer,ID=AD,Number=R>\n'
        self.assertEqual(format_declaration(text)["ID"], "AD")
        for raw in ('##FORMAT=<ID=AD,Number=R,Number=A,Type=Integer>',
                    '##FORMAT=<ID=AD,Description="unclosed>', '##INFO=<ID=AD,Number=R>'):
            self.assertIsNone(format_declaration(raw))

    def test_legacy_extensions_remain_unknown_not_zero(self):
        self.assertEqual(ad_fields(["."] * 14), ["."] * 6 + ["not_exported_legacy"])
        self.assertEqual(ad_fields(["."] * 15)[-1], "unrecognized_extension")
        self.assertEqual(ad_fields(None)[-1], "missing_marker")


class AlleleDepthCliTest(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory(prefix="ad-export-test-")
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        self.input = self.root / "calls.vcf"
        self.markers = self.root / "markers.vcf"
        self.markers.write_text('##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n'
                                'chrY\t1\tSYNTHETIC\tA\tC\t.\t.\tAA=A;HG=G-SYNTHETIC;ISOGG=G2\n'
                                'chrY\t2\tSECOND\tC\tA\t.\t.\tAA=C;HG=G-SYNTHETIC;ISOGG=G2\n')
        self.prefix = self.root / "result"

    def calls(self, *, ad="2,8", declaration=AD_HEADER, filt="PASS", gt="1", info=".", alt="C"):
        fields = 'GT:GQ:DP' + (':AD' if ad is not None else '')
        values = f'{gt}:40:100' + (f':{ad}' if ad is not None else '')
        self.input.write_text(HEADER + declaration + COLUMNS +
                              f'chrY\t1\t.\tA\t{alt}\t50\t{filt}\t{info}\t{fields}\t{values}\n')

    def run_cli(self, *args):
        run = subprocess.run([sys.executable, str(HERE / "y_haplo_from_markers.py"),
                              '-i', str(self.input), '--markers', str(self.markers), '-o', str(self.prefix), *args],
                             cwd=self.root, capture_output=True, text=True)
        self.assertEqual(run.returncode, 0, run.stderr)
        with Path(f'{self.prefix}.marker_status.tsv').open(newline='') as handle:
            return list(csv.reader(handle, delimiter='\t'))

    def test_default_export_appends_fields_and_keeps_original_positions(self):
        self.calls()
        rows = self.run_cli()
        self.assertEqual(len(rows[0]), len(OUTPUT_COLUMNS))
        self.assertEqual(rows[0][8:14], ['1', '40', '100', 'variant', 'derived', '.'])
        self.assertEqual(rows[0][14:], ['1', 'A', 'C', '2,8', '2', '8', '.'])
        self.assertEqual(rows[1][14:], ['.'] * 6 + ['missing_record'])
        metadata = json.loads(Path(f'{self.prefix}.provenance.json').read_text())
        self.assertEqual(metadata['schema'], 'bio-tools.marker-resolution/v2')
        self.assertEqual(metadata['status_columns'][-7:], list(AD_COLUMNS))

    def test_missing_or_unsupported_header_preserves_raw_ad_but_not_mapping(self):
        for declaration, reason in (('', 'missing_ad_definition'),
                                    (AD_HEADER.replace('Number=R', 'Number=A'), 'unsupported_ad_definition'),
                                    (AD_HEADER + AD_HEADER, 'duplicate_ad_definition')):
            with self.subTest(declaration=declaration):
                self.calls(declaration=declaration)
                self.assertEqual(self.run_cli()[0][17:], ['2,8', '.', '.', reason])

    def test_malformed_declarations_cannot_be_cleared_by_valid_ad_in_either_order(self):
        malformed = [AD_HEADER.replace('Number=R', 'Number=A,Number=R'),
                     AD_HEADER.replace('Number=R,', ''),
                     '##FORMAT=<Description="unclosed, ID=AD\n']
        for bad in malformed:
            for declaration in (AD_HEADER + bad, bad + AD_HEADER):
                with self.subTest(declaration=declaration):
                    self.calls(declaration=declaration)
                    self.assertEqual(self.run_cli()[0][17:], ['2,8', '.', '.', 'invalid_format_definition'])

    @unittest.skipUnless(importlib.util.find_spec('pysam') and shutil.which('bcftools')
                         and shutil.which('bgzip') and shutil.which('tabix'), 'indexed AD checks need pysam/htslib tools')
    def test_original_metadata_is_checked_before_regional_header_rewriting(self):
        import pysam
        plain = self.input
        cases = [(AD_HEADER + AD_HEADER.replace('Number=R', 'Number=A,Number=R'), 'invalid_format_definition'),
                 (AD_HEADER + AD_HEADER.replace('Number=R', 'Number=A'), 'duplicate_ad_definition'),
                 (AD_HEADER.replace('Number=R', 'Number=A'), 'unsupported_ad_definition')]
        for declaration, reason in cases:
            for mode in ('plain', 'indexed', 'temporary-index'):
                with self.subTest(declaration=declaration, mode=mode):
                    self.input = plain
                    self.calls(declaration=declaration)
                    args = []
                    if mode == 'indexed':
                        compressed = str(plain) + '.gz'
                        pysam.tabix_compress(str(plain), compressed, force=True)
                        pysam.tabix_index(compressed, preset='vcf', force=True)
                        self.input = Path(compressed)
                    elif mode == 'temporary-index':
                        args = ['--bgzip-index-input']
                    self.assertEqual(self.run_cli(*args)[0][17:], ['2,8', '.', '.', reason])

    def test_filtered_and_ambiguous_calls_keep_descriptive_depth(self):
        for filt, gt, flags, status in (('LowQual', '1', ['--site-filter-mode', 'pass'], 'filtered'),
                                        ('PASS', '0/1', [], 'ambiguous'), ('PASS', '.', [], 'nocall')):
            with self.subTest(status=status):
                self.calls(filt=filt, gt=gt)
                rows = self.run_cli(*flags)
                self.assertEqual(rows[0][12], status)
                self.assertEqual(rows[0][18:20], ['2', '8'])

    @unittest.skipUnless(importlib.util.find_spec('pysam'), 'indexed reference integration needs pysam')
    def test_native_reference_check_applies_to_ad_even_on_filtered_calls(self):
        import pysam
        ref = self.root / 'native.fa'
        ref.write_text('>chrY\nACGTACGTACGTACGT\n')
        pysam.faidx(str(ref))
        self.calls(filt='LowQual')
        result = self.run_cli('--reference', str(ref), '--site-filter-mode', 'pass')[0]
        self.assertEqual(result[12], 'filtered')
        self.assertEqual(result[18:21], ['2', '8', '.'])
        # Same layout, different native base; the FAI is still structurally valid.
        ref.write_text('>chrY\nTCGTACGTACGTACGT\n')
        result = self.run_cli('--reference', str(ref), '--site-filter-mode', 'pass')[0]
        self.assertEqual(result[12], 'filtered')
        self.assertEqual(result[18:21], ['.', '.', 'reference_mismatch'])

    def test_info_ad_is_not_substituted_for_format_ad(self):
        self.calls(ad=None, info='AD=2,8')
        self.assertEqual(self.run_cli()[0][17:], ['.', '.', '.', 'missing_ad'])

    def test_block_raw_context_is_visible_but_not_per_marker_support(self):
        self.calls(alt='<NON_REF>', gt='0', info='END=2')
        rows = self.run_cli()
        for row in rows:
            self.assertEqual(row[14:18], ['1', 'A', '<NON_REF>', '2,8'])
            self.assertEqual(row[18:], ['.', '.', 'gvcf_block'])

    def test_ad_only_changes_table_binding_not_definition_hash(self):
        self.calls()
        self.run_cli()
        first = json.loads(Path(f'{self.prefix}.provenance.json').read_text())
        self.calls(ad='3,7')
        self.run_cli()
        second = json.loads(Path(f'{self.prefix}.provenance.json').read_text())
        self.assertEqual(first['panel'], second['panel'])
        self.assertNotEqual(first['status_table']['sha256'], second['status_table']['sha256'])

    def test_sample_selection_does_not_read_another_samples_ad(self):
        self.calls()
        self.input.write_text(self.input.read_text().replace('\tSYNTHETIC\n', '\tSYNTHETIC\tOTHER\n')
                              .replace('\t1:40:100:2,8\n', '\t1:40:100:2,8\t0:40:100:9,1\n'))
        self.assertEqual(self.run_cli('--sample', 'OTHER')[0][17:20], ['9,1', '9', '1'])

    def test_format_key_order_and_trailing_missing_ad(self):
        self.calls()
        self.input.write_text(self.input.read_text().replace('GT:GQ:DP:AD', 'GT:AD:DP:GQ')
                              .replace('1:40:100:2,8', '1:2,8:100:40'))
        self.assertEqual(self.run_cli()[0][17:20], ['2,8', '2', '8'])
        self.calls()
        self.input.write_text(self.input.read_text().replace('1:40:100:2,8', '1:40:100'))
        self.assertEqual(self.run_cli()[0][-1], 'missing_ad')

    def test_ad_comes_from_the_chosen_record_not_a_filtered_duplicate(self):
        self.calls()
        text = self.input.read_text()
        selected = text.splitlines(keepends=True)[-1]
        filtered = selected.replace('\tPASS\t', '\tLowQual\t').replace('1:40:100:2,8', '0:99:100:100,0')
        self.input.write_text(text[:-len(selected)] + filtered + selected)
        result = self.run_cli('--site-filter-mode', 'pass')[0]
        self.assertEqual(result[12], 'derived')
        self.assertEqual(result[17:20], ['2,8', '2', '8'])

    def test_ranker_ignores_ad_extension_and_preserves_old_scores(self):
        self.calls()
        rows = self.run_cli()
        legacy = self.root / 'legacy.tsv'
        with legacy.open('w', newline='') as out:
            csv.writer(out, delimiter='\t').writerows([r[:14] for r in rows])
        outputs = []
        for table in (legacy, Path(f'{self.prefix}.marker_status.tsv')):
            output = self.root / (table.name + '.rank.tsv')
            run = subprocess.run([sys.executable, str(HERE / 'y_path_rank.py'), '--input', str(table),
                                  '--out', str(output), '--auto-clade'], capture_output=True, text=True)
            self.assertEqual(run.returncode, 0, run.stderr)
            outputs.append(output.read_bytes())
        self.assertEqual(outputs[0], outputs[1])
        self.assertGreater(len(outputs[0].splitlines()), 1)


if __name__ == '__main__':
    unittest.main()
