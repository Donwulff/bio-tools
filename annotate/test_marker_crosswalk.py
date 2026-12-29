"""Synthetic chrY SNP crosswalk, resolver and comparison tests."""
import csv
import gzip
import json
import os
import shutil
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

import check_marker_flanks as flanks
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


class FlankTest(unittest.TestCase):
    def check(self, hg="AATTG", hs="CAATT", source=("T", "A", "T"), target=("A", "T", "A")):
        panels = {"hg38": {"M": ("chrY", "3", *source)}, "hs1": {"M": ("chrY", "3", *target)}}
        return next(flanks.audit({"M"}, panels, {"hg38": hg, "hs1": hs}, 2))

    def test_strand_from_context_even_for_palindromic_snps_and_reference_swaps(self):
        self.assertEqual(self.check()[1:4], ["supported", "-", "match"])
        self.assertEqual(self.check("AACTG", "CAGTT", ("C", "G", "C"),
                                    ("G", "C", "G"))[1:4], ["supported", "-", "match"])
        self.assertEqual(self.check(target=("A", "T", "T"))[1:4],
                         ["allele_mismatch", "-", "ancestral_mismatch"])
        self.assertEqual(self.check(hs="AAATG", target=("A", "T", "T"))[1:4],
                         ["supported", "+", "match"])

    def test_overlapping_opposite_and_symmetric_hits(self):
        counts, _ = flanks.scan("AAAAAA", {("AA", "AA")}, 2)
        self.assertEqual(counts[("AA", "AA")], 2)
        for build, seq in (("hg38", "AATTGNCANTT"), ("hs1", "CAATTNAANTG")):
            row = self.check(**{"hg" if build == "hg38" else "hs": seq})
            self.assertEqual(row[1], "multiple_hits_" + build)
            self.assertEqual(row[6 if build == "hg38" else 7], 2)
        row = self.check(hg="AATTT", hs="AAATT")
        self.assertEqual(row[1:3], ["symmetric_flanks", "."])
        self.assertEqual(row[6:], [1, 1])

    def test_no_support_for_incomplete_inconsistent_or_displaced_windows(self):
        for hs, reason in [("CAAT", "incomplete_flanks"), ("NAATT", "incomplete_flanks"),
                           ("CATTT", "ref_mismatch"), ("CCATT", "no_hit"),
                           ("CCATTNCAATT", "coordinate_mismatch")]:
            with self.subTest(hs=hs):
                self.assertEqual(self.check(hs=hs)[1:3], [reason + "_hs1", "."])


class DriverModeTest(unittest.TestCase):
    def test_requires_an_unambiguous_ranking_mode_before_resource_setup(self):
        verified = ["--verified-panel", "ids"]
        raw = ["--allow-unaudited-rankings"]
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / "ids").write_text("M1\n")
            (root / "empty").touch()
            env = os.environ.copy()
            env.pop("BIO_TOOLS_CFG", None)
            cmd = ["sh", HERE / "run_y_dual_liftover_experiment.sh", "--out-dir", "result",
                   "--sample-vcf-hs1", "sample.vcf", "--chain-hg38-to-hs1", "forward",
                   "--chain-hs1-to-hg38", "reverse"]
            for args, reason in [
                ([], "specify --verified-panel"),
                (["--markers-gff3-hg38", "sites.gff3"], "specify --verified-panel"),
                ([*verified, *raw], "cannot include"),
                ([*raw, *verified], "cannot include"),
                ([*verified, "--markers-gff3-hg38", "sites.gff3"], "cannot include"),
                ([*verified, *verified], "only once"),
                (["--verified-panel"], "nonempty ID file"),
                (["--verified-panel", "empty"], "nonempty ID file"),
            ]:
                with self.subTest(args=args):
                    run = subprocess.run([*cmd, *args], cwd=root, env=env, text=True,
                                         capture_output=True, timeout=10)
                    self.assertNotEqual(run.returncode, 0)
                    self.assertIn(reason, run.stderr)
                    self.assertFalse((root / "result").exists())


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

    def build(self, ok=True, panel=False):
        for build, rows in (("hg38", self.hg), ("hs1", self.hs)):
            records = [f"chrY\t{p}\t{m}\t{r}\t{a}\t.\tPASS\tAA={aa}" for p, m, r, a, aa in rows]
            (self.root / (build + ".vcf")).write_text("\n".join([HEADER, *records]) + "\n")
        error = self.run_tool("marker_crosswalk", "--id-list", "ids", "--markers-hg38", "hg38.vcf",
                              "--markers-hs1", "hs1.vcf", "--ref-hg38", "hg38.fa", "--ref-hs1", "hs1.fa",
                              "--chain-hg38-to-hs1", "forward", "--chain-hs1-to-hg38", "reverse",
                              "--out", self.table, *(["--panel-prefix", "matched"] if panel else []), ok=ok)
        if not ok:
            return error
        with self.table.open() as handle:
            return {r["id"]: r for r in csv.DictReader(handle, delimiter="\t")}

    def resolve(self, build, name, matched=False):
        call = "1\t.\tA\tG\t.\tPASS\t.\tGT:DP\t1:10" if build == "hg38" else "3\t.\tG\tA\t.\tPASS\t.\tGT:DP\t0:10"
        (self.root / "sample.vcf").write_text(HEADER + "\tFORMAT\tSYNTHETIC\nchrY\t" + call + "\n")
        catalogue = ("matched." if matched else "") + build + ".vcf"
        self.run_tool("y_haplo_from_markers", "-i", "sample.vcf", "--markers", catalogue, "-o", name)

    def prepare(self):
        self.build()
        self.resolve("hg38", "a")
        self.resolve("hs1", "b")

    def compare(self, *extra, ok=False, allow=True, prefix="comparison"):
        error = self.run_tool("compare_marker_status_sets", "--input", "a=a.marker_status.tsv",
                              "--input", "b=b.marker_status.tsv", "--out-prefix", prefix,
                              "--key-mode", "id", "--crosswalk", self.table,
                              "--assembly", "a=hg38", "--assembly", "b=hs1",
                              *(["--allow-reverse-complement"] if allow else []), *extra, ok=ok)
        if not ok:
            self.assertFalse(list(self.root.glob(prefix + ".*")))
        return error

    def stale_aa(self):
        self.hs[2:] = [(11, "PAL", "A", "T", "T"), (12, "REV", "C", "T", "G")]

    def test_flank_cli_independent_of_chains_binds_inputs_and_preserves_audit(self):
        args = ["check_marker_flanks", "--id-list", "ids", "--out", self.table]
        self.ids.write_text("MISSING\nPAL\nDUP\n")
        for build, sequence, ref, alt in [("hg38", "aattg", "T", "A"), ("hs1", "caatt", "A", "T")]:
            fasta = self.root / (build + ".fasta")
            fasta.write_text(">chrY\n" + sequence + "\n")
            pysam.faidx(str(fasta))
            vcf = self.root / (build + ".vcf")
            line = f"chrY\t3\tPAL\t{ref}\t{alt}\t.\tPASS\tAA={ref}\n"
            vcf.write_text(HEADER + "\n" + line + line.replace("PAL", "DUP") * 2)
            args.extend(["--ref-" + build, fasta, "--markers-" + build, vcf])
        self.assertIn("positive", self.run_tool(*args, "--width", "0", ok=False))
        self.run_tool(*args, "--width", "2")
        with self.table.open() as handle:
            rows = list(csv.DictReader(handle, delimiter="\t"))
        self.assertEqual([(r["id"], r["result"], r["strand"]) for r in rows],
                         [("DUP", "duplicate_hg38", "."), ("MISSING", "absent_hg38", "."),
                          ("PAL", "supported", "-")])
        meta = json.loads(crosswalk.companion(self.table).read_text())
        self.assertEqual(meta["width"], 2)
        self.assertEqual(meta["table"]["sha256"], fingerprint(self.table)["sha256"])
        self.assertEqual(meta["inputs"]["markers_hs1"], fingerprint(vcf))
        self.assertIn("fresh", self.run_tool(*args, ok=False))

    def test_matched_panel_corrects_retained_aa_and_reaudits_both_catalogues(self):
        self.stale_aa()
        self.hg[2] = (7, "REV", "G", "A", 'G;HG="O";ISOGG="O2"')
        rows = self.build(panel=True)
        self.assertEqual(rows["PAL"]["result"], "allele_mismatch")
        self.assertEqual(rows["REV"]["allele_check"], "invalid_aa")
        self.assertIn("AA=G", (self.root / "hs1.vcf").read_text())
        audit = self.root / "matched.crosswalk.tsv"
        verified, meta = crosswalk.read_crosswalk(audit, fingerprint(audit))
        self.assertEqual(set(verified), {"PAL", "REV", "SWAP", "ALIAS"})
        self.assertEqual(verified["PAL"]["hs1"][4], "A")
        self.assertEqual(verified["REV"]["hs1"][4], "C")
        self.assertEqual(verified["SWAP"]["hs1"][2:], ["G", "A", "A"])
        self.assertEqual(meta["derivation"]["corrected_hs1_aa"], ["PAL", "REV"])
        self.assertEqual(meta["derivation"]["original"], json.loads(crosswalk.companion(self.table).read_text()))
        for b in crosswalk.BUILDS:
            vcf = self.root / f"matched.{b}.vcf"
            self.assertIn('HG="O";ISOGG="O2"', vcf.read_text())
            self.assertEqual(fingerprint(vcf)["sha256"], meta["inputs"]["markers_" + b]["sha256"])
        self.assertEqual(crosswalk.requested_ids(self.root / "matched.ids"), set(verified))

    def test_no_correction_for_duplicate_missing_or_unrelated_aa_or_forward_conflict(self):
        self.hs[0] = (3, "SWAP", "G", "A", "G")
        self.hs[2] = (11, "PAL", "A", "T", "T;AA=T")
        self.hs[3] = (12, "REV", "C", "T", "A")
        self.hg += [(7, "MISSING", "G", "A", ".")]
        self.hs += [(12, "MISSING", "C", "T", ".")]
        self.build(panel=True)
        self.assertEqual((self.root / "matched.ids").read_text(), "ALIAS\n")

    def test_no_correction_without_reciprocity_or_matching_alleles(self):
        self.stale_aa()
        self.hs[2] = (11, "PAL", "A", "C", "T")
        self.reverse.write_text(REVERSE.replace("10 - 0 4", "10 - 1 5"))
        self.build(panel=True)
        self.assertEqual((self.root / "matched.ids").read_text(), "ALIAS\nSWAP\n")
        self.assertFalse(crosswalk.recoverable("allele_mismatch", "-", "contrast_mismatch",
                                               ("chrY", "8", "T", "A", "T"), ("chrY", "11", "A", "C", "T")))

    def test_only_corrections_can_form_a_panel(self):
        self.stale_aa()
        self.ids.write_text("REV\nPAL\n")
        self.build(panel=True)
        path = self.root / "matched.crosswalk.tsv"
        verified, _ = crosswalk.read_crosswalk(path, fingerprint(path))
        self.assertEqual(set(verified), {"REV", "PAL"})

    def test_empty_matched_panel_fails_with_original_audit_intact(self):
        self.ids.write_text("MISSING\n")
        self.assertIn("no eligible", self.build(ok=False, panel=True))
        self.assertTrue(crosswalk.companion(self.table).exists())
        self.assertFalse(list(self.root.glob("matched.*")))

    def test_panel_preflight_refuses_stale_indexes_and_output_aliases(self):
        for suffix in ("hs1.vcf.csi", "hg38.vcf.tbi", "ids", "crosswalk.tsv.provenance.json"):
            path = self.root / ("matched." + suffix)
            path.write_text("keep")
            self.assertIn("fresh", self.build(ok=False, panel=True))
            self.assertEqual(path.read_text(), "keep")
            self.assertFalse(self.table.exists())
            path.unlink()
        (self.root / "matched.hs1.vcf").symlink_to(self.forward)
        self.assertIn("overwrite", self.build(ok=False, panel=True))

    def test_panel_derivation_and_resolver_must_match(self):
        self.stale_aa()
        self.prepare_with_panel()
        self.compare(ok=True)
        self.resolve("hs1", "b")
        self.assertIn("marker source", self.compare(prefix="stale"))
        manifest = crosswalk.companion(self.table)
        data = json.loads(manifest.read_text())
        data["derivation"]["corrected_hs1_aa"] = ["PAL", "SWAP"]
        manifest.write_text(json.dumps(data))
        with self.assertRaisesRegex(ValueError, "corrections"):
            crosswalk.read_crosswalk(self.table, fingerprint(self.table))

    def prepare_with_panel(self):
        self.build(panel=True)
        self.table = self.root / "matched.crosswalk.tsv"
        self.resolve("hg38", "a", matched=True)
        self.resolve("hs1", "b", matched=True)

    def sensitivity(self, prefix="trial", ok=False, allow=True):
        return self.run_tool("y_rank_sensitivity", "--hg38", "a.marker_status.tsv",
                             "--hs1", "b.marker_status.tsv", "--crosswalk", self.table,
                             "--out-prefix", prefix,
                             *(["--allow-reverse-complement"] if allow else []), ok=ok)

    def test_sensitivity_checks_matched_inputs_and_counts_aliases(self):
        for i in (0, 1):
            self.hg[i] = (*self.hg[i][:-1], "A;HG=R1")
        self.prepare_with_panel()
        self.assertIn("--allow-reverse-complement", self.sensitivity(allow=False))
        self.sensitivity(ok=True)
        with (self.root / "trial.summary.tsv").open() as f:
            rows = {(r["assembly"], r["unit"], r["weights"]): r
                    for r in csv.DictReader(f, delimiter="\t")}
        self.assertEqual(len(rows), 12)
        for build, weight in (("hg38", 1), ("hs1", 0.5)):
            for unit, votes in (("candidate", 6), ("locus", 1)):
                for policy, w in (("default", weight), ("equal", 1)):
                    row = rows[build, unit, policy]
                    self.assertEqual(row["selected_clade"], ".")
                    self.assertEqual(row["pooled_first"], "R")
                    decision = rows[build, "path", policy]
                    self.assertEqual(decision["selected_clade"], "R")
                    self.assertEqual(decision["derived_votes"], "1")
                    self.assertEqual(decision["decision"], "resolved")
                    self.assertEqual((row["callable_rows"], row["callable_loci"]), ("2", "1"))
                    self.assertEqual(float(row["clade_score"]), votes * w)
        meta = json.loads((self.root / "trial.provenance.json").read_text())
        self.assertEqual(meta["pairwise"]["callable_unique_locus_pairs"], 1)
        for kind in ("summary", "scores"):
            self.assertEqual(meta["outputs"][kind]["sha256"],
                             fingerprint(self.root / f"trial.{kind}.tsv")["sha256"])
        self.assertIn("fresh", self.sensitivity())
        self.assertIn("overwrite", self.sensitivity(prefix="a"))
        self.resolve("hs1", "b", matched=False)
        self.assertIn("marker source", self.sensitivity(prefix="wrong"))
        self.assertFalse(list(self.root.glob("wrong.*")))

    def test_sensitivity_rejects_first_audit_stale_table_and_unequal_settings(self):
        self.prepare()
        self.assertIn("second audit", self.sensitivity())
        self.table = self.root / "again.tsv"
        self.prepare_with_panel()
        self.run_tool("y_haplo_from_markers", "-i", "sample.vcf", "--markers", "matched.hs1.vcf",
                      "--min-dp", "5", "-o", "changed")
        self.assertIn("identical resolver settings", self.run_tool(
            "y_rank_sensitivity", "--hg38", "a.marker_status.tsv", "--hs1", "changed.marker_status.tsv",
            "--crosswalk", self.table, "--allow-reverse-complement", "--out-prefix", "trial", ok=False))
        with (self.root / "a.marker_status.tsv").open("a") as out:
            out.write("\n")
        self.assertIn("resolver provenance", self.sensitivity())
        self.assertFalse(list(self.root.glob("trial.*")))

    @unittest.skipUnless(all(shutil.which(x) for x in ("bgzip", "tabix", "samtools", "bcftools")),
                         "requires bgzip, tabix, samtools and bcftools")
    def test_driver_filters_before_auto_clade_and_ranking_and_checks_native_blocks(self):
        from test_liftover_batch import FAKE_JAVA

        # Identity backend. The requested but unmapped R marker would tie in
        # auto-clade selection if the driver ranked the raw table.
        fake = self.root / "picard"
        fake.write_text(f"#!{sys.executable}\n" + FAKE_JAVA)
        fake.chmod(0o755)
        env = dict(os.environ, PATH=str(self.root) + os.pathsep + os.environ["PATH"],
                   TEST_CALLS=str(self.root / "calls"), TEST_SAMTOOLS=shutil.which("samtools"),
                   TEST_MODE="success", YMARKERS_GFF3_OUT="unused.gff3", PICARD_JAVA_OPTS="",
                   YPATH_CLADE_PREFIX="J")
        env.pop("BIO_TOOLS_CFG", None)
        (self.root / "unused.gff3").write_text(
            "##gff-version 3\nchrY\ttest\tsnp\t2\t2\t.\t+\t.\tID=GFF;allele_anc=C;allele_der=G;yfull_node=G\n")
        (self.root / "identity").write_text("chain 1 chrY 10 + 0 3 chrY 10 + 0 3 1\n3\n")
        self.ids.write_text("KEEP\nALIAS\nLOW\nDROP\n")
        header = HEADER.replace("#CHROM", "##contig=<ID=chrY,length=10>\n#CHROM")
        markers = header.replace("#CHROM", '##INFO=<ID=AA,Number=1,Type=String,Description="AA">\n'
                                 '##INFO=<ID=HG,Number=1,Type=String,Description="HG">\n#CHROM')
        (self.root / "sites.vcf").write_text(markers + "\n"
            "chrY\t2\tKEEP\tC\tG\t.\tPASS\tAA=C;HG=G\n"
            "chrY\t2\tALIAS\tC\tG\t.\tPASS\tAA=C;HG=G\n"
            "chrY\t3\tLOW\tG\tA\t.\tPASS\tAA=G;HG=G\n"
            "chrY\t4\tDROP\tT\tC\t.\tPASS\tAA=T;HG=R1a2b3c4d5\n")
        pysam.tabix_compress(str(self.root / "sites.vcf"), str(self.root / "sites.vcf.gz"))
        header += "\tFORMAT\tSYNTHETIC\n"
        (self.root / "sample.vcf").write_text(header +
            "chrY\t2\t.\tC\tG\t.\tPASS\t.\tGT:DP:GQ\t1:10:30\n"
            "chrY\t3\t.\tG\tA\t.\tPASS\t.\tGT:DP:GQ\t1:2:30\n"
            "chrY\t4\t.\tT\tC\t.\tPASS\t.\tGT:DP:GQ\t1:10:30\n")
        (self.root / "blocks.vcf").write_text(header +
            "chrY\t1\t.\tA\t<NON_REF>\t.\tPASS\tEND=3\tGT:MIN_DP:GQ\t0:8:40\n")
        cmd = ["sh", HERE / "run_y_dual_liftover_experiment.sh", "--backend", "picard-cli",
               "--ref-hg38", "hg38.fa", "--ref-hs1", "hg38.fa", "--chain-hg38-to-hs1", "identity",
               "--chain-hs1-to-hg38", "identity", "--sample-vcf-hs1", "sample.vcf",
               "--sample-gvcf-hs1", "blocks.vcf", "--markers-hg38", "sites.vcf.gz",
               "--min-gq", "20", "--min-dp", "3"]
        raw = ["--allow-unaudited-rankings"]
        for name, options in (("matched run", ["--verified-panel", "ids"]), ("raw", raw),
                              ("manual", [*raw, "--clade-prefix", "I1"])):
            result = subprocess.run([*cmd, *options, "--out-dir", name], env=env, cwd=self.root,
                                    capture_output=True, text=True, timeout=40)
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertEqual("rankings use unaudited catalogues" in result.stderr, name != "matched run")
            with (self.root / name / "summary.tsv").open() as f:
                metrics = {(r["branch"], r["metric"]): r["value"]
                           for r in csv.DictReader(f, delimiter="\t")}
            selected = {"matched run": "G", "raw": ".", "manual": "."}[name]
            self.assertEqual(metrics["global", "configured_clade_prefix"],
                             "I1" if name == "manual" else "J")
            for branch in ("hs1", "hg38_lifted_sample"):
                self.assertEqual(metrics[branch, "selected_clade"], selected)
                self.assertEqual(metrics[branch, "filtered"], "1")
                self.assertEqual(metrics[branch, "ranking_decision"],
                                 {"matched run": "resolved", "raw": "tie", "manual": "manual"}[name])
            if name == "matched run":
                self.assertNotIn(("hg38_lifted_sample_gff3", "selected_clade"), metrics)
            else:
                self.assertEqual(metrics["hg38_lifted_sample_gff3", "selected_clade"],
                                 "." if name == "manual" else "G")
        out = self.root / "matched run"
        self.assertNotIn("R1a2b3c4d5", (self.root / "raw/top_paths.tsv").read_text())
        self.assertTrue((self.root / "raw/hg38_gff3.paths.tsv").exists())
        self.assertIn("unaudited", (self.root / "raw/summary.tsv").read_text())
        self.assertFalse((out / "hg38_gff3.paths.tsv").exists())
        self.assertIn("verified.crosswalk.tsv", (out / "summary.tsv").read_text())
        self.assertNotIn("R1a", (out / "top_paths.tsv").read_text())
        for b in crosswalk.BUILDS:
            ranking = (out / (b + ".paths.tsv")).read_text()
            self.assertIn("G\t1.000\t1", ranking)
            self.assertNotIn("DROP", ranking)
        with (out / "verified-comparison.matrix.tsv").open() as handle:
            rows = {r["ID"]: r for r in csv.DictReader(handle, delimiter="\t")}
        self.assertEqual(set(rows), {"KEEP", "ALIAS", "LOW"})
        for name in ("native", "lifted"):
            self.assertEqual(rows["LOW"][name + ".status"], "filtered")
        self.assertEqual(rows["KEEP"]["native_gvcf.status"], "ancestral")
        self.assertEqual(rows["KEEP"]["native_gvcf.SOURCE"], "gvcf_block")
        with (out / "verified-comparison.pairwise.tsv").open() as handle:
            pair = next(csv.DictReader(handle, delimiter="\t"))
        self.assertEqual((pair["callable_both"], pair["callable_unique_locus_pairs"]), ("2", "1"))

        # A failed audit must never retry the original catalogues for ranking.
        self.ids.write_text("DROP\n")
        failed = self.root / "no match"
        result = subprocess.run([*cmd, "--verified-panel", "ids", "--out-dir", failed],
                                env=env, cwd=self.root, capture_output=True, text=True, timeout=40)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("no eligible markers", result.stderr)
        self.assertIn("DROP", (failed / "requested.crosswalk.tsv").read_text())
        for pattern in ("*.paths.tsv", "*.clades.tsv", "top_paths.tsv", "summary.tsv"):
            self.assertFalse(list(failed.glob(pattern)), pattern)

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
