#!/usr/bin/env python3
"""
Marker-based Y haplogroup helper for both VCF and gVCF inputs.

This script streams marker rows (e.g. YBrowse/ISOGG) against sample calls and
classifies each marker as derived/ancestral/nocall/ambiguous.
"""

from __future__ import annotations

import argparse
import bisect
from collections import Counter
from contextlib import contextmanager
import csv
import gzip
import re
import shutil
import subprocess
import sys
import tempfile
from dataclasses import dataclass
from pathlib import Path
from typing import Callable, Dict, Iterator, List, Optional, Tuple

from marker_schema import OUTPUT_COLUMNS, derived_allele
from allele_depth import AD_POLICY, ad_definition_from_header, project_ad
from marker_provenance import (DigestWriter, PanelHash, RESOLVER_SCHEMA, assert_unchanged,
                               fingerprint, protect_outputs, snapshot, write_json)
from reference_utils import ReferenceError, indexed_reference


ReferenceFetch = Callable[[str, int, int], str]


@contextmanager
def open_reference(path: Optional[Path]) -> Iterator[Optional[ReferenceFetch]]:
    if path is None:
        yield None
        return
    try:
        with indexed_reference(path) as fetch:
            yield fetch
    except (ReferenceError, OSError, UnicodeError) as exc:
        raise SystemExit(f"ERROR: {exc}") from None


def is_gzip(path: Path) -> bool:
    with path.open("rb") as fh:
        return fh.read(2) == b"\x1f\x8b"


def open_text(path: Path):
    if is_gzip(path):
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return path.open("rt", encoding="utf-8", errors="replace")


def has_vcf_index(path: Path) -> bool:
    return path.with_suffix(path.suffix + ".tbi").exists() or path.with_suffix(path.suffix + ".csi").exists()


def line_stream_for_chrom(path: Path, chrom: str) -> Iterator[str]:
    """
    Stream VCF lines. Prefer indexed regional fetch via bcftools when available;
    fallback to full-file scan otherwise.
    """
    if shutil.which("bcftools") and has_vcf_index(path):
        proc = subprocess.Popen(
            ["bcftools", "view", "-r", chrom, "-Ov", str(path)],
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
        )
        assert proc.stdout is not None
        try:
            for ln in proc.stdout:
                yield ln
        finally:
            _out, err = proc.communicate()
            if proc.returncode not in (0, None):
                raise SystemExit(f"ERROR: bcftools regional fetch failed for {path}: {err.strip()}")
    else:
        with open_text(path) as fh:
            for ln in fh:
                yield ln


def parse_info(info: str) -> Dict[str, str]:
    out: Dict[str, str] = {}
    if not info or info == ".":
        return out
    for field in info.split(";"):
        if not field:
            continue
        if "=" in field:
            k, v = field.split("=", 1)
            out[k] = v
        else:
            out[field] = "1"
    return out


def parse_gff3_attrs(attr: str) -> Dict[str, str]:
    out: Dict[str, str] = {}
    if not attr or attr == ".":
        return out
    for field in attr.split(";"):
        if not field:
            continue
        if "=" in field:
            k, v = field.split("=", 1)
            out[k] = v
    return out


def site_filter_ok(filt: str, mode: str, is_block: bool = False) -> bool:
    if mode == "any":
        return True
    if mode == "pass":
        return filt == "PASS"
    if mode == "pass-or-dot":
        return filt in {"PASS", "."}
    if mode == "deepvariant":
        return filt in {"PASS", "RefCall"} or (is_block and filt == ".")
    raise ValueError(f"unknown filter mode: {mode}")


@dataclass
class MarkerRow:
    chrom: str
    pos: int
    vid: str
    ref: str
    alt: str
    aa: str
    der: str
    hg: str
    isogg: str


@dataclass
class SampleRow:
    chrom: str
    pos: int
    end: int
    filt: str
    ref: str
    alt: str
    gt: str
    gq: str
    dp: str
    is_block: bool
    ad: str = "."
    ad_definition: str = "missing_ad_definition"


def parse_gt(gt: str) -> Tuple[str, Optional[int]]:
    if gt in {"", ".", "./.", ".|."}:
        return "nocall", None
    sep = "/" if "/" in gt else "|" if "|" in gt else None
    alleles = [gt] if sep is None else gt.split(sep)
    if any(a == "." for a in alleles):
        return "nocall", None
    uniq = set(alleles)
    if len(uniq) != 1:
        return "ambiguous", None
    try:
        return "ok", int(next(iter(uniq)))
    except ValueError:
        return "ambiguous", None


def is_unplaceable_label(isogg: str) -> bool:
    """True when the ISOGG field carries no usable clade position.

    ISOGG never ranked large parts of the tree, and YBrowse records that as
    "unknown" / "not listed" / "<hg> (not listed)". Anything selected *by* ISOGG
    label is therefore blind to these markers, even though FTDNA's Block Tree and
    YFull place many of them on real subclades. Surfacing them separately keeps
    that pool visible instead of silently absent.
    """
    if not isogg:
        return True
    label = isogg.strip().strip('"')
    if not label or label == ".":
        return True
    # multi-name markers carry comma-joined labels; unplaceable only if all are
    parts = [p.strip() for p in label.split(",") if p.strip()]
    if not parts:
        return True
    return all("not listed" in p or "not_listed" in p or p == "unknown" for p in parts)


def quality_failures(sample: SampleRow, min_gq: Optional[int], min_dp: Optional[int]) -> List[str]:
    reasons = []
    for name, raw, minimum in (("gq", sample.gq, min_gq), ("dp", sample.dp, min_dp)):
        if minimum is None:
            continue
        value = to_int_or_none(raw)
        if value is None:
            reasons.append(f"missing_{name}")
        elif value < minimum:
            reasons.append(f"low_{name}")
    return reasons


def classify_marker(
    marker: MarkerRow, sample: Optional[SampleRow], *,
    reference: Optional[ReferenceFetch] = None, filter_mode: str = "any",
    min_gq: Optional[int] = None, min_dp: Optional[int] = None,
) -> Tuple[str, str, str]:
    # Keep excluded evidence distinct from a missing record, before any allele call.
    if sample is None:
        return "missing", "nocall", "missing_record"
    source = "gvcf_block" if sample.is_block else "variant"
    if not site_filter_ok(sample.filt, filter_mode, sample.is_block):
        return source, "filtered", "site_filter"
    reasons = quality_failures(sample, min_gq, min_dp)
    if reasons:
        return source, "filtered", ";".join(reasons)
    state, allele_idx = parse_gt(sample.gt)
    if state == "nocall":
        return source, "nocall", "missing_gt"
    if state == "ambiguous":
        return source, "ambiguous", "mixed_gt"
    assert allele_idx is not None

    aa = marker.aa
    if not aa or aa == ".":
        return source, "unknown", "missing_ancestral"

    if sample.is_block:
        if allele_idx != 0:
            return source, "nocall", "symbolic_allele"
        if to_int_or_none(sample.dp) == 0:
            return source, "nocall", "zero_depth"
        if len(sample.ref) != 1 or len(aa) != 1 or len(marker.alt) != 1:
            return source, "nocall", "unsupported_block_marker"
        if marker.pos != sample.pos and reference is None:
            return source, "nocall", "reference_required"

    if reference is not None:
        try:
            anchor = reference(sample.chrom, sample.pos - 1, sample.pos - 1 + len(sample.ref)).upper()
            if anchor != sample.ref.upper():
                return source, "nocall", "reference_mismatch"
            called_ref = reference(marker.chrom, marker.pos - 1, marker.pos).upper() if sample.is_block else sample.ref
        except (KeyError, OSError, ValueError):
            return source, "nocall", "reference_unavailable"
    else:
        called_ref = sample.ref

    # Resolve called base from sample row. This is robust to marker REF/ALT
    # representation differences (e.g. after liftover or swapped alleles).
    sample_alts = sample.alt.split(",")
    if allele_idx == 0:
        called = called_ref
    elif 1 <= allele_idx <= len(sample_alts):
        called = sample_alts[allele_idx - 1]
    else:
        return source, "other", "invalid_allele_index"

    if called in {"*", "."} or called.startswith("<"):
        return source, "nocall", "symbolic_allele"
    if not called or any(base not in "ACGT" for base in called.upper()):
        return source, "nocall", "noncanonical_base"

    if called == aa:
        return source, "ancestral", "."

    der = derived_allele(marker.ref, marker.alt, aa, marker.der)

    if der and der != "." and called == der:
        return source, "derived", "."
    return source, "other", "unrecognized_allele"


def marker_rows_vcf(path: Path, chrom: str = "chrY") -> Iterator[MarkerRow]:
    for line in line_stream_for_chrom(path, chrom):
        if not line or line[0] == "#":
            continue
        cols = line.rstrip("\n").split("\t")
        if len(cols) < 8:
            continue
        if cols[0] != chrom:
            continue
        info = parse_info(cols[7])
        yield MarkerRow(
            chrom=cols[0],
            pos=int(cols[1]),
            vid=cols[2],
            ref=cols[3],
            alt=cols[4],
            aa=info.get("AA", "."),
            der=".",
            hg=info.get("HG", "."),
            isogg=info.get("ISOGG", "."),
        )


def marker_rows_gff3(path: Path, chrom: str = "chrY") -> Iterator[MarkerRow]:
    seen: set[Tuple[int, str]] = set()
    with open_text(path) as fh:
        for line in fh:
            if not line or line[0] == "#":
                continue
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 9:
                continue
            if cols[0] != chrom:
                continue
            ftype = cols[2].lower()
            if ftype not in {"snp", "point"}:
                continue
            start = cols[3]
            end = cols[4]
            if start != end:
                continue
            attrs = parse_gff3_attrs(cols[8])
            vid = attrs.get("ID") or attrs.get("Name") or "."
            aa = attrs.get("allele_anc", ".")
            der = attrs.get("allele_der", ".")
            # Prefer YFull node when available for finer terminal naming.
            yfull = attrs.get("yfull_node", ".")
            hg = yfull if (yfull and yfull != "." and yfull.lower() != "not") else attrs.get("ycc_haplogroup", ".")
            isogg = attrs.get("isogg_haplogroup", ".")
            key = (int(start), vid)
            # GFF exports can contain duplicate marker rows; keep first occurrence.
            if key in seen:
                continue
            seen.add(key)
            yield MarkerRow(
                chrom=chrom,
                pos=int(start),
                vid=vid,
                ref=aa if aa and aa != "." else ".",
                alt=der if der and der != "." else ".",
                aa=aa if aa else ".",
                der=der if der else ".",
                hg=hg if hg else ".",
                isogg=isogg if isogg else ".",
            )


def marker_format(path: Path) -> str:
    name = path.name.lower()
    return "gff3" if name.endswith((".gff3", ".gff3.gz", ".gff", ".gff.gz")) else "vcf"


def marker_rows(path: Path, chrom: str = "chrY") -> Iterator[MarkerRow]:
    if marker_format(path) == "gff3":
        yield from marker_rows_gff3(path, chrom=chrom)
        return
    yield from marker_rows_vcf(path, chrom=chrom)


def sample_rows(path: Path, sample_name: Optional[str], chrom: str = "chrY") -> Iterator[SampleRow]:
    sample_idx: Optional[int] = None
    fmt_idx = 8
    with open_text(path) as header:
        ad_definition = ad_definition_from_header(header)
    for line in line_stream_for_chrom(path, chrom):
        if line.startswith("##"):
            continue
        if line.startswith("#CHROM"):
            hdr = line.rstrip("\n").split("\t")
            if len(hdr) > 9:
                samples = hdr[9:]
                if sample_name:
                    if sample_name not in samples:
                        raise SystemExit(f"ERROR: sample '{sample_name}' not found in {path}")
                    sample_idx = 9 + samples.index(sample_name)
                else:
                    sample_idx = 9
            else:
                sample_idx = None
            continue
        cols = line.rstrip("\n").split("\t")
        if len(cols) < 8 or cols[0] != chrom:
            continue
        if sample_idx is None or len(cols) <= sample_idx:
            continue
        info = parse_info(cols[7])
        fmt_keys = cols[fmt_idx].split(":") if len(cols) > fmt_idx else []
        sample_vals = cols[sample_idx].split(":")
        sm = dict(zip(fmt_keys, sample_vals))
        alt = cols[4]
        is_block = "END" in info and alt in {"<*>", "<NON_REF>", "."}
        pos = int(cols[1])
        end = int(info["END"]) if is_block else pos
        if end < pos:
            raise SystemExit(f"ERROR: reference block END precedes POS at {cols[0]}:{pos}")
        dp = sm.get("DP", ".")
        if is_block and "MIN_DP" in sm:
            dp = sm["MIN_DP"]
        yield SampleRow(
            chrom=cols[0],
            pos=int(cols[1]),
            end=end,
            filt=cols[6],
            ref=cols[3],
            alt=alt,
            gt=sm.get("GT", "."),
            gq=sm.get("GQ", "."),
            dp=dp,
            is_block=is_block,
            ad=sm.get("AD", "."),
            ad_definition="duplicate_format_ad" if fmt_keys.count("AD") > 1 else ad_definition,
        )


def pick_variant(
    rows: List[SampleRow], filter_mode: str = "any",
    min_gq: Optional[int] = None, min_dp: Optional[int] = None,
) -> Optional[SampleRow]:
    if not rows:
        return None
    # An explicit site must not disappear into a covering reference block.
    # Among tied site records prefer eligible evidence, then GT and GQ.
    non_block = [r for r in rows if not r.is_block]
    cands = non_block or rows

    def rank(row: SampleRow):
        gt_state, _ = parse_gt(row.gt)
        nonmiss = 1 if gt_state != "nocall" else 0
        gq = to_int_or_none(row.gq)
        return (site_filter_ok(row.filt, filter_mode, row.is_block),
                not quality_failures(row, min_gq, min_dp), nonmiss, gq if gq is not None else -1)

    return sorted(cands, key=rank, reverse=True)[0]


def to_int_or_none(x: str) -> Optional[int]:
    try:
        return int(x)
    except Exception:
        return None


def build_sample_lookup(
    path: Path, sample_name: Optional[str], chrom: str
) -> Tuple[Dict[int, List[SampleRow]], List[int], List[SampleRow]]:
    variants_by_pos: Dict[int, List[SampleRow]] = {}
    blocks: List[SampleRow] = []
    for row in sample_rows(path, sample_name=sample_name, chrom=chrom):
        if row.is_block:
            blocks.append(row)
        else:
            variants_by_pos.setdefault(row.pos, []).append(row)
    blocks.sort(key=lambda r: (r.pos, r.end))
    for previous, current in zip(blocks, blocks[1:]):
        if current.pos <= previous.end:
            raise SystemExit(f"ERROR: overlapping reference blocks at {chrom}:{current.pos}")
    block_starts = [b.pos for b in blocks]
    return variants_by_pos, block_starts, blocks


def sample_for_pos(
    pos: int, variants_by_pos: Dict[int, List[SampleRow]], block_starts: List[int], blocks: List[SampleRow],
    *, filter_mode: str = "any", min_gq: Optional[int] = None, min_dp: Optional[int] = None,
) -> Optional[SampleRow]:
    rows = variants_by_pos.get(pos, [])
    picked = pick_variant(rows, filter_mode, min_gq, min_dp)
    if picked is not None:
        return picked
    if not blocks:
        return None
    i = bisect.bisect_right(block_starts, pos) - 1
    if i < 0:
        return None
    b = blocks[i]
    if b.pos <= pos <= b.end:
        return b
    return None


def main() -> int:
    ap = argparse.ArgumentParser(description="Y marker status from VCF/gVCF.")
    ap.add_argument("-i", "--input", required=True, help="sample VCF/gVCF (plain or gzip)")
    ap.add_argument("--hash-input", action="store_true",
                    help="bind sample file bytes for source-side liftover reject evidence")
    ap.add_argument("--markers", required=True, help="marker VCF or GFF3 (YBrowse/ISOGG)")
    ap.add_argument("--reference", help="matching sample-assembly indexed FASTA; needed for interior gVCF block bases (requires pysam)")
    ap.add_argument("-o", "--out-prefix", required=True, help="output prefix")
    ap.add_argument("-s", "--sample", default="", help="sample name (default: first sample)")
    ap.add_argument("--chrom", default="chrY", help="target chromosome (default: chrY)")
    ap.add_argument("--site-filter-mode", default="any", choices=["any", "pass", "pass-or-dot", "deepvariant"])
    ap.add_argument("--min-gq", type=int, default=None, help="minimum GQ for every output state; failures become filtered")
    ap.add_argument("--min-dp", type=int, default=None, help="minimum DP for every output state (MIN_DP preferred for blocks)")
    ap.add_argument(
        "--bgzip-index-input",
        action="store_true",
        help="When input has no index, create temporary bgzip+tabix copy for fast regional fetch.",
    )
    args = ap.parse_args()
    if any(value is not None and value < 0 for value in (args.min_gq, args.min_dp)):
        ap.error("--min-gq and --min-dp must be nonnegative")

    in_path = Path(args.input)
    marker_path = Path(args.markers)
    if not in_path.exists():
        raise SystemExit(f"ERROR: input not found: {in_path}")
    if not marker_path.exists():
        raise SystemExit(f"ERROR: markers not found: {marker_path}")

    out_prefix = args.out_prefix
    marker_status_tsv = Path(f"{out_prefix}.marker_status.tsv")
    derived_tsv = Path(f"{out_prefix}.derived.tsv")
    unplaceable_tsv = Path(f"{out_prefix}.unplaceable_derived.tsv")
    summary_txt = Path(f"{out_prefix}.summary.txt")
    provenance_json = Path(f"{out_prefix}.provenance.json")
    source_paths = [marker_path, *[Path(str(marker_path) + suffix) for suffix in (".tbi", ".csi")
                                  if Path(str(marker_path) + suffix).exists()]]
    tracked_paths = source_paths + [in_path]
    tracked_paths += [Path(str(in_path) + suffix) for suffix in (".tbi", ".csi")
                      if Path(str(in_path) + suffix).exists()]
    if args.reference:
        reference_path = Path(args.reference)
        tracked_paths += [reference_path, *[Path(str(reference_path) + suffix)
                                           for suffix in (".fai", ".gzi")
                                           if Path(str(reference_path) + suffix).exists()]]
    protect_outputs([marker_status_tsv, derived_tsv, unplaceable_tsv, summary_txt, provenance_json],
                    tracked_paths)
    identities = [(path, snapshot(path)) for path in tracked_paths]
    marker_sources = [fingerprint(path) for path in source_paths]
    input_binding = fingerprint(in_path) if args.hash_input else {"path": str(in_path)}
    panel = PanelHash()

    temp_dir: Optional[tempfile.TemporaryDirectory[str]] = None
    sample_path_for_read = in_path
    if args.bgzip_index_input and not has_vcf_index(in_path):
        if not shutil.which("bgzip") or not shutil.which("tabix"):
            raise SystemExit("ERROR: --bgzip-index-input requires bgzip and tabix in PATH")
        temp_dir = tempfile.TemporaryDirectory(prefix="yhaplo_")
        sample_path_for_read = Path(temp_dir.name) / "sample.vcf.gz"
        # stream-convert (handles plain and gzip input)
        with sample_path_for_read.open("wb") as out_fh:
            p1 = subprocess.Popen(["bgzip", "-c"], stdin=subprocess.PIPE, stdout=out_fh)
            assert p1.stdin is not None
            src_fh = gzip.open(in_path, "rb") if is_gzip(in_path) else in_path.open("rb")
            try:
                with src_fh:
                    shutil.copyfileobj(src_fh, p1.stdin)
            finally:
                p1.stdin.close()
            rc = p1.wait()
        if rc != 0:
            raise SystemExit("ERROR: bgzip conversion failed")
        p2 = subprocess.Popen(
            ["tabix", "-f", "-p", "vcf", str(sample_path_for_read)],
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
        )
        _o2, e2 = p2.communicate()
        if p2.returncode != 0:
            raise SystemExit(f"ERROR: tabix indexing failed: {e2.strip()}")

    m_iter = marker_rows(marker_path, chrom=args.chrom)
    variants_by_pos, block_starts, blocks = build_sample_lookup(
        sample_path_for_read, sample_name=(args.sample or None), chrom=args.chrom
    )

    counts = {
        "total_markers": 0,
        "resolved_nonmiss": 0,
        "derived": 0,
        "ancestral": 0,
        "nocall": 0,
        "ambiguous": 0,
        "other": 0,
        "unknown": 0,
        "filtered": 0,
    }
    reason_counts: Counter[str] = Counter()
    isogg_counts: Dict[str, int] = {}
    deepest: Dict[str, int] = {}
    max_depth = 0
    counts["derived_unplaceable"] = 0

    with (
        open_reference(Path(args.reference) if args.reference else None) as reference,
        DigestWriter(marker_status_tsv) as m_out,
        derived_tsv.open("w", encoding="utf-8", newline="") as d_out,
        unplaceable_tsv.open("w", encoding="utf-8", newline="") as u_out,
    ):
        m_writer = csv.writer(m_out, delimiter="\t", lineterminator="\n")
        d_writer = csv.writer(d_out, delimiter="\t", lineterminator="\n")
        u_writer = csv.writer(u_out, delimiter="\t", lineterminator="\n")
        u_writer.writerow(OUTPUT_COLUMNS)
        for m in m_iter:
            counts["total_markers"] += 1
            picked = sample_for_pos(m.pos, variants_by_pos, block_starts, blocks,
                                    filter_mode=args.site_filter_mode, min_gq=args.min_gq, min_dp=args.min_dp)

            source, status, reason = classify_marker(m, picked, reference=reference,
                                                      filter_mode=args.site_filter_mode,
                                                      min_gq=args.min_gq, min_dp=args.min_dp)
            if reason != ".":
                reason_counts.update(reason.split(";"))

            gt = picked.gt if picked else "."
            gq = picked.gq if picked else "."
            dp = picked.dp if picked else "."

            fields = [m.chrom, str(m.pos), m.vid, m.ref, m.alt, m.aa, m.hg, m.isogg,
                      gt, gq, dp, source, status, reason]
            fields.extend(project_ad(m, picked, reference=reference))
            m_writer.writerow(fields)
            panel.add(fields)

            if status not in {"nocall", "filtered"}:
                counts["resolved_nonmiss"] += 1
            counts[status] = counts.get(status, 0) + 1

            if status == "derived":
                d_writer.writerow(fields)

                if is_unplaceable_label(m.isogg):
                    counts["derived_unplaceable"] += 1
                    u_writer.writerow(fields)

                isogg = m.isogg.strip('"') if m.isogg and m.isogg != "." else "(missing)"
                isogg_counts[isogg] = isogg_counts.get(isogg, 0) + 1
                hg = m.hg.strip('"')
                if hg and hg != ".":
                    d = hg.count(">") + 1
                    if d > max_depth:
                        max_depth = d
                        deepest = {hg: 1}
                    elif d == max_depth:
                        deepest[hg] = 1

    with summary_txt.open("w", encoding="utf-8") as out:
        out.write(f"Input: {in_path}\n")
        out.write(f"Markers: {marker_path}\n")
        out.write(f"Reference: {args.reference or 'none (interior blocks unresolved)'}\n")
        out.write(f"Chrom: {args.chrom}\n")
        out.write(f"FilterMode: {args.site_filter_mode}\n")
        out.write(f"MinGQ: {args.min_gq if args.min_gq is not None else 'none'}\n")
        out.write(f"MinDP: {args.min_dp if args.min_dp is not None else 'none'}\n\n")
        out.write("Counts:\n")
        for k in ["total_markers", "resolved_nonmiss", "derived", "ancestral", "nocall", "ambiguous", "other", "unknown", "filtered"]:
            out.write(f"  {k}: {counts.get(k, 0)}\n")
        out.write(
            f"  derived_unplaceable: {counts.get('derived_unplaceable', 0)}"
            "  (derived, but ISOGG label is unknown/not-listed --"
            f" see {unplaceable_tsv.name}; test these against FTDNA/YFull blocks"
            " with annotate/y_markers_pileup.py)\n"
        )
        out.write("\nResolution/filter reasons (a row may have multiple):\n")
        for reason, n in sorted(reason_counts.items()):
            out.write(f"  {reason}: {n}\n")
        out.write("\nDeepest HG candidates (derived rows only):\n")
        if max_depth == 0:
            out.write("  (none)\n")
        else:
            out.write(f"  depth={max_depth}\n")
            for h in sorted(deepest):
                out.write(f"  {h}\n")
        out.write("\nTop ISOGG labels among derived rows:\n")
        for label, n in sorted(isogg_counts.items(), key=lambda kv: (-kv[1], kv[0]))[:30]:
            out.write(f"  {n}\t{label}\n")

    for path, identity in identities:
        assert_unchanged(path, identity)
    write_json(provenance_json, {
        "schema": RESOLVER_SCHEMA,
        "scope": "marker sources, emitted definitions and status-table binding; not complete run provenance",
        "status_columns": list(OUTPUT_COLUMNS),
        "allele_depth_policy": AD_POLICY,
        "marker_sources": marker_sources,
        "marker_parser": {"format": marker_format(marker_path), "policy": "resolver/v1"},
        "panel": panel.description(),
        "status_table": m_out.description(),
        "settings": {"chrom": args.chrom, "site_filter_mode": args.site_filter_mode,
                     "min_gq": args.min_gq, "min_dp": args.min_dp},
        "input": {**input_binding, "content_hashed": args.hash_input,
                  "sample_selection": {"mode": "name", "name": args.sample} if args.sample else {"mode": "first"}},
        "reference": {"path": args.reference, "content_hashed": False},
    })

    if temp_dir is not None:
        temp_dir.cleanup()
    if reason_counts["reference_required"]:
        print(f"WARN: {reason_counts['reference_required']} interior block markers need --reference; reported as nocall.",
              file=sys.stderr)
    for reason in ("reference_mismatch", "reference_unavailable"):
        if reason_counts[reason]:
            print(f"WARN: {reason_counts[reason]} marker rows have {reason}; reported as nocall.", file=sys.stderr)
    print(
        f"Done. marker_status={marker_status_tsv} derived={derived_tsv} "
        f"unplaceable_derived={unplaceable_tsv} summary={summary_txt} provenance={provenance_json}"
    )
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except (ValueError, OSError) as exc:
        raise SystemExit(f"ERROR: {exc}") from None
