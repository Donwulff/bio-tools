#!/usr/bin/env python3
"""Check chrY SNP orientation from exact flanking sequence without using chains."""
from __future__ import annotations

import argparse
from collections import Counter
import csv
from pathlib import Path
import zlib

from liftover_resources import checked_reference
from marker_crosswalk import (BUILDS, COMPLEMENT, check_alleles, companion, definitions,
                              requested_ids, valid_snp)
from marker_provenance import (DigestWriter, assert_unchanged, fingerprint,
                               protect_outputs, snapshot, write_json)
from reference_utils import fasta_format, indexed_metadata, indexed_reference


def flanks(seq, pos, width):
    """Two strings around a 1-based position. Omit the centre from both."""
    if pos <= width or pos + width > len(seq):
        return None
    pair = seq[pos - 1 - width:pos - 1], seq[pos:pos + width]
    if set(pair[0] + pair[1]) <= set("ACGT"):
        return pair
    return None


def reverse(pair):
    return tuple(s.translate(COMPLEMENT)[::-1] for s in reversed(pair))


def scan(seq, patterns, width):
    """Count overlapping matches at every centre. Retain the position for unique hits."""
    starts = {left for left, right in patterns}
    counts, positions = Counter(), {}
    if starts:
        for i in range(len(seq) - 2 * width):
            left = seq[i:i + width]
            if left in starts:
                pos = i + width + 1
                pair = left, seq[pos:pos + width]
                if pair in patterns:
                    counts[pair] += 1
                    positions[pair] = pos
    return counts, positions


def prepare(marker, panels, sequences, width):
    for build in BUILDS:
        if marker not in panels[build]:
            return "absent_" + build
        row = panels[build][marker]
        if row is None:
            return "duplicate_" + build
        if not valid_snp(row):
            return "unsupported_" + build
        pos = int(row[1])
        seq = sequences[build]
        if seq[pos - 1:pos] != row[2]:
            return "ref_mismatch_" + build
        if not flanks(seq, pos, width):
            return "incomplete_flanks_" + build
    return None


def assess(pair, hits, source, target):
    rc = reverse(pair)
    if pair == rc:
        return "symmetric_flanks", ".", "."
    for build, row in zip(BUILDS, (source, target)):
        counts, pos = hits[build]
        total = counts[pair] + counts[rc]
        if not total:
            return "no_hit_" + build, ".", "."
        if total > 1:
            return "multiple_hits_" + build, ".", "."
        if pos.get(pair, pos.get(rc)) != int(row[1]):
            return "coordinate_mismatch_" + build, ".", "."
    strand = "+" if hits["hs1"][0][pair] else "-"
    alleles = check_alleles(source, target, strand)
    return ("supported" if alleles == "match" else "allele_mismatch"), strand, alleles


def audit(ids, panels, sequences, width):
    problems, pairs = {}, {}
    for marker in ids:
        reason = prepare(marker, panels, sequences, width)
        if reason:
            problems[marker] = reason
        else:
            pos = int(panels["hg38"][marker][1])
            pairs[marker] = flanks(sequences["hg38"], pos, width)
    patterns = set(pairs.values())
    patterns.update(reverse(pair) for pair in pairs.values())
    hits = {b: scan(sequences[b], patterns, width) for b in BUILDS}
    for marker in sorted(ids):
        rows = [panels[b].get(marker) for b in BUILDS]
        positions = [row[1] if row else "." for row in rows]
        if marker in problems:
            yield [marker, problems[marker], ".", ".", *positions, ".", "."]
            continue
        pair = pairs[marker]
        result = assess(pair, hits, *rows)
        # A symmetric pattern at one coordinate is one hit with ambiguous orientation.
        totals = [sum(hits[b][0][p] for p in {pair, reverse(pair)}) for b in BUILDS]
        yield [marker, *result, *positions, *totals]


def run(args):
    inputs = {"id_list": args.id_list}
    for b in BUILDS:
        ref = checked_reference(getattr(args, "ref_" + b), args.allow_extended_ref)
        inputs["markers_" + b] = getattr(args, "markers_" + b)
        inputs["ref_" + b] = ref
        inputs["fai_" + b] = Path(str(ref) + ".fai")
        if fasta_format(ref) == "bgzf":
            inputs["gzi_" + b] = Path(str(ref) + ".gzi")
    paths = [args.out, companion(args.out)]
    protect_outputs(paths, inputs.values())
    if any(p.exists() or p.is_symlink() for p in paths):
        raise ValueError("use fresh output paths")
    before = {p: snapshot(p) for p in inputs.values()}
    ids = requested_ids(args.id_list)
    panels = {b: definitions(inputs["markers_" + b], ids) for b in BUILDS}
    seqs = {}
    for b in BUILDS:
        ref = inputs["ref_" + b]
        entries = indexed_metadata(ref)
        if "chrY" not in entries:
            raise ValueError(f"missing chrY in {ref}")
        length = entries["chrY"].length
        with indexed_reference(ref) as fetch:
            seqs[b] = fetch("chrY", 0, length).upper()
        if len(seqs[b]) != length:
            raise ValueError(f"incomplete chrY in {ref}")
    records = {k: fingerprint(p) for k, p in inputs.items()}
    args.out.parent.mkdir(parents=True, exist_ok=True)
    counts = Counter()
    with DigestWriter(args.out) as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow(["id", "result", "strand", "allele_check", "hg38_pos", "hs1_pos",
                         "hg38_hits", "hs1_hits"])
        for row in audit(ids, panels, seqs, args.width):
            writer.writerow(row)
            counts[row[1]] += 1
    for p, identity in before.items():
        assert_unchanged(p, identity)
    write_json(paths[1], {"schema": "bio-tools.chry-flank-check/v1", "width": args.width,
                          "inputs": records, "table": out.description(), "counts": dict(counts)})
    print(f"Supported {counts['supported']}/{len(ids)} requested IDs. Audit: {args.out}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("id-list", "markers-hg38", "markers-hs1", "ref-hg38", "ref-hs1", "out"):
        parser.add_argument("--" + name, type=Path, required=True)
    parser.add_argument("--width", type=int, default=51, help="exact bases per side (default 51)")
    parser.add_argument("--allow-extended-ref", action="store_true")
    args = parser.parse_args()
    if args.width < 1:
        parser.error("--width must be positive")
    try:
        run(args)
    except (OSError, EOFError, ValueError, zlib.error, csv.Error) as exc:
        parser.exit(1, f"ERROR: {exc}\n")


if __name__ == "__main__":
    main()
