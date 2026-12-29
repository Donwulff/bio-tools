#!/usr/bin/env python3
"""Audit a requested chrY SNP panel against two marker VCFs, FASTAs and reciprocal chains."""
from __future__ import annotations

import argparse
from bisect import bisect_right
from collections import Counter, defaultdict
import csv
import gzip
import json
from pathlib import Path
import zlib

from liftover_rejects import scan_vcf
from liftover_resources import checked_reference
from marker_provenance import (DigestWriter, assert_unchanged, fingerprint, protect_outputs,
                               same_bytes, snapshot, unique_object, valid_fingerprint, write_json)
from reference_utils import fasta_format, indexed_metadata, indexed_reference


SCHEMA = "bio-tools.marker-crosswalk/v1"
PANEL_SCHEMA = "bio-tools.matched-marker-panel/v1"
BUILDS = ("hg38", "hs1")
FIELDS = ("chrom", "pos", "ref", "alt", "aa")
COLUMNS = ["id", "result", "strand", "allele_check", *(f"{b}_{f}" for b in BUILDS for f in FIELDS)]
COMPLEMENT = str.maketrans("ACGT", "TGCA")


def chain_hits(path, positions, source_length, target_length):
    """Project selected 1-based positions. Count every covering block, even off chrY."""
    positions = sorted(set(positions))
    hits = defaultdict(list)
    with path.open("rb") as handle:
        opener = gzip.open if handle.read(2) == b"\x1f\x8b" else open
    active = found = False
    with opener(path, "rt", encoding="ascii") as handle:
        for line, raw in enumerate(handle, 1):
            parts = raw.split()
            if not parts or parts[0].startswith("#"):
                continue
            error = f"{path}:{line}: invalid chain header or block"
            if not active:
                if len(parts) != 13 or parts[0] != "chain" or parts[4] != "+" or parts[9] not in ("+", "-"):
                    raise ValueError(error)
                if not all(parts[i].isdecimal() for i in (1, 3, 5, 6, 8, 10, 11, 12)):
                    raise ValueError(error)
                _, _, source, length, _, start, end, target, size, strand, query, stop, _ = parts
                length, start, end, size, query, stop = map(int, (length, start, end, size, query, stop))
                if not (0 <= start < end <= length and 0 <= query < stop <= size):
                    raise ValueError(error)
                if ((source == "chrY" and length != source_length) or
                        (target == "chrY" and size != target_length)):
                    raise ValueError(f"{path}:{line}: chrY length disagrees with FASTA; check chain direction")
                found |= source == target == "chrY"
                active = True
                continue
            if len(parts) not in (1, 3) or not all(v.isdecimal() for v in parts):
                raise ValueError(error)
            width = int(parts[0])
            if width <= 0 or start + width > end or query + width > stop:
                raise ValueError(error)
            if source == "chrY":
                # Chain offsets are zero-based, half-open, on the indicated strand.
                for i in range(bisect_right(positions, start), bisect_right(positions, start + width)):
                    pos = positions[i]
                    offset = query + pos - 1 - start
                    hits[pos].append((target, offset + 1 if strand == "+" else size - offset, strand))
            start += width
            query += width
            if len(parts) == 1:
                if start != end or query != stop:
                    raise ValueError(error)
                active = False
            else:
                dt, dq = map(int, parts[1:])
                start += dt
                query += dq
    if active or not found:
        raise ValueError(f"{path}: truncated chain or no chrY to chrY chains")
    return hits


def requested_ids(path):
    ids = set()
    with path.open(encoding="utf-8") as handle:
        for line, raw in enumerate(handle, 1):
            value = raw.strip()
            if not value or value.startswith("#"):
                continue
            if value == "." or len(value.split()) != 1 or value in ids:
                raise ValueError(f"{path}:{line}: expected one unique marker ID")
            ids.add(value)
    if not ids:
        raise ValueError("empty requested marker panel")
    return ids


def definitions(path, ids, labels=None):
    """Scan all records, independent of regional indexes. Never pick a duplicate ID."""
    rows = {}

    def collect(fields):
        chrom, pos, marker, ref, alt = fields[:5]
        if marker not in ids:
            return
        if not pos.isascii() or not pos.isdecimal():
            raise ValueError(f"{path}: invalid marker position for {marker!r}")
        if marker in rows:
            rows[marker] = None
            return
        aa = [v for v in fields[7].split(";") if v.split("=", 1)[0] == "AA"]
        ancestral = aa[0][3:] if len(aa) == 1 and aa[0].startswith("AA=") else "."
        rows[marker] = (chrom, str(int(pos)), ref, alt, ancestral)
        if labels is not None:
            labels[marker] = [v for v in fields[7].split(";") if v.startswith(("HG=", "ISOGG="))]

    scan_vcf(path, collect)
    return rows


def valid_snp(row):
    chrom, pos, ref, alt, _ = row
    return (chrom == "chrY" and pos.isascii() and pos.isdecimal() and int(pos) > 0
            and ref != alt and {ref, alt} <= set("ACGT"))


def check_alleles(left, right, strand):
    # For biallelic SNPs the unordered pair plus AA fixes the ordered AA/derived pair.
    ref, alt, aa = left[2:]
    if strand == "-":
        ref, alt, aa = (v.translate(COMPLEMENT) for v in (ref, alt, aa))
    if {ref, alt} != set(right[2:4]):
        return "contrast_mismatch"
    if aa not in (ref, alt) or right[4] not in (ref, alt):
        return "invalid_aa"
    return "match" if aa == right[4] else "ancestral_mismatch"


def assess(marker, panels, fetches, maps):
    strand = alleles = "."
    for build in BUILDS:
        if marker not in panels[build]:
            return f"absent_{build}", strand, alleles
        row = panels[build][marker]
        if row is None:
            return f"duplicate_{build}", strand, alleles
        if not valid_snp(row):
            return f"unsupported_{build}", strand, alleles
        chrom, pos, ref, _, _ = row
        if fetches[build](chrom, int(pos) - 1, int(pos)).upper() != ref:
            return f"ref_mismatch_{build}", strand, alleles
    left, right = (panels[b][marker] for b in BUILDS)
    for build, src, dest in (("hg38", left, right), ("hs1", right, left)):
        hits = maps[build].get(int(src[1]), [])
        if len(hits) != 1:
            return ("ambiguous_" if hits else "unmapped_") + build, strand, alleles
        chrom, pos, orientation = hits[0]
        if (chrom, str(pos)) != dest[:2]:
            return f"coordinate_mismatch_{build}", strand, alleles
        if strand != "." and strand != orientation:
            return "strand_mismatch", strand, alleles
        strand = orientation
        if build == "hg38":
            # Keep orientation errors visible even if the return chain also fails.
            alleles = check_alleles(left, right, strand)
    return ("verified" if alleles == "match" else "allele_mismatch"), strand, alleles


def companion(path):
    return Path(str(path) + ".provenance.json")


def recoverable(result, strand, alleles, source, target):
    """Only the exact unchanged source AA on an otherwise reciprocal reverse SNP."""
    return (result == "allele_mismatch" and strand == "-"
            and alleles in ("invalid_aa", "ancestral_mismatch")
            and source[4] in source[2:4] and target[4] == source[4])


def audit(path, ids, panels, fetches, maps, *, collect=False):
    counts = Counter()
    keep, correct = set(), set()
    with DigestWriter(path) as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow(COLUMNS)
        for marker in sorted(ids):
            result, strand, alleles = assess(marker, panels, fetches, maps)
            counts[result] += 1
            left, right = (panels[b].get(marker) or ["."] * len(FIELDS) for b in BUILDS)
            writer.writerow([marker, result, strand, alleles, *left, *right])
            if collect:
                if result == "verified":
                    keep.add(marker)
                elif recoverable(result, strand, alleles, left, right):
                    correct.add(marker)
                    keep.add(marker)
    return {"table": out.description(), "counts": dict(counts)}, keep, correct


def panel_files(prefix):
    return {key: Path(f"{prefix}.{suffix}") for key, suffix in (
        ("hg38", "hg38.vcf"), ("hs1", "hs1.vcf"), ("ids", "ids"), ("audit", "crosswalk.tsv"))}


def write_catalogue(path, length, rows, labels):
    """Sites only. Both branches use the same source labels for ranking."""
    with DigestWriter(path) as out:
        out.write("##fileformat=VCFv4.2\n")
        out.write(f"##contig=<ID=chrY,length={length}>\n")
        for tag in ("AA", "HG", "ISOGG"):
            out.write(f'##INFO=<ID={tag},Number=1,Type=String,Description="Marker {tag}">\n')
        out.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        for marker in sorted(rows, key=lambda m: (int(rows[m][1]), m)):
            chrom, pos, ref, alt, aa = rows[marker]
            info = ";".join(["AA=" + aa, *labels[marker]])
            out.write("\t".join((chrom, pos, marker, ref, alt, ".", ".", info)) + "\n")
    return out.description()


def emit_panel(files, keep, correct, panels, labels, lengths, fetches, maps, original, before):
    if not keep:
        raise ValueError("no eligible markers for the matched panel; review the original audit")
    files["ids"].parent.mkdir(parents=True, exist_ok=True)
    with DigestWriter(files["ids"]) as out:
        for marker in sorted(keep):
            out.write(marker + "\n")
    inputs = {**original["inputs"], "id_list": out.description()}
    before[files["ids"]] = snapshot(files["ids"])
    if requested_ids(files["ids"]) != keep:
        raise ValueError("emitted panel IDs changed")
    checked = {}
    for build in BUILDS:
        rows = {m: panels[build][m] for m in keep}
        if build == "hs1":
            for m in correct:
                rows[m] = (*rows[m][:4], panels["hg38"][m][4].translate(COMPLEMENT))
        path = files[build]
        record = write_catalogue(path, lengths[build], rows, labels)
        before[path] = snapshot(path)
        # Re-read emitted bytes. The two maps cover every unchanged coordinate.
        checked[build] = definitions(path, keep)
        if checked[build] != rows or not same_bytes(record, fingerprint(path)):
            raise ValueError(f"emitted {build} panel does not match intended definitions")
        inputs["markers_" + build] = record
    result, _, _ = audit(files["audit"], keep, checked, fetches, maps)
    if result["counts"] != {"verified": len(keep)}:
        raise ValueError("matched panel failed the second crosswalk audit")
    derivation = {"schema": PANEL_SCHEMA, "original": original,
                  "corrected_hs1_aa": sorted(correct), "label_source": "hg38"}
    for path, state in before.items():
        assert_unchanged(path, state)
    write_json(companion(files["audit"]), {
        "schema": SCHEMA, "inputs": inputs, "derivation": derivation, **result,
    })
    print(f"Matched panel: {len(keep)} verified, including {len(correct)} corrected hs1 AA")


def build(args):
    refs = {b: checked_reference(getattr(args, "ref_" + b), args.allow_extended_ref) for b in BUILDS}
    chains = {"hg38": args.chain_hg38_to_hs1, "hs1": args.chain_hs1_to_hg38}
    markers = {b: getattr(args, "markers_" + b) for b in BUILDS}
    inputs = {"id_list": args.id_list}
    for b in BUILDS:
        inputs["markers_" + b] = markers[b]
        inputs["chain_from_" + b] = chains[b]
        inputs["ref_" + b] = refs[b]
        inputs["fai_" + b] = Path(str(refs[b]) + ".fai")
        if fasta_format(refs[b]) == "bgzf":
            inputs["gzi_" + b] = Path(str(refs[b]) + ".gzi")
    outputs = [args.out, companion(args.out)]
    if args.panel_prefix:
        files = panel_files(args.panel_prefix)
        outputs.extend([*files.values(), companion(files["audit"])])
        for b in BUILDS:
            # The resolver auto-discovers regional indexes. Never use a stale one.
            outputs.extend(Path(str(files[b]) + ext) for ext in (".tbi", ".csi"))
    protect_outputs(outputs, inputs.values())
    for path in outputs:
        if path.exists() or path.is_symlink():
            raise ValueError(f"use fresh crosswalk output paths: {path}")
    before = {p: snapshot(p) for p in inputs.values()}
    ids = requested_ids(args.id_list)
    labels = {} if args.panel_prefix else None
    panels = {b: definitions(markers[b], ids, labels if b == "hg38" else None) for b in BUILDS}
    lengths = {}
    for b in BUILDS:
        entries = indexed_metadata(refs[b])
        if "chrY" not in entries:
            raise ValueError(f"missing chrY in {refs[b]}")
        lengths[b] = entries["chrY"].length
    maps = {}
    for b, other in (BUILDS, BUILDS[::-1]):
        positions = [int(row[1]) for row in panels[b].values() if row and row[0] == "chrY"]
        maps[b] = chain_hits(chains[b], positions, lengths[b], lengths[other])
    bindings = {k: fingerprint(p) for k, p in inputs.items()}
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with (
        indexed_reference(refs["hg38"]) as hg38,
        indexed_reference(refs["hs1"]) as hs1,
    ):
        fetches = {"hg38": hg38, "hs1": hs1}
        report, keep, correct = audit(args.out, ids, panels, fetches, maps, collect=bool(args.panel_prefix))
        for path, state in before.items():
            assert_unchanged(path, state)
        original = {"schema": SCHEMA, "inputs": bindings, **report}
        write_json(companion(args.out), original)
        print(f"Verified {report['counts'].get('verified', 0)}/{len(ids)} requested IDs. Audit: {args.out}")
        if args.panel_prefix:
            emit_panel(files, keep, correct, panels, labels, lengths, fetches, maps, original, before)


def validate_bindings(data):
    if not isinstance(data, dict) or data.get("schema") != SCHEMA or not valid_fingerprint(data.get("table")):
        raise ValueError("invalid crosswalk schema or table binding")
    inputs = data.get("inputs")
    required = {"id_list"} | {prefix + b for b in BUILDS for prefix in ("markers_", "chain_from_", "ref_", "fai_")}
    if not isinstance(inputs, dict) or not required <= inputs.keys() or not all(map(valid_fingerprint, inputs.values())):
        raise ValueError("invalid crosswalk resource bindings")
    counts = data.get("counts")
    if not isinstance(counts, dict) or any(type(n) is not int or n < 0 for n in counts.values()):
        raise ValueError("invalid crosswalk counts")


def validate_derivation(data, verified):
    derivation = data["derivation"]
    if (not isinstance(derivation, dict) or derivation.get("schema") != PANEL_SCHEMA
            or derivation.get("label_source") != "hg38"):
        raise ValueError("invalid matched panel derivation")
    original = derivation.get("original")
    validate_bindings(original)
    for key in original["inputs"].keys() | data["inputs"].keys():
        if key not in ("id_list", "markers_hg38", "markers_hs1"):
            if original["inputs"].get(key) != data["inputs"].get(key):
                raise ValueError("matched panel changed reference or chain bindings")
    corrected = derivation.get("corrected_hs1_aa")
    if (not isinstance(corrected, list) or not all(isinstance(m, str) for m in corrected)
            or corrected != sorted(set(corrected))
            or any(m not in verified or verified[m]["strand"] != "-" for m in corrected)
            or len(corrected) > original["counts"].get("allele_mismatch", 0)
            or len(verified) != original["counts"].get("verified", 0) + len(corrected)
            or data["counts"] != {"verified": len(verified)}):
        raise ValueError("inconsistent matched panel corrections or counts")


def read_crosswalk(path, table_record):
    with companion(path).open(encoding="utf-8") as handle:
        data = json.load(handle, object_pairs_hook=unique_object)
    validate_bindings(data)
    if not same_bytes(data["table"], table_record):
        raise ValueError("invalid crosswalk table binding")
    verified, seen, counts = {}, set(), Counter()
    with path.open(encoding="utf-8", newline="") as handle:
        reader = csv.reader(handle, delimiter="\t", strict=True)
        if next(reader, None) != COLUMNS:
            raise ValueError("invalid crosswalk header")
        for row in reader:
            if len(row) != len(COLUMNS) or row[0] in seen or row[0] in ("", "."):
                raise ValueError("malformed crosswalk row or duplicate ID")
            marker, result, strand, alleles = row[:4]
            seen.add(marker)
            counts[result] += 1
            if result == "verified":
                left, right = row[4:9], row[9:]
                if (strand not in ("+", "-") or not valid_snp(left) or not valid_snp(right)
                        or alleles != "match" or check_alleles(left, right, strand) != "match"):
                    raise ValueError(f"inconsistent verified crosswalk definition: {marker!r}")
                verified[marker] = {"hg38": left, "hs1": right, "strand": strand}
    if data["counts"] != dict(counts) or not verified:
        raise ValueError("crosswalk has inconsistent counts or no verified markers")
    if "derivation" in data:
        validate_derivation(data, verified)
    return verified, data


def check_dataset(name, build, resolver, rows, selected, verified, data):
    meta = resolver["resolver"]
    parser = meta.get("marker_parser")
    if (not isinstance(parser, dict) or parser.get("format") != "vcf" or
            not same_bytes(meta["marker_sources"][0], data["inputs"]["markers_" + build])):
        raise ValueError(f"{name}: resolver marker source does not match crosswalk for {build}")
    if "derivation" in data and meta["panel"]["rows"] != len(verified):
        raise ValueError(f"{name}: resolver row count differs from the matched panel")
    for marker in selected:
        row = rows.get((marker,))
        if row is None or row[:2] + row[3:6] != verified[marker][build]:
            raise ValueError(f"{name}: missing or mismatched crosswalk definition for {marker!r}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("id-list", "markers-hg38", "markers-hs1", "ref-hg38", "ref-hs1",
                 "chain-hg38-to-hs1", "chain-hs1-to-hg38", "out"):
        parser.add_argument("--" + name, type=Path, required=True)
    parser.add_argument("--allow-extended-ref", action="store_true")
    parser.add_argument("--panel-prefix", type=Path,
                        help="also emit matched sites-only VCFs, correcting retained reverse-strand source AA, and re-audit")
    args = parser.parse_args()
    try:
        build(args)
    except (OSError, EOFError, ValueError, zlib.error, csv.Error) as exc:
        parser.exit(1, f"ERROR: {exc}\n")


if __name__ == "__main__":
    main()
