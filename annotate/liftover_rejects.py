"""Bind Picard reject files to a run and match evidence in source coordinates only."""

import argparse
from collections import Counter
import gzip
import json
import os
from pathlib import Path
import re
import subprocess
import zlib

from liftover_backend import Backend
from marker_provenance import (assert_unchanged, fingerprint, protect_outputs, snapshot,
                               unique_object, valid_fingerprint, write_json)


SCHEMA = "bio-tools.liftover-rejects/v1"
DIRECTIONS = {"marker": "hg38_to_hs1", "sample": "hs1_to_hg38"}
FILTERS = {"NoTarget", "MismatchedRefAllele", "CannotLiftOver",
           "IndelStraddlesMultipleIntevals", "IndelStraddlesMultipleIntervals"}


class VcfError(ValueError):
    pass


def check_destination(path):
    if path.is_symlink() or (path.exists() and
                            (not path.is_dir() or any(path.iterdir()))):
        raise VcfError(f"output directory must be new or empty (no overwrite): {path}")


def scan_vcf(path, visit=None):
    """Structural scan; Picard validates remaining VCF semantics inside staging.

    Sniff compression rather than trusting suffixes. Reading gzip to EOF also
    checks its checksum/trailer; no truncation tolerance is enabled.
    """
    with path.open("rb") as raw:
        compressed = raw.read(2) == b"\x1f\x8b"
    opener = gzip.open if compressed else open
    columns = None
    count = 0
    with opener(path, "rt", encoding="utf-8") as handle:
        for lineno, line in enumerate(handle, 1):
            line = line.rstrip("\r\n")
            if lineno == 1 and not line.startswith("##fileformat=VCFv4."):
                raise VcfError(f"{path}: missing VCFv4 fileformat header")
            if line.startswith("##") and columns is None:
                continue
            if line.startswith("#CHROM\t") and columns is None:
                columns = line.split("\t")
                fixed = ["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO"]
                if columns[:8] != fixed or (len(columns) != 8 and
                        (len(columns) < 10 or columns[8] != "FORMAT")):
                    raise VcfError(f"{path}:{lineno}: malformed VCF columns")
                samples = columns[9:]
                if len(set(samples)) != len(samples) or any(not s for s in samples):
                    raise VcfError(f"{path}:{lineno}: empty or duplicate sample names")
                continue
            if columns is None or line.startswith("#"):
                raise VcfError(f"{path}:{lineno}: misplaced/missing VCF header")
            fields = line.split("\t")
            if len(fields) != len(columns):
                raise VcfError(f"{path}:{lineno}: record/header column count differs")
            try:
                pos = int(fields[1])
                if pos < 1 or not all(fields[i] for i in (0, 3, 4)):
                    raise ValueError()
                ends = [v[4:] for v in fields[7].split(";") if v.startswith("END=")]
                if len(ends) > 1 or (ends and int(ends[0]) < pos):
                    raise ValueError()
            except ValueError as exc:
                raise VcfError(f"{path}:{lineno}: invalid POS/REF/ALT/END") from exc
            if {"<NON_REF>", "<*>"}.intersection(fields[4].split(",")) or (
                    fields[4] == "." and ends):
                raise VcfError(
                    f"{path}:{lineno}: unsupported gVCF/reference-confidence record; "
                    "Picard does not provide validated block conversion. Use an ordinary "
                    "variant VCF, or query the native gVCF with lifted markers instead."
                )
            if visit is not None:
                visit(fields)
            count += 1
    if columns is None:
        raise VcfError(f"{path}: missing #CHROM header")
    return {"records": count, "samples": columns[9:]}


def sidecar(rejected):
    return Path(str(rejected) + ".provenance.json")


def reject_filter(fields):
    # HTSJDK's filter() adds to existing site filters (e.g. RefCall).
    tags = fields[6].split(";")
    if (len(set(tags)) != len(tags) or {"", ".", "PASS"}.intersection(tags)
            or not FILTERS.intersection(tags)):
        raise VcfError(f"unrecognized Picard reject FILTER: {fields[6]!r}")
    return fields[6]


def lift_vcf(kind, backend, source, chain, ref, lifted, rejected, run, source_info=None):
    """Run one conversion. Keep the reject binding next to its VCF across staging renames."""
    manifest = sidecar(rejected)
    protect_outputs([lifted, rejected, manifest], [source, chain, ref])
    for path in (lifted, rejected, manifest):
        if path.exists() or path.is_symlink():
            raise VcfError(f"use fresh liftover output paths: {path}")
    before = {p: snapshot(p) for p in (source, chain, ref)}
    if source_info is None:
        source_info = scan_vcf(source)
    argv, updates = backend.invocation("LiftoverVcf", ["--INPUT", source, "--OUTPUT", lifted,
        "--CHAIN", chain, "--REFERENCE_SEQUENCE", ref, "--REJECT", rejected,
        "--RECOVER_SWAPPED_REF_ALT", "true", "--WARN_ON_MISSING_CONTIG", "true"])
    run(argv, updates)
    if snapshot(source) != before[source]:
        raise VcfError(f"input changed during this run: {source}")
    before.update({p: snapshot(p) for p in (lifted, rejected)})
    reasons = Counter()

    def count(fields):
        reasons[reject_filter(fields)] += 1

    accepted = scan_vcf(lifted)
    rejects = scan_vcf(rejected, count)
    if not accepted["samples"] == rejects["samples"] == source_info["samples"]:
        raise VcfError("output sample names/order changed")
    if accepted["records"] + rejects["records"] != source_info["records"]:
        raise VcfError(f"record conservation failed for {source.name}")
    data = {"schema": SCHEMA, "kind": kind, "direction": DIRECTIONS[kind],
            "backend": backend.metadata(), "reference_path": str(ref),
            "chain": fingerprint(chain), "filter_counts": dict(reasons)}
    for key, path, info in (("source", source, source_info), ("accepted", lifted, accepted),
                            ("rejected", rejected, rejects)):
        record = fingerprint(path)
        if key != "source":
            record["path"] = path.name
        data[key] = {**record, "records": info["records"]}
    for path, state in before.items():
        assert_unchanged(path, state)
    write_json(manifest, data)
    return accepted, rejects


def _same_bytes(record, actual):
    return valid_fingerprint(record) and all(record[k] == actual[k] for k in ("size_bytes", "sha256"))


def _key(kind, chrom, pos, vid, ref, alt):
    # Sample status has no VCF ID column for the variant itself. Require
    # uniqueness in the source, even across records with different VCF IDs.
    if not re.fullmatch("[ACGT]+", ref) or not re.fullmatch("[ACGT]+(,[ACGT]+)*", alt):
        return None
    alleles = [ref, *alt.split(",")]
    if len(set(alleles)) != len(alleles):
        return None
    return (chrom, pos, vid if kind == "marker" else None, ref, alt)


def row_key(kind, row):
    if kind == "marker":
        return _key(kind, *row[:5])
    if row[11] != "variant" or row[14] != row[1]:
        return None
    return _key(kind, row[0], row[14], None, row[15], row[16])


def _record_key(kind, fields):
    return _key(kind, fields[0], str(int(fields[1])), *fields[2:5])


def read_evidence(source, rejected, resolver, rows, key_mode):
    """Check all bindings, then match only source-side rows, never target absences."""
    manifest = sidecar(rejected)
    with manifest.open(encoding="utf-8") as handle:
        data = json.load(handle, object_pairs_hook=unique_object)
    if not isinstance(data, dict) or data.get("schema") != SCHEMA:
        raise ValueError("unsupported reject provenance schema")
    kind = data.get("kind")
    if kind not in ("marker", "sample") or data.get("direction") != DIRECTIONS[kind]:
        raise ValueError("invalid liftover kind or direction")
    if resolver["state"] != "verified_table_binding":
        raise ValueError("reject evidence requires verified source status provenance")
    meta = resolver["resolver"]
    if kind == "marker":
        parser = meta.get("marker_parser")
        if not isinstance(parser, dict) or parser.get("format") != "vcf":
            raise ValueError("marker rejects require the source VCF panel, not GFF3")
        binding = meta["marker_sources"][0]
    else:
        binding = meta.get("input", {})
        if (not isinstance(binding, dict) or binding.get("content_hashed") is not True
                or "sample_pos" not in meta["status_columns"]):
            raise ValueError("sample rejects require a V2 source table resolved with --hash-input")
    for key in ("source", "accepted", "rejected"):
        info = data.get(key)
        if not valid_fingerprint(info) or type(info.get("records")) is not int or info["records"] < 0:
            raise ValueError(f"invalid {key} VCF binding")
    if not valid_fingerprint(data.get("chain")) or (
            data["accepted"]["records"] + data["rejected"]["records"] != data["source"]["records"]):
        raise ValueError("invalid liftover chain binding or record conservation")
    if not _same_bytes(binding, data["source"]) or not _same_bytes(data["source"], fingerprint(source)):
        raise ValueError("liftover source does not match resolver and run bindings")
    if not _same_bytes(data["rejected"], fingerprint(rejected)):
        raise ValueError("reject file does not match run binding")

    # Retain only selected keys with a reject. The source scan rules out
    # partial losses among duplicate records and verifies the literal VCF ID.
    # Reuse the comparator index for large marker panels instead of copying
    # millions of marker keys. Sample VCF IDs are unrelated to marker IDs.
    selected = ({row_key(kind, row) for row in rows.values() if row[11] == "variant"}
                if kind == "sample" else None)
    hits = {}
    counts = Counter()

    def collect(fields):
        reason = reject_filter(fields)
        counts[reason] += 1
        key = _record_key(kind, fields)
        if key is None:
            return
        if kind == "marker":
            lookup = (key[2],) if key_mode == "id" else key[:3]
            row = rows.get(lookup)
            if not row or row_key(kind, row) != key:
                return
        elif key not in selected:
            return
        hits.setdefault(key, []).append((fields[2], reason))

    rejected_info = scan_vcf(rejected, collect)
    if (rejected_info["records"] != data["rejected"]["records"] or
            data.get("filter_counts") != dict(counts) or
            any(type(n) is not int for n in data["filter_counts"].values())):
        raise ValueError("reject counts do not match provenance")
    multiplicity = Counter()
    found = Counter()

    def check(fields):
        key = _record_key(kind, fields)
        if key in hits:
            multiplicity[key] += 1
            found[key, fields[2]] += 1
            if FILTERS.intersection(fields[6].split(";")):
                raise ValueError("source already carries a Picard rejection tag at a matched record")

    source_info = scan_vcf(source, check)
    if (source_info["records"] != data["source"]["records"] or
            source_info["samples"] != rejected_info["samples"]):
        raise ValueError("source and reject VCF counts or samples do not match provenance")
    evidence = {}
    for key, records in hits.items():
        for vid, _ in records:
            found[key, vid] -= 1
            if found[key, vid] < 0:
                raise ValueError("reject has no corresponding source record")
        evidence[key] = records[0][1] if multiplicity[key] == 1 else "ambiguous_duplicate"
    return {"manifest": fingerprint(manifest), "run": data}, evidence


def describe_match(evidence, row):
    kind, matches = evidence
    key = row_key(kind, row) if row else None
    return matches.get(key, "no_exact_reject") if key else "not_assessable"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    actions = parser.add_subparsers(dest="action", required=True)
    actions.add_parser("prepare-directory").add_argument("out", type=Path)
    lift = actions.add_parser("lift")
    lift.add_argument("--spec", required=True)
    lift.add_argument("kind", choices=DIRECTIONS)
    for name in ("source", "chain", "ref", "lifted", "rejected"):
        lift.add_argument(name, type=Path)
    args = parser.parse_args()

    def run(argv, updates):
        # The dual driver already supervises this process group.
        subprocess.run(argv, env={**os.environ, **updates}, check=True)

    try:
        if args.action == "prepare-directory":
            check_destination(args.out)
            args.out.mkdir(parents=True, exist_ok=True)
            return
        lift_vcf(args.kind, Backend.from_metadata(json.loads(args.spec)), args.source,
                 args.chain, args.ref, args.lifted, args.rejected, run)
    except (OSError, EOFError, ValueError, zlib.error, subprocess.CalledProcessError) as exc:
        parser.exit(1, f"ERROR: {exc}\n")


if __name__ == "__main__":
    main()
