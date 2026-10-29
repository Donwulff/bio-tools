"""Shared marker-status table contract and ancestral/derived allele resolution."""
from __future__ import annotations


import re


V1_COLUMNS = ("chrom", "pos", "id", "ref", "alt", "aa", "hg", "isogg",
              "gt", "gq", "dp", "source", "status", "reason")
AD_COLUMNS = ("sample_pos", "sample_ref", "sample_alt", "ad", "ad_ancestral", "ad_derived", "ad_reason")
OUTPUT_COLUMNS = V1_COLUMNS + AD_COLUMNS
STATUSES = frozenset({"derived", "ancestral", "nocall", "ambiguous", "filtered", "other", "unknown"})
CALLABLE = frozenset({"derived", "ancestral"})


def ad_fields(row):
    """Read the reserved 21-column extension; never turn older DP into AD."""
    if row is None:
        return ["."] * 6 + ["missing_marker"]
    if len(row) != len(OUTPUT_COLUMNS):
        return ["."] * 6 + ["not_exported_legacy" if len(row) <= 14 else "unrecognized_extension"]
    fields = row[len(V1_COLUMNS):]
    if fields[0] != "." and (not re.fullmatch(r"[0-9]+", fields[0]) or int(fields[0]) < 1):
        raise ValueError("invalid sample_pos in allele-depth extension")
    if any(v != "." and not re.fullmatch(r"[0-9]+", v) for v in fields[4:6]) or not fields[6]:
        raise ValueError("invalid mapped allele depth/reason in allele-depth extension")
    return fields


def derived_allele(ref: str, alt: str, ancestral: str, derived: str = ".") -> str:
    """Use the explicit allele when available, otherwise the resolver's first-ALT rule."""
    if derived and derived != ".":
        return derived
    first_alt = alt.split(",")[0]
    if ancestral == ref:
        return first_alt
    if ancestral == first_alt:
        return ref
    return "."
