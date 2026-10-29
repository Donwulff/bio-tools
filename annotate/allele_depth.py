"""Conservative FORMAT/AD export; no DP substitution, re-genotyping or read recounting."""
from __future__ import annotations

import re
from collections.abc import Iterable
from typing import TYPE_CHECKING

from marker_schema import derived_allele

if TYPE_CHECKING:
    from y_haplo_from_markers import MarkerRow, ReferenceFetch, SampleRow


AD_POLICY = "bio-tools.ad-exact-alleles/v1"
_META_FIELD = re.compile(r'(?:^|,)([^=,]+)=("(?:[^"\\]|\\.)*"|[^,"]*)')


def format_declaration(line: str):
    """Read FORMAT metadata attributes, respecting commas/escapes inside quoted descriptions."""
    text = line.rstrip("\r\n")
    if not text.startswith("##FORMAT=<") or not text.endswith(">"):
        return None
    body = text[len("##FORMAT=<"):-1]
    result = {}
    end = 0
    for match in _META_FIELD.finditer(body):
        if match.start() != end or match[1] in result:
            return None
        result[match[1]] = match[2]
        end = match.end()
    return result if end == len(body) else None


def ad_definition_from_header(lines: Iterable[str]):
    """Check the original header, before regional tools can rewrite/deduplicate it."""
    definition = "missing_ad_definition"
    seen = False
    invalid = False
    for line in lines:
        if not line.startswith("##"):
            break
        declaration = format_declaration(line)
        if line.startswith("##FORMAT=") and (declaration is None or
                not all(key in declaration for key in ("ID", "Number", "Type"))):
            # Ambiguous metadata can hide a duplicate AD ID. Keep this sticky.
            invalid = True
        if declaration is not None and declaration.get("ID") == "AD":
            if seen:
                definition = "duplicate_ad_definition"
            else:
                definition = ("." if declaration.get("Number") == "R" and declaration.get("Type") == "Integer"
                              else "unsupported_ad_definition")
            seen = True
    return "invalid_format_definition" if invalid else definition


def project_ad(marker: MarkerRow, sample: SampleRow | None, *, reference: ReferenceFetch | None = None):
    """Return sample context, raw AD, exact ancestral/derived components and a reason.

    A dot means unavailable, not zero. Counts remain descriptive even for a
    filtered/ambiguous genotype; this routine never changes classification.
    """
    if sample is None:
        return ["."] * 6 + ["missing_record"]
    context = [str(sample.pos), sample.ref, sample.alt, sample.ad]

    def unavailable(reason):
        return context + [".", ".", reason]

    if sample.is_block:
        return unavailable("gvcf_block")
    if marker.chrom != sample.chrom or marker.pos != sample.pos:
        return unavailable("different_locus")
    if sample.ad in ("", "."):
        return unavailable("missing_ad")
    if sample.ad_definition != ".":
        return unavailable(sample.ad_definition)

    alleles = [sample.ref] + ([] if sample.alt == "." else sample.alt.split(","))
    values = sample.ad.split(",")
    if len(values) != len(alleles):
        return unavailable("invalid_ad_length")
    if any(v != "." and not re.fullmatch(r"[0-9]+", v) for v in values):
        return unavailable("invalid_ad_value")
    alleles = [v.upper() for v in alleles]
    if len(set(alleles)) != len(alleles):
        return unavailable("duplicate_sample_alleles")
    anc = marker.aa.upper()
    der = derived_allele(marker.ref.upper(), marker.alt.upper(), anc, marker.der.upper())
    if anc == der or not all(re.fullmatch(r"[ACGT]+", v) for v in (anc, der)):
        return unavailable("unknown_marker_alleles")
    if len(anc) == len(der) == 1:
        if len(sample.ref) != 1:
            return unavailable("allele_representation_mismatch")
    elif sample.ref.upper() not in {anc, der} or anc not in alleles or der not in alleles:
        # Matching a single anchor string across different indel spans is not
        # evidence for that marker's complete haplotype. No implicit normalization.
        return unavailable("allele_representation_mismatch")

    if reference is not None:
        try:
            if reference(sample.chrom, sample.pos - 1, sample.pos - 1 + len(sample.ref)).upper() != sample.ref.upper():
                return unavailable("reference_mismatch")
        except (KeyError, OSError, ValueError):
            return unavailable("reference_unavailable")

    by_allele = dict(zip(alleles, values))
    reasons = ["partial_ad"] if "." in values else []
    for name, allele in (("ancestral", anc), ("derived", der)):
        if allele not in by_allele:
            reasons.append(f"{name}_allele_absent")
    return context + [by_allele.get(anc, "."), by_allele.get(der, "."), ";".join(reasons) or "."]
