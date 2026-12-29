#!/usr/bin/env python3
"""Compare path selection and historical pooled scores on matched hg38 and hs1 calls."""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import csv
from dataclasses import dataclass
from itertools import groupby
from pathlib import Path
from typing import NamedTuple

from compare_marker_status_sets import compare_pair, load_rows
import marker_crosswalk as crosswalk
import y_branch_score as branch
from marker_provenance import (DigestWriter, assert_unchanged, companion_path, fingerprint,
                               protect_outputs, snapshot, verify_companion, write_json)
from marker_schema import CALLABLE
from y_path_rank import (ANCESTRAL_WEIGHT, DEAM_WEIGHT, NORMAL_WEIGHT,
                         is_deamination_transition, rank_key, row_candidates, top_level_clade)


@dataclass
class Votes:
    derived: int = 0
    ancestral: int = 0
    damage: int = 0

    def add(self, status, damage):
        if status == "derived":
            self.derived += 1
            self.damage += int(damage)
        elif status == "ancestral":
            self.ancestral += 1

    def score(self, discount):
        return (self.ancestral * ANCESTRAL_WEIGHT + self.derived * NORMAL_WEIGHT
                + self.damage * (discount - NORMAL_WEIGHT))


class Tallies:
    def __init__(self):
        self.clades = defaultdict(Votes)
        self.paths = defaultdict(lambda: defaultdict(Votes))


def tally(rows):
    """Both counting rules see all labels, including candidates with zero votes."""
    candidate, locus = Tallies(), Tallies()
    counts = Counter()

    def coordinate(row):
        return row[0], int(row[1])

    ordered = sorted(rows, key=coordinate)
    for site, group in groupby(ordered, key=coordinate):
        aliases = list(group)
        if len({tuple(row[3:6]) for row in aliases}) != 1:
            raise ValueError(f"incompatible REF/ALT/AA definitions at {site}")
        states = {row[12] for row in aliases if row[12] in CALLABLE}
        if len(states) > 1:
            raise ValueError(f"conflicting callable aliases at {site}")
        damage = is_deamination_transition(*aliases[0][3:5])
        voted = set()
        roots = set()
        for row in aliases:
            status = row[12]
            counts["callable_rows"] += int(status in CALLABLE)
            for label in row_candidates(row):
                root = top_level_clade(label)
                if not root:
                    continue
                candidate.paths[root][label].add(status, damage)
                # Retain zero-score paths, but never borrow an alias's call.
                path = locus.paths[root][label]
                if status not in CALLABLE:
                    continue
                candidate.clades[root].add(status, damage)
                if label not in voted:
                    path.add(status, damage)
                    voted.add(label)
                if root not in roots:
                    locus.clades[root].add(status, damage)
                    roots.add(root)
        counts["callable_loci"] += int(bool(states))
        counts["voting_loci"] += int(bool(roots))
        counts["multi_clade_loci"] += int(len(roots) > 1)
    return counts, {"candidate": candidate, "locus": locus}


class Rank(NamedTuple):
    label: str
    rank: int
    score: float
    derived_votes: int
    ancestral_votes: int
    score_tie_size: int
    evidence_tie_size: int

    def leader(self):
        return [self.label, f"{self.score:.3f}", self.score_tie_size, self.evidence_tie_size]


def ranking(votes, discount):
    keys = [rank_key(label, v.score(discount), v.derived, v.ancestral)
            for label, v in votes.items()]
    score_ties = Counter(k[0] for k in keys)
    evidence_ties = Counter(k[:3] for k in keys)
    for rank, key in enumerate(sorted(keys, reverse=True), 1):
        score, derived, neg_ancestral, label = key
        yield Rank(label, rank, score, derived, -neg_ancestral,
                   score_ties[score], evidence_ties[key[:3]])


CONTEXT = ["assembly", "unit", "weights"]
COUNTS = ["callable_rows", "callable_loci", "voting_loci", "multi_clade_loci"]
LEADER = ["score", "score_tie_size", "evidence_tie_size"]
SUMMARY = (CONTEXT + COUNTS + ["selected_clade"] + ["clade_" + c for c in LEADER]
           + ["top_candidate"] + ["candidate_" + c for c in LEADER])
SUMMARY += ["decision", "derived_votes", "ancestral_votes", "pooled_first", "pooled_candidate"]
SCORES = CONTEXT + ["level", "clade", *Rank._fields, "score_delta", "rank_delta"]


def report(build, counts, models, summary, scores):
    baseline = {}
    for unit in ("candidate", "locus"):
        model = models[unit]
        for weights, discount in (("default", DEAM_WEIGHT), ("equal", NORMAL_WEIGHT)):
            context = [build, unit, weights]

            def record(level, root, row):
                key = (level, root, row.label)
                reference = baseline.setdefault(key, (row.score, row.rank))
                scores.writerow(context + [level, root, row.label, row.rank, f"{row.score:.3f}",
                                            *row[3:], f"{row.score - reference[0]:.3f}",
                                            row.rank - reference[1]])

            clades = list(ranking(model.clades, discount))
            for row in clades:
                record("clade", row.label, row)
            leaders = ["."] * 8
            # Include losing clades so a change of winner doesn't hide path changes.
            for root in sorted(model.clades):
                for row in ranking(model.paths[root], discount):
                    record("candidate", root, row)
                    if root == clades[0].label and row.rank == 1:
                        leaders = clades[0].leader() + row.leader()
            # Preserve the old score ordering for diagnosis, never as a placement.
            first, candidate = leaders[0], leaders[4]
            leaders[0] = leaders[4] = "."
            summary.writerow(context + [counts[k] for k in COUNTS] + leaders +
                             ["historical", ".", ".", first, candidate])


def path_report(build, rows, paths, counts, summary, scores):
    evidence = list(branch.observations(rows, paths))
    for weights, discount in (("default", DEAM_WEIGHT), ("equal", NORMAL_WEIGHT)):
        decision = branch.decide(((s, r[12]) for s, r in evidence), discount, NORMAL_WEIGHT, ANCESTRAL_WEIGHT)
        context = [build, "path", weights]
        for i, item in enumerate(decision.paths, 1):
            scores.writerow(context + ["path" if item.eligible else "ineligible", item.clade,
                            item.label, i, f"{item.score:.3f}", item.derived, item.ancestral,
                            decision.tied if item.eligible and item.score == decision.paths[0].score else ".",
                            ".", ".", "."])
        winner = decision.winner
        top = [f"{winner.score:.3f}" if winner else ".", decision.tied, "."]
        summary.writerow(context + [counts["callable_rows"], counts["callable_loci"], len(evidence), 0,
                         winner.clade if winner else ".", *top, winner.label if winner else ".", *top,
                         decision.reason, winner.derived if winner else ".", winner.ancestral if winner else ".",
                         ".", "."])


def analyze(args):
    inputs = {"crosswalk": args.crosswalk, "crosswalk_manifest": crosswalk.companion(args.crosswalk)}
    for build in crosswalk.BUILDS:
        table = getattr(args, build)
        inputs[build] = table
        inputs[build + "_manifest"] = companion_path(table)
        if inputs[build + "_manifest"] is None:
            raise ValueError("use resolver .marker_status.tsv tables with their companions")
    if args.yleaf_data:
        inputs.update({"yleaf_" + p.name: p for p in branch.yleaf_files(args.yleaf_data)})
    outputs = {name: Path(f"{args.out_prefix}.{name}.tsv") for name in ("summary", "scores")}
    manifest = Path(f"{args.out_prefix}.provenance.json")
    paths = [*outputs.values(), manifest]
    protect_outputs(paths, inputs.values())
    if any(p.exists() or p.is_symlink() for p in paths):
        raise ValueError("use a fresh output prefix")
    before = {p: snapshot(p) for p in inputs.values()}
    records = {k: fingerprint(p) for k, p in inputs.items()}
    verified, audit = crosswalk.read_crosswalk(args.crosswalk, records["crosswalk"])
    if "derivation" not in audit:
        raise ValueError("use the second audit from a matched marker panel")
    if not args.allow_reverse_complement and any(r["strand"] == "-" for r in verified.values()):
        raise ValueError("reverse-strand markers require --allow-reverse-complement")

    tables, settings = {}, {}
    for build in crosswalk.BUILDS:
        table = inputs[build]
        rows, _, panel, columns = load_rows(table, "id", "error", None, None)
        resolver = verify_companion(table, records[build], panel, columns, required=True)
        crosswalk.check_dataset(build, build, resolver, rows, verified, verified, audit)
        settings[build] = resolver["resolver"].get("settings")
        tables[build] = rows
    if (not isinstance(settings["hs1"], dict) or settings["hs1"] != settings["hg38"]
            or not {"chrom", "site_filter_mode", "min_gq", "min_dp"} <= settings["hs1"].keys()):
        raise ValueError("expected identical resolver settings")
    left, right = tables["hg38"], tables["hs1"]
    partners = {"hg38": {}, "hs1": {}}
    for key in left:
        a, b = tuple(left[key][:2]), tuple(right[key][:2])
        if partners["hg38"].setdefault(a, b) != b or partners["hs1"].setdefault(b, a) != a:
            raise ValueError(f"inconsistent locus pairing for {key[0]}")
        if left[key][6:8] != right[key][6:8]:
            raise ValueError(f"mismatched HG/ISOGG labels for {key[0]}")
    pair = compare_pair("hg38", "hs1", left, right, set(left), args.allow_reverse_complement)
    paths = branch.matched_paths(args.yleaf_data, verified) if args.yleaf_data else None
    results = {b: tally(rows.values()) for b, rows in tables.items()}
    for path, identity in before.items():
        assert_unchanged(path, identity)

    manifest.parent.mkdir(parents=True, exist_ok=True)
    with DigestWriter(outputs["summary"]) as summary, DigestWriter(outputs["scores"]) as scores:
        writers = [csv.writer(f, delimiter="\t", lineterminator="\n") for f in (summary, scores)]
        writers[0].writerow(SUMMARY)
        writers[1].writerow(SCORES)
        for build, (counts, models) in results.items():
            path_report(build, tables[build].values(), paths, counts, *writers)
            report(build, counts, models, *writers)
    write_json(manifest, {
        "schema": "bio-tools.rank-sensitivity/v2", "topology": "yleaf" if paths is not None else "labels", "inputs": records,
        "settings": settings["hs1"], "pairwise": pair,
        "allow_reverse_complement": args.allow_reverse_complement,
        "weights": {"normal": NORMAL_WEIGHT, "deam": DEAM_WEIGHT, "ancestral": ANCESTRAL_WEIGHT},
        "outputs": {"summary": summary.description(), "scores": scores.description()},
    })


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for build in crosswalk.BUILDS:
        parser.add_argument("--" + build, type=Path, required=True,
                            help=f"matched {build} .marker_status.tsv with resolver companion")
    parser.add_argument("--crosswalk", type=Path, required=True,
                        help="second audit (verified.crosswalk.tsv) with its companion")
    parser.add_argument("--yleaf-data", type=Path, help="frozen Yleaf directory for explicit path selection")
    parser.add_argument("--out-prefix", type=Path, required=True,
                        help="fresh prefix for .summary.tsv, .scores.tsv and .provenance.json")
    parser.add_argument("--allow-reverse-complement", action="store_true",
                        help="permit verified opposite-strand definitions")
    args = parser.parse_args()
    try:
        analyze(args)
    except (ValueError, OSError, csv.Error) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
