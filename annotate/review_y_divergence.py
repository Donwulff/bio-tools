#!/usr/bin/env python3
"""Audit the divergent site-holdout branch without changing the frozen ranking."""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import csv
import json
from pathlib import Path

from marker_crosswalk import BUILDS, read_crosswalk
from replay_bigtree_control import check, columns, frozen, HG38_MARKERS_SHA256, records
import replay_native_y as native
import replay_placements as replay
import y_branch_score as branch


def arms(tree, left, right):
    """Return each lineage strictly below the split, excluding the common trunk."""
    # The frozen alternate tree includes shortcuts above some major clades.
    parents = defaultdict(set)
    for node, children in tree.items():
        for child in children:
            parents[child].add(node)

    def lineage(node):
        return native.relatives(parents, {node})

    a, b = lineage(left), lineage(right)
    check(a & b and a - b and b - a, "expected two distinct branches")
    return a - b, b - a


def catalogue(folder):
    table = folder / "hg38/ftdna_positions_hg38.txt"
    tree = folder / "hg_prediction_tables/ftdna_tree.json"
    frozen(table, "69632f8ee9baa3c8bed4ecd956ee6f33035f9df1949ae871154904d71ad651ec")
    frozen(tree, "3e13814d1f1a7ca03b7e1705fc3eef07be62b613d99a45fba0a6e1ccb1ceb1b5")
    rows = defaultdict(list)
    with table.open() as f:
        for chrom, name, node, pos, _, aa, derived in csv.reader(f, delimiter="\t"):
            if chrom.lower() == "chry":
                rows[int(pos)].append((name, node, aa, derived))
    return rows, arms(json.loads(tree.read_text()), "R-FT300434", "R-FT9470")


def prepare(args, rows, sides):
    frozen(args.markers, HG38_MARKERS_SHA256)
    branches = sides[0] | sides[1]
    targets = {x for x, entries in rows.items() if any(node in branches for _, node, _, _ in entries)}
    names = {name for chrom, pos, name, *_ in records(args.markers)
             if chrom == "chrY" and int(pos) in targets}
    with Path("fork.ids").open("x") as f:
        f.writelines(k + "\n" for k in sorted(names))
    print("Target positions", len(targets), "YBrowse IDs", len(names))


def nodes(rows, marker):
    _, pos, ref, alt, ancestral = marker["hg38"]
    return {node for _, node, aa, der in rows.get(int(pos), ())
            if aa == ancestral and {aa, der} == {ref, alt}}


def verification(rows, sides):
    table = Path("fork.tsv")
    verified, _ = read_crosswalk(table, frozen(
        table, "0866590e3047c33929f0671897bdecce922b8ae01cbb6364fe8876b19f5d3367"))
    flanks = Path("fork.flanks.tsv")
    frozen(flanks, "ee3882915f0847abe49ea9ab415be92009198e7297c85d80e205e8d7ef9e0205")
    with flanks.open() as f:
        supported = {r["id"]: r["strand"] for r in csv.DictReader(f, delimiter="\t")
                     if r["result"] == "supported"}
    selected = {}
    disputed = None
    for name, marker in verified.items():
        if supported.get(name) != marker["strand"]:
            continue
        x = int(marker["hg38"][1])
        _, _, ref, alt, ancestral = marker["hg38"]
        mapped = nodes(rows, marker)
        if name == "Y88547":
            check(mapped == {"R-FT300434", "R-FT9470"}, "unexpected Y88547 assignments")
            disputed = x
        if len(mapped) != 1 or not mapped.intersection(sides[0] | sides[1]):
            continue
        if not any(k in name.split(",") and aa == ancestral and {aa, der} == {ref, alt}
                   for k, node, aa, der in rows[x]):
            continue
        check(x not in selected, "duplicate branch marker")
        selected[x] = (next(iter(mapped)), marker)
    check(disputed is not None, "missing Y88547")
    return selected, disputed


def decide(i, loci, calls, mask):
    return branch.decide((loci[x], native.STATES[calls[x][i]]) for x in mask & loci.keys()
                         if calls[x][i])


def report(broad, masks, expected, calls, rows, extra, disputed):
    holdout = masks["site_holdout"]
    multi = {x for x, (_, marker) in broad.items() if len(nodes(rows, marker)) > 1}
    check(disputed in holdout & multi, "expected a multi-node holdout marker")
    print("Multiple catalogue nodes", len(multi), "in holdout", len(multi & holdout))
    cases = {}
    for b in BUILDS:
        sites = {x: branch.site(["", x, "", *broad[x][1][b][2:4]], broad[x][0])
                 for x in broad.keys() & calls[b].keys()}
        outcomes = Counter()
        for i, path in enumerate(expected):
            if not path:
                continue
            initial = decide(i, sites, calls[b], holdout)
            if not initial.winner or replay.relation(initial.winner.path, path) != "divergent":
                continue
            check(b not in cases, "expected one divergence per build")
            cases[b] = i
            winner = initial.winner
            fork = set(winner.path) - set(path)
            direct = {x for x in holdout & sites.keys() if sites[x].path[-1] in fork
                      and calls[b][x][i] == 2}
            check(direct == {disputed}, "unexpected support beyond split")
            for label, mask in masks.items():
                with_site = decide(i, sites, calls[b], mask)
                without = decide(i, sites, calls[b], mask - {disputed})
                for omitted, d in ((False, with_site), (True, without)):
                    relation = replay.relation(d.winner.path, path) if d.winner else d.reason
                    outcomes[label, omitted, relation] += 1
            print(b, "(mask, omitted Y88547, relation)", dict(outcomes))
        check(b in cases, "no divergent case")
    check(len(set(cases.values())) == 1, "different cases across builds")
    i = cases["hg38"]
    counts = Counter()
    for x, (node, _) in extra.items():
        states = tuple(native.STATES[calls[b][x][i]] if x in calls[b] else "nocall" for b in BUILDS)
        counts[(node,) + states] += 1
    print("Single-node checks (node, hg38, hs1)", dict(counts))


def run(args, rows, sides):
    extra, disputed = verification(rows, sides)
    for b, digest in native.VCFS.items():
        frozen(getattr(args, b), digest)
    _, roster = replay.study_roster(args.study, args.bigtree)
    selected = native.cohort(args, roster, {b: set(columns(getattr(args, b))) for b in BUILDS})
    _, broad = replay.panels(args)
    expected, masks = native.make_masks(args, broad, selected)
    for x in broad.keys() & extra.keys():
        check(broad[x][1] == extra[x][1], "incompatible overlapping site")
    calls = {}
    for b in BUILDS:
        defined = native.definitions(broad | extra, b)
        calls[b] = native.native_calls(getattr(args, b), defined, selected)
        print("Read", b, flush=True)
    report(broad, masks, list(expected.values()), calls, rows, extra, disputed)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--yleaf-data", type=Path, required=True)
    parser.add_argument("--markers", type=Path, required=True)
    modes = parser.add_subparsers(dest="mode", required=True)
    modes.add_parser("prepare")
    review = modes.add_parser("review")
    for option in ("original", "broad", "study", "bigtree", "pedigree", "poznik", "phase3",
                   "to37", "to38", *BUILDS):
        review.add_argument("--" + option, type=Path, required=True)
    args = parser.parse_args()
    action = prepare if args.mode == "prepare" else run
    action(args, *catalogue(args.yleaf_data))
