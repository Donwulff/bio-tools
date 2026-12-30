#!/usr/bin/env python3
"""Measure sensitivity to alternate branch assignments on the frozen native cohort."""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from itertools import combinations
import json
from pathlib import Path

import replay_native_y as native
from replay_native_y import BUILDS, STATES, branch, check, control, frozen, replay
import review_y_divergence as review


def public_tree(data):
    """Keep explicit parent IDs. Negative and absent positions have no usable coordinate."""
    rows = defaultdict(list)
    parents = {}
    for key, node in data["allNodes"].items():
        ident = node["haplogroupId"]
        check(str(ident) == key and ident not in parents, "inconsistent catalogue ID")
        parent = node.get("parentId")
        parents[ident] = {parent} if parent is not None else set()
        for variant in node.get("variants", []):
            x = variant.get("position")
            if x and x > 0:
                rows[x].append((variant.get("variant"), ident, variant.get("ancestral"),
                                variant.get("derived")))
    check(all(p in parents for links in parents.values() for p in links), "unknown parent ID")
    return rows, parents


def split_sites(broad, rows, parents):
    """Match the exact oriented change, then require incomparable nodes."""
    ancestors = {}
    split = set()
    for x, (_, marker) in broad.items():
        nodes = review.nodes(rows, marker)
        if len(nodes) < 2:
            continue
        for node in nodes:
            if node not in ancestors:
                check(node in parents, "missing catalogue node")
                ancestors[node] = native.relatives(parents, {node})
        if any(a not in ancestors[b] and b not in ancestors[a] for a, b in combinations(nodes, 2)):
            split.add(x)
    return split


def terminal_review(args, selected):
    counts = Counter(term for _, term in selected.values())
    paths, positions, nodes = replay.terminal_candidates(args.yleaf_data, args.markers, set(counts))
    groups = defaultdict(list)
    for name in counts.keys() - paths.keys():
        if len(positions[name]) > 1:
            reason = "multiple_positions"
        elif len(nodes[name]) > 1:
            reason = "multiple_nodes"
        elif not positions[name]:
            reason = "no_literal_position"
        else:
            reason = "no_tree_path"
        groups[reason].append(name)
    for reason, names in sorted(groups.items()):
        print(reason, len(names), "names", sum(counts[k] for k in names), "placements")


def change(before, after):
    if not before.winner:
        return "gained" if after.winner else "still_unresolved"
    if not after.winner:
        return "lost"
    return replay.relation(after.winner.path, before.winner.path)


def sensitivity(entries, flagged, expected):
    """Compare simultaneous removal with each single-site omission separately."""
    def decide(votes, omit):
        return branch.decide(value for x, value in votes.items() if x not in omit)

    before = decide(entries, set())
    after = decide(entries, flagged)
    counts = Counter({change(before, after): 1, "after_" + after.reason: 1})
    if not before.winner:
        counts["before_" + before.reason] += 1
        return counts
    winner = before.winner
    # Removing a derived vote cannot improve a competitor. Removing an
    # ancestral vote may promote even an ineligible competitor with derived
    # evidence, so include all its ancestors too.
    relevant = {n for site, state in entries.values() if state == "derived" for n in site.path}
    direct = {x for x, (s, v) in entries.items() if v == "derived" and s.path == winner.path}
    if len(direct) == 1 and direct <= flagged:
        counts["sole_endpoint"] += 1
    if expected:
        beyond = {x for x, (s, v) in entries.items() if v == "derived"
                  and s.path[-1] in winner.path and s.path[-1] not in expected}
        if len(beyond) == 1 and beyond <= flagged:
            counts["sole_beyond_expected_path"] += 1
    # Preserve the full decision above. For omissions, only nodes on a
    # derived path can contribute to an eligible candidate or its score.
    relevant_votes = {x: pair for x, pair in entries.items() if pair[0].path[-1] in relevant}
    for x in relevant_votes.keys() & flagged:
        site, state = relevant_votes[x]
        if state == "derived" and site.path[-1] not in winner.path:
            continue
        result = change(before, decide(relevant_votes, {x}))
        if result != "exact":
            counts["decisive_" + state] += 1
            counts["single_changes_winner"] = 1
    return counts


def report(broad, masks, calls, expected, flagged):
    for name, mask in masks.items():
        print(name, "flagged", len(mask & flagged), flush=True)
        for b in BUILDS:
            sites = {x: branch.site(["", x, "", *broad[x][1][b][2:4]], broad[x][0])
                     for x in mask & calls[b].keys()}
            stats = Counter()
            for i, path in enumerate(expected.values()):
                entries = {x: (s, STATES[calls[b][x][i]]) for x, s in sites.items() if calls[b][x][i]}
                stats.update(sensitivity(entries, flagged, path))
            check(sum(stats[k] for k in ("exact", "above", "below", "divergent", "lost",
                                         "gained", "still_unresolved")) == len(expected),
                  "incomplete sensitivity accounting")
            print(b, dict(sorted(stats.items())), flush=True)


def run(args):
    cols = {}
    for build, digest in native.VCFS.items():
        path = getattr(args, build)
        frozen(path, digest)
        cols[build] = set(control.columns(path))
    _, roster = replay.study_roster(args.study, args.bigtree)
    selected = native.cohort(args, roster, cols)
    terminal_review(args, selected)
    _, broad = replay.panels(args)
    expected, masks = native.make_masks(args, broad, selected)
    if args.ftdna_json:
        frozen(args.ftdna_json, args.ftdna_sha256)
        data = json.loads(args.ftdna_json.read_text())
        print("Public FTDNA", data["id"], data["publishedDate"], args.ftdna_sha256)
        rows, parents = public_tree(data)
        del data
    else:
        rows, _ = review.catalogue(args.yleaf_data)
        tree = json.loads((args.yleaf_data / "hg_prediction_tables/ftdna_tree.json").read_text())
        parents = {node: set() for node in tree}
        for parent, children in tree.items():
            for child in children:
                parents.setdefault(child, set()).add(parent)
    flagged = split_sites(broad, rows, parents)
    print("Broad panel flagged", len(flagged), flush=True)
    del rows, parents
    calls = {b: native.native_calls(getattr(args, b), native.definitions(broad, b), selected)
             for b in BUILDS}
    report(broad, masks, calls, expected, flagged)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for option in ("original", "broad", "study", "yleaf-data", "markers", "bigtree",
                   "pedigree", "poznik", "phase3", "to37", "to38", *BUILDS):
        parser.add_argument("--" + option, required=True, type=Path)
    parser.add_argument("--ftdna-json", type=Path)
    parser.add_argument("--ftdna-sha256")
    args = parser.parse_args()
    if bool(args.ftdna_json) != bool(args.ftdna_sha256):
        parser.error("supply both --ftdna-json and --ftdna-sha256")
    run(args)
