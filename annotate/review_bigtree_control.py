#!/usr/bin/env python3
"""Investigate single-site wins, disagreements and unresolved BigTree controls in aggregate."""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from pathlib import Path
import json
import re

from Bio import Phylo

from marker_crosswalk import COMPLEMENT, chain_hits
import replay_bigtree_control as control
from replay_bigtree_control import check, frozen
from replay_placements import panels, relation
import y_branch_score as branch


def phase3_votes(args, loci, selected):
    """Project the union once. Reject ambiguous, nonreciprocal and incompatible sites."""
    ref37 = control.sequence(args.ref37, "Y", 59373566, control.Y37_SHA256)
    hits = chain_hits(args.to37, loci, 57227415, len(ref37))
    forward = {x: h[0] for x, h in hits.items() if len(h) == 1 and h[0][0] == "chrY"}
    reverse = chain_hits(args.to38, (h[1] for h in forward.values()), len(ref37), 57227415)
    targets = {j: (x, strand) for x, (_, j, strand) in forward.items()
               if reverse[j] == [("chrY", x, strand)]}
    valid = control.sites(args.phase3)
    for _, pos, _, ref, alt, _, _, _, _, genotypes in control.records(args.phase3):
        j = int(pos)
        if j not in targets or not valid[j] or ref37[j-1] != ref:
            continue
        x, strand = targets[j]
        path, marker = loci[x]
        _, _, a, b, aa = marker["hg38"]
        site = branch.site(["", pos, "", a, b], path)
        if strand == "-":
            a, b, aa = (v.translate(COMPLEMENT) for v in (a, b, aa))
        if {ref, alt} != {a, b}:
            continue
        states = {"0": "ancestral" if ref == aa else "derived",
                  "1": "ancestral" if alt == aa else "derived", ".": "nocall"}
        gt = genotypes.split("\t")
        yield x, site, [states[gt[i]] for i in selected]


def support_indices(entries, winner):
    return [j for j, (m, s) in enumerate(entries) if s == "derived" and m.path[-1] in winner.path]


def sister_check(args, winner):
    """Compare the local split, without assuming the two naming systems are equivalent."""
    tree = Phylo.read(args.bigtree / "BigTree.Y_GRCh37.V2.250606.nwk", "newick")
    tip, = [t for t in tree.get_terminals() if t.name.endswith("_NO")]
    parent = tree.get_path(tip)[-2]
    sister, = [c for c in parent.clades if c is not tip]
    tips = Counter(t.name.split("_")[-1][0] for t in sister.get_terminals())
    nodes = json.loads((args.yleaf_data / "hg_prediction_tables/tree.json").read_text())
    siblings = [n for n in winner.path if "NO" in nodes[n]]
    check(len(siblings) == 1, "unexpected common ancestor")
    children = nodes[siblings[0]]
    print("BigTree sister letters", dict(tips), "Yleaf NO children", sorted(nodes["NO"]),
          "winner below sole sibling of NO",
          len(children) == 2 and "NO" not in winner.path and any(n in winner.path for n in children))


def review(args):
    frozen(args.phase3, control.PHASE3_SHA256)
    frozen(args.to37, control.TO37_SHA256)
    frozen(args.to38, control.TO38_SHA256)
    selected, vcf, _ = control.cohort(args.bigtree, args.phase3)
    old = control.columns(args.bigtree / "older_versions/BigTree.Y.201219.vcf.gz")
    labels = {a.split("_")[-3]: (a.split("_")[-1], b.split("_")[-1])
              for a, b in zip(control.columns(vcf), old, strict=True)}
    samples = control.columns(args.phase3)
    primary, broad = panels(args)
    votes, extra = [], []
    for x, site, calls in phase3_votes(args, primary | broad, selected):
        (votes if x in primary else extra).append((site, calls))
    check(len(votes) == len(primary), "lost primary sites")
    print("Phase 3 loci", len(votes), "additional", len(extra))
    baseline, singles, loci, secondary, unresolved = (Counter() for _ in range(5))
    conflicts = defaultdict(Counter)
    for i, (column, (letter, low)) in enumerate(selected.items()):
        entries = [(site, calls[i]) for site, calls in votes]
        decision = branch.decide(entries)
        w = decision.winner
        baseline[decision.reason if not w else "same" if w.clade == letter else "different"] += 1
        if w and w.derived > 1 and w.clade == letter:
            continue
        other = branch.decide((site, calls[i]) for site, calls in extra)
        follow = other.winner
        if not w:
            unresolved[decision.reason, other.reason if not follow else
                       "same_letter" if follow.clade == letter else "different_letter"] += 1
            continue
        indices = support_indices(entries, w)
        check(len(indices) == w.derived, "path support mismatch")
        equal = branch.decide(entries, discount=1)
        masked = [branch.decide(entries[:j] + entries[j+1:]) for j in indices]
        if w.derived == 1:
            j, = indices
            loci[j] += 1
            singles.update(n=1, same_letter=w.clade == letter, low=low,
                           discounted=entries[j][0].damage,
                           sole_panel_derived=sum(s == "derived" for _, s in entries) == 1,
                           incomplete=any(s == "nocall" and m.path[-1] in w.path for m, s in entries))
            singles["equal", equal.reason if not equal.winner else
                    relation(equal.winner.path, w.path)] += 1
            singles["masked", masked[0].reason] += 1
            secondary[relation(follow.path, w.path) if follow else other.reason] += 1
            secondary["same_letter"] += bool(follow and follow.clade == letter)
        if w.clade != letter:
            a, b = labels[samples[column]]
            group = "compound" if re.match("[A-Z]{2}", a) else "simple"
            if a == b == "NO":
                sister_check(args, w)
            counts = conflicts[group]
            counts.update(n=1, both_NO=a == b == "NO", on_path=w.derived,
                          eligible=sum(p.eligible for p in decision.paths),
                          equal_tie=equal.reason == "tie",
                          masked_same_node=sum(bool(d.winner and d.winner.path == w.path) for d in masked),
                          masked_expected=sum(bool(d.winner and d.winner.clade == letter) for d in masked),
                          additional_same_node=bool(follow and follow.path == w.path),
                          additional_expected=bool(follow and follow.clade == letter))
    print("Primary", dict(baseline))
    print("Single support", dict(singles), "loci", len(loci), "max reuse", max(loci.values(), default=0))
    print("Additional sites for singles", dict(secondary))
    print("Additional sites for unresolved", dict(unresolved))
    for group, counts in conflicts.items():
        print("Disagreement", group, dict(counts))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("original", "broad", "yleaf-data", "bigtree", "phase3", "ref37", "to37", "to38"):
        parser.add_argument("--" + key, required=True, type=Path)
    review(parser.parse_args())
