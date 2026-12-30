#!/usr/bin/env python3
"""Compare frozen native chrY releases with independent published placements in aggregate."""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import csv
import gzip
from pathlib import Path
import re
from zipfile import ZipFile

from marker_crosswalk import BUILDS, chain_hits
import replay_bigtree_control as control
from replay_bigtree_control import check, frozen
import replay_placements as replay
import y_branch_score as branch


POZNIK = "c99076012ca391b9c82c2318f99444c2bcdd2e749d4f4617b36f9f52fb967cc9"
PEDIGREE = "0f9cfcbadf85fc10a39af88a969c1ae46c8c8efa15f7d5288ef59be82a7a20f9"
VCFS = {"hg38": "90451eae79aeb12b9ea0d2dec0660feb5abaa6b3d4d777d2cfea7ab66ff4cf7b", "hs1": "734b68ee047d6511813b83591cae348e3ca63e5e608deed2d09700ec197786aa"}


def relatives(graph, roots):
    seen = set(roots)
    todo = list(seen)
    while todo:
        for member in graph.get(todo.pop(), ()):
            if member not in seen:
                seen.add(member)
                todo.append(member)
    return seen


def family_graph(old, new):
    graph = defaultdict(set)

    def link(a, b):
        graph[a].add(b)
        graph[b].add(a)

    for sample, row in old.items():
        link(sample, ("family", row[0]))
        for person in re.findall(r"(?:NA|HG)\d{5}", " ".join(row[2:])):
            link(sample, person)
    for sample, row in new.items():
        for parent in row[:2]:
            if parent != "0":
                link(sample, parent)
    return graph


def cohort(args, roster, columns):
    frozen(args.pedigree, PEDIGREE)
    frozen(args.poznik, POZNIK)
    with (args.study / "families.ped").open() as f:
        next(f)
        old = {r[1]: r for r in csv.reader(f, delimiter="\t")}
    with args.pedigree.open() as f:
        next(f)
        new = {r[0]: r[1:] for r in (line.split() for line in f)}
    check(set(new) == columns["hg38"], "inconsistent pedigree roster")
    graph = family_graph(old, new)
    bigtree = control.columns(args.bigtree / "BigTree.Y_GRCh37.V2.250606.vcf.gz")
    # Include the 34 excluded S1 cases as well as the nine scored assemblies.
    roots = {tip.split("_")[-3] for tip in bigtree} | roster
    blocked = relatives(graph, roots)
    with ZipFile(args.poznik) as z:
        rows = [line.split() for line in z.read("Supplementary.Data/3.haplogroups.txt").decode().splitlines()]
    check(len({r[0] for r in rows}) == len(rows) == 1244, "unexpected placement roster")
    shared = columns["hg38"] & columns["hs1"]
    available = {r[0]: r[2] for r in rows if r[0] in shared}
    selected = {}
    for key in sorted(available.keys() - blocked):
        if old[key][4] != "1" or new[key][-1] != "1":
            continue
        label, sep, term = available[key].partition("-")
        check(sep and term.isalnum(), "unexpected terminal name")
        check(not (relatives(graph, [key]) & selected.keys()), "related test subjects")
        selected[key] = label[0], term
    print("Jointly listed", len(available), "eligible", len(selected), "letters",
          len({letter for letter, term in selected.values()}))
    check(len(selected) == 308, "changed evaluation cohort")
    return selected


def independent_sites(args, mask):
    frozen(args.phase3, control.PHASE3_SHA256)
    frozen(args.to37, control.TO37_SHA256)
    frozen(args.to38, control.TO38_SHA256)
    positions = {int(row[1]) for row in control.records(args.phase3)}
    with ZipFile(args.poznik) as z:
        for name in z.namelist():
            if name.startswith("Supplementary.Data/5.") and "/snps/" in name and name.endswith(".txt"):
                for line in z.read(name).splitlines():
                    fields = line.split()
                    positions.add(int(fields[0 if len(fields) == 2 else 1]))
    links = chain_hits(args.to37, mask, 57227415, 59373566)
    mapped = {x: hits[0] for x, hits in links.items() if len(hits) == 1 and hits[0][0] == "chrY"}
    reverse = chain_hits(args.to38, (v[1] for v in mapped.values()), 59373566, 57227415)
    return {x for x, (_, j, strand) in mapped.items()
            if j not in positions and reverse[j] == [("chrY", x, strand)]}


def make_masks(args, broad, selected):
    terms = {term for _, term in selected.values()}
    paths, positions, nodes = replay.terminal_candidates(args.yleaf_data, args.markers, terms)
    excluded = set().union(*positions.values())
    expected = {key: paths.get(term) for key, (_, term) in selected.items()}
    mapping = Counter()
    for _, term in selected.values():
        if term in paths:
            mapping["mapped"] += 1
        elif len(positions[term]) > 1 or len(nodes[term]) > 1:
            mapping["ambiguous"] += 1
        else:
            mapping["unmapped"] += 1
    print("Expected nodes", dict(mapping), "excluded coordinates", len(excluded))
    full = broad.keys() - excluded
    masks = {"terminal_mask": full, "site_holdout": independent_sites(args, full)}
    for name, mask in masks.items():
        tips = {broad[x][0][-1] for x in mask}
        subtree = {k for x in mask for k in broad[x][0]}
        print(name, len(mask), "direct", sum(p[-1] in tips for p in expected.values() if p),
              "reachable", sum(p[-1] in subtree for p in expected.values() if p))
    return expected, masks


# Only the two positive codes are callable. Zero also covers absent sites.
STATES = ("nocall", "ancestral", "derived")
GENOTYPES = {b"0": 0, b"0/0": 0, b"0|0": 0, b"1": 1, b"1/1": 1, b"1|1": 1}


def genotype(value, indices, aa_index):
    fields = value.split(b":")
    gt, dp, gq = indices
    if len(fields) <= max(indices) or fields[gt] not in GENOTYPES:
        return 0
    if any(fields[j] == b"." or int(fields[j]) < limit for j, limit in ((dp, 5), (gq, 20))):
        return 0
    return 1 if GENOTYPES[fields[gt]] == aa_index else 2


def native_calls(path, definitions, people):
    """Match original multicolumn VCF rows before any sample or allele trimming."""
    seen, calls = set(), {}
    with gzip.open(path, "rb") as f:
        header = next(line for line in f if line.startswith(b"#CHROM")).decode().rstrip().split("\t")[9:]
        index = {k: i for i, k in enumerate(header)}
        check(len(index) == len(header), "duplicate sample")
        selected = [index[k] for k in people]
        for line in f:
            chrom, pos, rest = line.split(b"\t", 2)
            j = int(pos)
            if chrom != b"chrY" or j not in definitions:
                continue
            x, ref, alt, aa = definitions[j]
            if j in seen:
                calls.pop(x, None)
                continue
            seen.add(j)
            _, a, b, _, filt, _, fmt, genotypes = rest.split(b"\t", 7)
            if filt != b"PASS" or (a.decode(), b.decode()) != (ref, alt):
                continue
            names = fmt.split(b":")
            wanted = (b"GT", b"DP", b"GQ")
            if not all(names.count(k) == 1 for k in wanted):
                continue
            indices = tuple(names.index(k) for k in wanted)
            fields = genotypes.rstrip().split(b"\t")
            check(len(fields) == len(header), "incomplete genotype row")
            calls[x] = bytes(genotype(fields[i], indices, int(aa == alt)) for i in selected)
    return calls


def definitions(loci, build):
    result = {}
    for x, (_, marker) in loci.items():
        _, j, ref, alt, aa = marker[build]
        result[int(j)] = (x, ref, alt, aa)
    check(len(result) == len(loci), "aliased coordinates")
    return result


def arguments():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("original", "broad", "study", "yleaf-data", "markers", "bigtree",
                "ref-hg38", "ref-hs1", "pedigree", "poznik", "phase3", "to37", "to38", *BUILDS):
        parser.add_argument("--" + key, required=True, type=Path)
    return parser.parse_args()


def outcome(counts, decision, letter, expected):
    w = decision.winner
    counts[decision.reason] += 1
    if w:
        counts["same_letter" if w.clade == letter else "different_letter"] += 1
        counts["single"] += w.derived == 1
        counts["ancestral_on_path"] += w.ancestral > 0
        counts[replay.relation(w.path, expected) if expected else "no_mapping"] += 1
    else:
        counts["unresolved"] += 1
        counts["mapped_unresolved" if expected else "unmapped_unresolved"] += 1


def compare(mask, broad, calls, selected, expected):
    sites = {}
    paired = Counter()
    for b in BUILDS:
        sites[b] = {x: branch.site(["", x, "", *broad[x][1][b][2:4]], broad[x][0])
                    for x in calls[b].keys() & mask}
        paired[b + "_sites"] = len(sites[b])
        # Only the first columns in the in-memory vectors belong to the new cohort.
        paired[b + "_calls"] = sum(len(selected) - calls[b][x].count(0, 0, len(selected))
                                   for x in sites[b])
    shared = sites["hg38"].keys() & sites["hs1"].keys()
    paired["shared_sites"] = len(shared)
    totals = defaultdict(Counter)
    changes = defaultdict(Counter)
    for i, (key, (letter, _)) in enumerate(selected.items()):
        joint = {x for x in shared if calls["hg38"][x][i] and calls["hs1"][x][i]}
        paired["joint"] += len(joint)
        paired["disagree"] += sum(calls["hg38"][x][i] != calls["hs1"][x][i] for x in joint)
        paired["any_derived"] += sum(2 in (calls["hg38"][x][i], calls["hs1"][x][i]) for x in joint)
        for mode in ("native", "joint"):
            winners = []
            for b in BUILDS:
                positions = joint if mode == "joint" else sites[b]
                decision = branch.decide((sites[b][x], STATES[calls[b][x][i]]) for x in positions
                                         if calls[b][x][i])
                outcome(totals[mode, b], decision, letter, expected[key])
                winners.append(decision.winner)
            a, b = winners
            if a and b:
                changes[mode][replay.relation(b.path, a.path)] += 1
            else:
                changes[mode]["hg38_only" if a else "hs1_only" if b else "neither"] += 1
    check(paired["joint"] <= min(paired["hg38_calls"], paired["hs1_calls"]), "bad denominators")
    print("Paired", dict(paired))
    for group, c in totals.items():
        check(c["resolved"] + c["unresolved"] == len(selected) and
              c["same_letter"] + c["different_letter"] == c["resolved"] and
              sum(c[k] for k in ("exact", "above", "below", "divergent", "mapped_unresolved"))
              == sum(bool(p) for p in expected.values()), "incomplete outcome accounting")
        print(*group, dict(c))
    for mode, counts in changes.items():
        print(mode, "hs1 relative to hg38", dict(counts))


def additional_sites(args, excluded):
    """Single-build check only. No unverified locus transfers to hs1."""
    seq = control.sequence(args.ref_hg38, "chrY", 57227415,
                           "5d36b0c6647d1959d66f0a2cd0645d52a316881b7217f80c8a195d2be07460cd")
    with (args.yleaf_data / "hg38/new_positions.txt").open() as f:
        rows = list(csv.reader(f, delimiter="\t"))
    names = Counter(r[1] for r in rows)
    sites = Counter(r[3] for r in rows)
    extra, by_node = {}, defaultdict(set)
    for chrom, name, node, pos, _, aa, derived in rows:
        x = int(pos)
        if (x in excluded or chrom.lower() != "chry" or names[name] != 1 or sites[pos] != 1
                or name in {"M9406", "Y8325", "YP2257", "YP2258", "YP2260"}
                or aa == derived or not {aa, derived} <= set("ACGT")):
            continue
        ref = seq[x-1]
        if ref not in (aa, derived):
            continue
        extra[x] = (x, ref, derived if ref == aa else aa, aa)
        by_node[node].add(x)
    return extra, by_node


def native_data(args):
    cols = {}
    for build, digest in VCFS.items():
        path = getattr(args, build)
        frozen(path, digest)
        cols[build] = set(control.columns(path))
    held, roster = replay.study_roster(args.study, args.bigtree)
    selected = cohort(args, roster, cols)
    people = list(selected) + list(held)
    check(len(set(people)) == len(people) and all(set(people) <= s for s in cols.values()),
          "missing or overlapping subjects")
    primary, broad = replay.panels(args)
    expected, masks = make_masks(args, broad, selected)
    _, excluded = replay.terminal_paths(args.yleaf_data, args.markers, {v[1] for v in held.values()})
    extra, by_node = additional_sites(args, primary.keys() | broad.keys() | excluded)
    calls = {}
    for build in BUILDS:
        defined = definitions(primary | broad, build)
        if build == "hg38":
            defined.update(extra)
        calls[build] = native_calls(getattr(args, build), defined, people)
        print("Read", build, "native calls", flush=True)
    for name, mask in masks.items():
        print(name)
        compare(mask, broad, calls, selected, expected)
    return held, people, calls, by_node


def assembly_endpoints(args, held):
    results = defaultdict(dict)

    def observe(key, name, expected, decision, calls, mask):
        leaders = [decision.winner] if decision.winner else decision.paths[:decision.tied]
        results[key][name] = []
        for leader in leaders:
            direct = {x for x in mask if calls[x][1] == "derived" and calls[x][0].path == leader.path}
            check(direct, "unsupported endpoint")
            results[key][name].append((leader.label, replay.relation(leader.path, expected), direct))

    replay.assemblies(args, held, observe)
    return results


def support(positions, calls, i):
    states = {calls[x][i] for x in positions if x in calls} - {0}
    if not positions:
        return "no_marker"
    if not states:
        return "uncalled"
    if len(states) > 1:
        return "mixed"
    return STATES[states.pop()]


def corroborate(results, people, calls, by_node):
    counts = defaultdict(Counter)
    for key, panels in results.items():
        i = people.index(key)
        for panel, leaders in panels.items():
            for node, relation, sites in leaders:
                if relation != "below":
                    continue
                group = panel if len(leaders) == 1 else panel + "_tied_candidates"
                for build in BUILDS:
                    counts[group, build][support(sites, calls[build], i)] += 1
                counts[group, "other_hg38"][support(by_node.get(node, ()), calls["hg38"], i)] += 1
    for group, c in counts.items():
        print("Deeper endpoints", *group, dict(c))


if __name__ == "__main__":
    args = arguments()
    held, people, calls, by_node = native_data(args)
    corroborate(assembly_endpoints(args, held), people, calls, by_node)
