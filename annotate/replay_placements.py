#!/usr/bin/env python3
"""Aggregate follow-up of the frozen BigTree diagnostic and Hallast placement test."""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import csv
import hashlib
import json
from pathlib import Path
import re
import subprocess

from Bio.SeqIO.FastaIO import SimpleFastaParser

import replay_bigtree_control as control
from replay_bigtree_control import check, frozen
from check_marker_flanks import flanks, reverse, scan
from marker_crosswalk import BUILDS, COMPLEMENT
import y_branch_score as branch


STUDY = "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/HGSVC3/working/"
WIDTH = 51


def broad_ids(folder):
    for path, digest in branch.yleaf_files(folder).items():
        frozen(path, digest)
    with (folder / "hg38/new_positions.txt").open() as f:
        pairs = [(r[1], r[3]) for r in csv.reader(f, delimiter="\t")]
    names = Counter(k for k, pos in pairs)
    positions = Counter(pos for k, pos in pairs)
    ids = sorted(k for k, pos in pairs if names[k] == positions[pos] == 1 and k.isalnum())
    content = "".join(k + "\n" for k in ids)
    check(hashlib.sha256(content.encode()).hexdigest() ==
          "4781d54ea38b2fabeef3958ae4d1d4bbe06f9c5e4ed80ea5fe4447bd764c1832", "unexpected IDs")
    with Path("broad.ids").open("x") as f:
        f.write(content)


def panels(args):
    def mapped(selected, size):
        paths = branch.matched_paths(args.yleaf_data, selected)
        loci = {int(selected[k]["hg38"][1]): (path, selected[k]) for k, path in paths.items()}
        check(len(loci) == len(paths) == size, "unexpected or duplicate mapped loci")
        return loci

    primary = mapped(control.disjoint(args.original), 951)
    broad = mapped(control.audited(
        args.broad / "broad.tsv",
        "cdc360b2ec330269d9bb8987a22dee3cff0c233d03aeced5e439c11c9c5f45f3",
        "b863ecfa0df04d8a631b965f33f487df80b35476490c05edc065e3aeb64a81c0"), 88238)
    check(all(primary[x] == broad[x] for x in primary.keys() & broad.keys()), "panel mismatch")
    return primary, broad


def study_roster(folder, bigtree):
    import openpyxl

    for name, digest in {
        "tables.xlsx": "1ed8a67eef3eef436124f6032f5f6698b6aae25561e50c1eb6df5ef90beccdff",
        "families.ped": "38687335d053056d799891a37c42b1ac24a5a2a1eb5fccaf34db58188bccfff7",
        "manifest.tsv": "b5768a5bfc006e80598ce3a52fef046ecdedd714556389de0bd036a85faec7b1",
    }.items():
        frozen(folder / name, digest)
    vcf = "BigTree.Y_GRCh37.V2.250606.vcf.gz"
    frozen(bigtree / vcf, control.FILES[vcf])
    subjects = {tip.split("_")[-3] for tip in control.columns(bigtree / vcf)}
    with (folder / "manifest.tsv").open() as f:
        entries = {Path(r[0]).name.split(".")[0]: r for r in csv.reader(f, delimiter="\t")
                   if "/chrY/" in r[0] and r[0].endswith(".fasta")}
    with (folder / "families.ped").open() as f:
        next(f)
        ped = {r[1]: r for r in csv.reader(f, delimiter="\t")}
    families = {ped[k][0] for k in subjects if k in ped}
    book = openpyxl.load_workbook(folder / "tables.xlsx", read_only=True)
    rows = [r[:8] for r in book["S1"].iter_rows(min_row=6, values_only=True) if r[0] in entries]
    book.close()
    check(len(rows) == len({r[0] for r in rows}) == 43, "incomplete study")
    held = {}
    for sample, _, _, family, _, paternal, label, marker in rows:
        father = str(paternal).split("/")[0].replace("GM", "NA")
        if sample in subjects or father in subjects or "/" in str(paternal):
            continue
        relatives = set(re.findall(r"(?:NA|HG)\d{5}", " ".join(ped[sample][8:])))
        known = {str(family), ped[sample][0]}
        if father in ped:
            known.add(ped[father][0])
        if known & families or (relatives | {ped[sample][2]}) & subjects:
            continue
        held[sample] = (label[0], marker, entries[sample])
    check(len(held) == len({ped[k][0] for k in held}) == 9, "unexpected family overlap")
    return held, {row[0] for row in rows}


def study_cohort(folder, bigtree):
    return study_roster(folder, bigtree)[0]


def verified_file(path, entry):
    return (path.is_file() and path.stat().st_size == int(entry[1]) and
            hashlib.md5(path.read_bytes(), usedforsecurity=False).hexdigest() == entry[2])


def download(folder, held):
    for key, (_, _, entry) in held.items():
        path = folder / (key + ".fasta")
        if not path.exists():
            with path.open("xb") as f:
                subprocess.run(["curl", "-fsSL", STUDY + entry[0]], stdout=f, check=True)
        check(verified_file(path, entry), "incomplete assembly, inspect external scratch files")
    print("Verified assemblies", len(held))


def terminal_candidates(folder, markers, terms):
    for path, digest in branch.yleaf_files(folder).items():
        frozen(path, digest)
    frozen(markers, control.HG38_MARKERS_SHA256)
    positions, nodes = defaultdict(set), defaultdict(set)
    for name, digest in {
        "new_positions.txt": None,
        "ftdna_positions_hg38.txt": "69632f8ee9baa3c8bed4ecd956ee6f33035f9df1949ae871154904d71ad651ec",
        "isogg_positions_hg38.txt": "150332a8f39fd6d419676ad51c839d2644a7aa29223e5f38230d6eae4fe9de00",
    }.items():
        path = folder / "hg38" / name
        if digest:
            frozen(path, digest)
        with path.open() as f:
            for _, aliases, node, pos, *_ in csv.reader(f, delimiter="\t"):
                for k in terms.intersection(aliases.split(",")):
                    positions[k].add(int(pos))
                    if name == "new_positions.txt":
                        nodes[k].add(node)
    for _, pos, aliases, *_ in control.records(markers):
        for k in terms.intersection(aliases.split(",")):
            positions[k].add(int(pos))
    tree = json.loads((folder / "hg_prediction_tables/tree.json").read_text())
    parents = {child: node for node, children in tree.items() for child in children}
    paths = {}
    for k in terms:
        if len(nodes[k]) != 1 or len(positions[k]) != 1:
            continue
        node, = nodes[k]
        if node not in tree:
            continue
        path = [node]
        while path[-1] in parents:
            path.append(parents[path[-1]])
        paths[k] = tuple(reversed(path))
    return paths, positions, nodes


def terminal_paths(folder, markers, terms):
    paths, positions, _ = terminal_candidates(folder, markers, terms)
    check(len(paths) == len(terms), "ambiguous or unmapped terminal")
    return paths, set.union(*positions.values())


def relation(observed, expected):
    if observed == expected:
        return "exact"
    if expected[-1] in observed:
        return "below"
    if observed[-1] in expected:
        return "above"
    return "divergent"


def read_sequence(path):
    with path.open() as f:
        return ("N" * (2 * WIDTH + 1)).join(seq for _, seq in SimpleFastaParser(f)).upper()


def contexts(loci, args):
    refs = {}
    for build, digest in (
        ("hg38", "c9749a1eb238d51e16430540ff5eee0c4cc793815e3ff118f4a06d2ee3163179"),
        ("hs1", "ab1971d4125fb7defd64e90ab180027a9bf31126bf150af5781bb06251463223"),
    ):
        path = getattr(args, "ref_" + build)
        frozen(path, digest)
        refs[build] = read_sequence(path)
    patterns, queries = set(), {}
    for pos, (path, marker) in loci.items():
        query = {}
        for build in BUILDS:
            _, j, ref, alt, aa = marker[build]
            pair = flanks(refs[build], int(j), WIDTH)
            check(pair and refs[build][int(j)-1] == ref, "invalid reference context")
            rc = reverse(pair)
            check(pair != rc, "symmetric context")
            patterns.update((pair, rc))
            query[build] = (pair, rc, ref + alt, aa, branch.site(["", j, "", ref, alt], path))
        check(query["hs1"][0] == query["hg38"][int(marker["strand"] == "-")], "context mismatch")
        queries[pos] = query
    return patterns, queries


def call(seq, hits, query):
    counts, positions = hits
    pair, rc, alleles, aa, site = query
    n = counts[pair] + counts[rc]
    if n != 1:
        return site, "multiple" if n else "absent"
    base = seq[positions[pair]-1] if counts[pair] else seq[positions[rc]-1].translate(COMPLEMENT)
    if base not in alleles:
        return site, "other_base"
    return site, "ancestral" if base == aa else "derived"


def record(counts, decision, letter, expected):
    winner = decision.winner
    counts[decision.reason] += 1
    if winner:
        counts["same_letter" if winner.clade == letter else "different_letter"] += 1
        counts[relation(winner.path, expected)] += 1
        counts["single"] += winner.derived == 1
        counts["ancestral_on_path"] += winner.ancestral > 0
    elif decision.reason == "tie":
        # Describe every equal leader, never pick one with the reference label.
        leaders = decision.paths[:decision.tied]
        counts["tied_nodes"] += len(leaders)
        counts["ties_all_expected_letter"] += all(s.clade == letter for s in leaders)
        counts.update("tied_" + relation(s.path, expected) for s in leaders)
    return decision.reason, winner and winner.label


def summary(counts, people, size):
    reasons = ("no_callable_path", "no_derived", "nonpositive", "tie")
    counts["unresolved"] = sum(counts[k] for k in reasons)
    counts["callable"] = counts["ancestral"] + counts["derived"]
    missing = sum(counts[k] for k in ("absent", "multiple", "other_base"))
    check(counts["callable"] + missing == people * size, "missing calls")
    check(counts["unresolved"] + counts["resolved"] == people, "missing outcomes")
    check(counts["same_letter"] + counts["different_letter"] == counts["resolved"] ==
          sum(counts[k] for k in ("above", "exact", "below", "divergent")), "missing placements")
    return dict(counts)


def panel_masks(primary, broad, paths, excluded):
    """Report attainable depth before looking at any assembly bases."""
    masks = {}
    for name, loci in (("primary", primary), ("broad", broad)):
        mask = loci.keys() - excluded
        masks[name] = mask
        endpoints = {loci[x][0][-1] for x in mask}
        ancestors = {node for x in mask for node in loci[x][0]}
        print(name, "expected nodes represented", sum(p[-1] in endpoints for p in paths.values()),
              "at or below", sum(p[-1] in ancestors for p in paths.values()), "of", len(paths))
    return masks


def assemblies(args, held, observe=None):
    paths, excluded = terminal_paths(args.yleaf_data, args.markers, {v[1] for v in held.values()})
    check(len(paths) == len(excluded) == 9, "terminal collisions")
    primary, broad = panels(args)
    masks = panel_masks(primary, broad, paths, excluded)
    patterns, queries = contexts({x: v for x, v in (primary | broad).items() if x not in excluded}, args)
    totals = defaultdict(Counter)
    changes = Counter()
    for key, (letter, marker, entry) in held.items():
        file = args.study / (key + ".fasta")
        check(verified_file(file, entry), "assembly absent or changed")
        seq = read_sequence(file)
        hits = scan(seq, patterns, WIDTH)
        calls = {build: {x: call(seq, hits, q[build]) for x, q in queries.items()} for build in BUILDS}
        for name, mask in masks.items():
            outcomes = set()
            changes[name, "states"] += sum(calls["hg38"][x][1] != calls["hs1"][x][1] for x in mask)
            for build in BUILDS:
                counts = totals[name, build]
                entries = [calls[build][x] for x in mask]
                counts.update(s for m, s in entries)
                decision = branch.decide(entries)
                outcomes.add(record(counts, decision, letter, paths[marker]))
                if observe and build == "hg38":
                    observe(key, name, paths[marker], decision, calls[build], mask)
            changes[name, "decisions"] += len(outcomes) > 1
    for (name, build), counts in totals.items():
        print(name, build, len(masks[name]), summary(counts, len(held), len(masks[name])))
    print("Changed representation", dict(changes))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_subparsers(dest="mode", required=True)
    ids = modes.add_parser("ids")
    fetch = modes.add_parser("fetch")
    test = modes.add_parser("assemblies")
    for mode in (ids, test):
        mode.add_argument("--yleaf-data", required=True, type=Path)
    for mode in (fetch, test):
        for key in ("study", "bigtree"):
            mode.add_argument("--" + key, required=True, type=Path)
    for key in ("original", "broad", "markers", "ref-hg38", "ref-hs1"):
        test.add_argument("--" + key, required=True, type=Path)
    args = parser.parse_args()
    if args.mode == "ids":
        return broad_ids(args.yleaf_data)
    held = study_cohort(args.study, args.bigtree)
    if args.mode == "fetch":
        return download(args.study, held)
    assemblies(args, held)


if __name__ == "__main__":
    main()
