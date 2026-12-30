#!/usr/bin/env python3
"""Replay the frozen 899-tip stress test in RUNLOG.md. Emit aggregates only."""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import csv
import gzip
import hashlib
from pathlib import Path

import y_branch_score as branch

from Bio import Phylo

from marker_crosswalk import COMPLEMENT, chain_hits, read_crosswalk
from marker_provenance import fingerprint
from reference_utils import indexed_reference
from y_haplo_from_markers import parse_info
from y_rank_sensitivity import DEAM_WEIGHT, NORMAL_WEIGHT, ranking, row_candidates, tally, top_level_clade


# Public releases only. The column layout, tip grammar and assembly assumptions are release-specific.
PHASE3_SHA256 = "ab44a3c0af218746712864966c05a4b2d6332ca2bfc94dd55b83bf07d4549307"
TO37_SHA256 = "e3a42338508eee1fa55ab8d0f70054079a3e84ed8c41984ffbf87b5b584d0838"
TO38_SHA256 = "3830230bea2d5850e61b088edb25ec667eeb08df555a53ec3ac25c2a3542302d"
HG38_MARKERS_SHA256 = "35d610720c9f55da683ef997217a0a7cf0f1182e3cd3002c966601ac6630fc96"
Y37_SHA256 = "acb5a25c2f7bd887fd291d7aae21df0151c62ca15bfd64395ac506681f2256de"
FILES = {
    "BigTree.Y_GRCh37.V2.250606.nwk": "68d724cad5130d394f20caf8fbadc20a57cf26ba9f99c0791978aac3542a62ef",
    "BigTree.Y_GRCh37.V2.250606.vcf.gz": "70203ca6c8879cb774d10045189532797841050f24e8cea81381ba2f7d96031e",
    "older_versions/bigtree_annotated_V1.nwk": "8283f38147c0da32e5d6c99e8c026e56f7a7a9806a7529849d1c5bba8b584d24",
    "older_versions/BigTree.Y.201219.vcf.gz": "49df3f2e7c52e29ce4773c47833c913d662a5ad3de9e2b774f2bf65fb87ecfe1",
    "older_versions/BigTree.Y.201219.grch38.treeIDs.vcf.gz": "260441de4dacfb21c68be5779f01e61becc6f7d84874b7c06cc85a950af398ae",
}


def check(condition, message):
    if not condition:
        raise ValueError(message)


def frozen(path, expected):
    record = fingerprint(path)
    check(record["sha256"] == expected, f"unexpected release or changed bytes for {path.name}")
    return record


def columns(path):
    with gzip.open(path, "rt") as f:
        return next(line for line in f if line.startswith("#CHROM")).rstrip().split("\t")[9:]


def cohort(folder, phase3):
    for name, digest in FILES.items():
        frozen(folder / name, digest)
    new_tree, new_vcf, old_tree, old_vcf, old_38 = (folder / name for name in FILES)
    current, old = columns(new_vcf), columns(old_vcf)
    check(old == columns(old_38), "V1 header mismatch")

    def topology(path, names):
        tree = Phylo.read(path, "newick")
        tips = [tip.name for tip in tree.get_terminals()]
        check(len(set(tips)) == len(tips) and sorted(tips) == sorted(names), "tree/VCF mismatch")
        return {frozenset(t.name.rsplit("_", 1)[0] for t in node.get_terminals())
                for node in tree.get_nonterminals()}

    check(topology(new_tree, current) == topology(old_tree, old), "different rooted clades")
    samples = columns(phase3)
    check(len(set(samples)) == len(samples), "duplicate Phase 3 column")
    by_id = defaultdict(list)
    for a, b in zip(current, old, strict=True):
        check(a.rsplit("_", 1)[0] == b.rsplit("_", 1)[0], "tip order changed")
        by_id[a.split("_")[-3]].append((a, b))
    selected = {}
    counts = Counter()
    for i, sample in enumerate(samples):
        matches = by_id[sample]
        if len(matches) != 1:
            counts["absent" if not matches else "ambiguous"] += 1
            continue
        a, b = matches[0]
        source, label = a.split("_")[-2:]
        check(label[0] == b.split("_")[-1][0] and label[0] in "ABCDEFGHIJKLMNOPQRST",
              "unstable first letter")
        counts[source] += 1
        counts["label_changed"] += a != b
        selected[i] = (label[0], source.startswith("1K-low"))
    print("Phase 3 columns", len(samples), "unique matches", len(selected), dict(counts))
    return selected, new_vcf, old_38


def records(path):
    with gzip.open(path, "rt") as f:
        for line in f:
            if not line.startswith("#"):
                yield line.rstrip().split("\t", 9)


def sites(path):
    out = {}
    for _, pos, _, ref, alt, _, filt, _, fmt, _ in records(path):
        pos = int(pos)
        valid = (pos not in out and filt == "PASS" and fmt == "GT" and
                 ref != alt and {ref, alt} <= set("ACGT"))
        out[pos] = ref + alt if valid else None
    return out


def sequence(path, chrom, size, digest):
    with indexed_reference(path) as fetch:
        seq = fetch(chrom, 0, size).upper()
    check(hashlib.sha256(seq.encode()).hexdigest() == digest, "unexpected reference sequence")
    return seq


def prepare(args, tree37, tree38):
    b37, b38 = sites(tree37), sites(tree38)
    kg = {k: v for k, v in sites(args.phase3).items() if v}
    print("Phase 3 unique PASS SNPs", len(kg), "same REF/ALT in BigTree", len(kg.items() & b37.items()))
    seq37 = sequence(args.ref37, "Y", 59373566, Y37_SHA256)
    seq38 = sequence(args.ref38, "chrY", 57227415, "5d36b0c6647d1959d66f0a2cd0645d52a316881b7217f80c8a195d2be07460cd")
    forward = chain_hits(args.to38, kg, len(seq37), len(seq38))
    pairs = {i: hits[0] for i, hits in forward.items() if len(hits) == 1 and hits[0][0] == "chrY"}
    back = chain_hits(args.to37, [hit[1] for hit in pairs.values()], len(seq38), len(seq37))
    eligible = {}
    for i, (_, j, strand) in pairs.items():
        if back[j] != [("chrY", i, strand)] or i in b37 or j in b38:
            continue
        alleles = kg[i] if strand == "+" else kg[i].translate(COMPLEMENT)
        if seq37[i-1] == kg[i][0] and seq38[j-1] in alleles:
            eligible[j] = alleles if seq38[j-1] == alleles[0] else alleles[::-1]
    ids = {name for chrom, pos, name, ref, alt, *_ in records(args.markers)
           if chrom == "chrY" and eligible.get(int(pos)) == ref + alt and name != "."}
    content = "".join(name + "\n" for name in sorted(ids))
    check(hashlib.sha256(content.encode()).hexdigest() ==
          "03f2d54d591fc24365a0fa8e6b3b86c4abd3e0008a7768108811362d82c12dd9", "panel mismatch")
    with Path("eligible.ids").open("x") as out:
        out.write(content)
    print("Disjoint positions", len(eligible), "marker IDs", len(ids))


def audited(path, table_hash, flank_hash):
    verified, _ = read_crosswalk(path, frozen(path, table_hash))
    flank = path.with_name("flanks.tsv")
    frozen(flank, flank_hash)
    with flank.open() as f:
        supported = {r["id"]: r["strand"] for r in csv.DictReader(f, delimiter="\t")
                     if r["result"] == "supported"}
    return {k: v for k, v in verified.items() if supported.get(k) == v["strand"]}


def disjoint(folder):
    return audited(folder / "disjoint.tsv",
                   "dc0314d048d5ff0aa84ba9c679133efa9ef23c81ea7d8cce57af639d8c17d678",
                   "704558ca8795b0094e3302cf293f9d6746840994aae4ea287f495efd0b56313d")


def panel(chain):
    selected = disjoint(Path("."))
    by_pos = {int(v["hg38"][1]): k for k, v in selected.items()}
    check(len(by_pos) == len(selected) == 7315, "unexpected aliases or panel size")
    links = chain_hits(chain, by_pos, 57227415, 59373566)
    labels = {}
    digest = hashlib.sha256()
    with gzip.open("hg38.vcf.gz", "rb") as f:
        for line in f:
            digest.update(line)
            if not line.startswith(b"#"):
                fields = line.decode().rstrip().split("\t")
                info = parse_info(fields[7])
                labels[fields[2]] = [info.get("HG", "."), info.get("ISOGG", ".")]
    check(digest.hexdigest() == "1b5dcdc9eb1755fc632850f54a80e555cd65f39221ec5b3967242592c5ba86cc",
          "unexpected hg38 marker definitions")
    result = {}
    for pos, name in by_pos.items():
        ((chrom, target, strand),) = links[pos]
        check(chrom == "chrY" and target not in result, "unexpected Phase 3 projection")
        aa = selected[name]["hg38"][4]
        aa37 = aa if strand == "+" else aa.translate(COMPLEMENT)
        rows = []
        for build in ("hg38", "hs1"):
            c, p, ref, alt, ancestral = selected[name][build]
            rows.append([c, p, name, ref, alt, ancestral, *labels[name], ".", ".", ".", "."])
        roots = {top_level_clade(t) for t in row_candidates(rows[0])} - {""}
        result[target] = aa37, rows, roots
    return result


def yleaf_paths(folder, positions):
    records = {key: rows[0] for key, (_, rows, _) in positions.items()}
    paths = branch.yleaf_paths(folder, records)
    check(len(paths) == 951, "unexpected Yleaf marker intersection")
    return paths


def path_replay(voting, selected):
    print("Mapped loci", len(voting), "nodes", len({sites[0].path for sites, _ in voting}))
    for weight, discount in (("default", DEAM_WEIGHT), ("equal", NORMAL_WEIGHT)):
        totals = defaultdict(Counter)
        differences = Counter()
        for i, (letter, low) in enumerate(selected.values()):
            outcomes = []
            for j, build in enumerate(("hg38", "hs1")):
                decision = branch.decide(((sites[j], calls[i]) for sites, calls in voting), discount)
                winner = decision.winner
                outcomes.append((decision.reason, winner.label if winner else None))
                for group in ("all", "1K-low" if low else "other"):
                    counts = totals[build, group]
                    counts["n"] += 1
                    if winner:
                        check(winner.derived > 0 and winner.score > 0, "unsupported winner")
                        counts["resolved"] += 1
                        counts["single_derived_locus"] += winner.derived == 1
                        counts["ancestral_on_path"] += winner.ancestral > 0
                        counts["same_letter" if winner.clade == letter else "different_letter"] += 1
                    else:
                        counts["unresolved"] += 1
                        counts[decision.reason] += 1
            if outcomes[0] != outcomes[1]:
                differences["changed_outcome"] += 1
        for key, counts in totals.items():
            reasons = ("no_callable_path", "no_derived", "nonpositive", "tie")
            check(counts["same_letter"] + counts["different_letter"] == counts["resolved"]
                  and sum(counts[reason] for reason in reasons) == counts["unresolved"]
                  and counts["resolved"] + counts["unresolved"] == counts["n"], "missing outcomes")
            fields = ("n", "resolved", "same_letter", "different_letter", "single_derived_locus",
                      "ancestral_on_path", "unresolved", *reasons)
            print(weight, *key, {k: counts[k] for k in fields})
        print(weight, "changed outcome under hs1 representation", differences["changed_outcome"])


def score(args, selected):
    positions = panel(args.to37)
    paths = yleaf_paths(args.yleaf_data, positions) if args.yleaf_data else None
    voting = []
    missing = 0
    for _, pos, _, ref, alt, _, _, _, _, calls in records(args.phase3):
        site = positions.pop(int(pos), None)
        if not site:
            continue
        aa, rows, roots = site
        check(aa in (ref, alt), "incompatible ancestral allele")
        states = {"0": "ancestral" if ref == aa else "derived",
                  "1": "ancestral" if alt == aa else "derived", ".": "nocall"}
        gt = calls.split("\t")
        calls = [states[gt[i]] for i in selected]
        missing += calls.count("nocall")
        if args.historical:
            if roots:
                voting.append((rows, roots, calls))
        else:
            path = paths.get(int(pos), ()) if paths is not None else branch.label_path(*rows[0][6:8])
            if path:
                voting.append(([branch.site(row, path) for row in rows], calls))
    check(not positions, "incomplete Phase 3 panel")
    if not args.historical:
        print("Missing GTs across full panel", missing)
        return path_replay(voting, selected)
    sizes = Counter(root for _, roots, _ in voting for root in roots)
    print("Voting loci", len(voting), "missing GTs across full panel", missing,
          "loci per clade", sorted(sizes.values()))
    totals = defaultdict(Counter)
    changes = Counter()
    for i, (letter, low) in enumerate(selected.values()):
        baseline = {}
        supported = any(letter in roots and calls[i] == "derived" for _, roots, calls in voting)
        for j, build in enumerate(("hg38", "hs1")):
            # One Phase 3 state per site. Only the marker representation changes.
            _, models = tally([rows[j] + [calls[i]] for rows, _, calls in voting])
            for unit, model in models.items():
                for weight, discount in (("default", DEAM_WEIGHT), ("equal", NORMAL_WEIGHT)):
                    lead = next(ranking(model.clades, discount))
                    if j == 0:
                        baseline[unit, weight] = lead.label
                    else:
                        changes[unit, weight] += lead.label != baseline[unit, weight]
                        continue
                    for group in ("all", "1K-low" if low else "other"):
                        totals[unit, weight, group].update(
                            n=1, letter_match=lead.label == letter, reference_supported=supported,
                            positive=lead.score > 0, no_derived=lead.derived_votes == 0,
                            score_tie=lead.score_tie_size > 1, evidence_tie=lead.evidence_tie_size > 1,
                            one_site=sizes[lead.label] == 1,
                            changed=lead.label != baseline["candidate", "default"])
    for key, counts in totals.items():
        print(*key, dict(counts))
    print("Changed winners under hs1 representation", dict(changes))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bigtree", type=Path, required=True, help="pathPhynder data/BigTree_Y")
    parser.add_argument("--phase3", type=Path, required=True)
    parser.add_argument("--to37", type=Path, required=True, help="hg38ToHg19 chain")
    modes = parser.add_subparsers(dest="mode", required=True)
    prep = modes.add_parser("prepare", help="write eligible.ids in the working directory")
    for option in ("ref37", "ref38", "markers", "to38"):
        prep.add_argument("--" + option, type=Path, required=True)
    replay = modes.add_parser("score", help="use the audited marker files in the working directory")
    choice = replay.add_mutually_exclusive_group()
    choice.add_argument("--historical", action="store_true", help="reproduce old pooled scores only")
    choice.add_argument("--yleaf-data", type=Path, help="use frozen Yleaf hg38 marker tree and data")
    args = parser.parse_args()
    try:
        frozen(args.phase3, PHASE3_SHA256)
        frozen(args.to37, TO37_SHA256)
        selected, tree37, tree38 = cohort(args.bigtree, args.phase3)
        if args.mode == "prepare":
            frozen(args.to38, TO38_SHA256)
            frozen(args.markers, HG38_MARKERS_SHA256)
            prepare(args, tree37, tree38)
        else:
            score(args, selected)
    except (OSError, ValueError) as exc:
        parser.exit(1, f"ERROR: {exc}\n")


if __name__ == "__main__":
    main()
