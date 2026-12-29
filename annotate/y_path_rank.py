#!/usr/bin/env python3
"""
Rank Y-haplogroup candidates from marker status tables.

Input: *.marker_status.tsv from y_haplo_from_markers.py
Columns:
  1 CHROM
  2 POS
  3 ID
  4 REF
  5 ALT
  6 AA
  7 HG
  8 ISOGG
  9 GT
 10 GQ
 11 DP
 12 SOURCE
 13 STATUS
 14 REASON (optional; newer resolver outputs)
"""

from __future__ import annotations

import argparse
import csv
import re
from collections import defaultdict
from pathlib import Path
from typing import List, Set

import ytree
import y_branch_score as branch
from marker_provenance import companion_path, protect_outputs


DEAM_WEIGHT = 0.5
NORMAL_WEIGHT = 1.0
ANCESTRAL_WEIGHT = -1.0


NOISE_PATTERNS = (
    "unknown",
    "not_listed",
    "notlisted",
    "removedfrom",
    "approx.",
    "aprrox.",
    "approx_",
    "approx",
)


def is_deamination_transition(ref: str, alt: str) -> bool:
    return (ref == "C" and alt == "T") or (ref == "G" and alt == "A")


def is_transition(ref: str, alt: str) -> bool:
    return (ref, alt) in {("A", "G"), ("G", "A"), ("C", "T"), ("T", "C")}


def normalize_token(token: str) -> str:
    t = token.strip().strip('"').strip("'")
    t = t.replace("Approx._hg:_", "")
    t = t.replace("Aprrox._hg:_", "")
    t = t.replace("Approx._Hg:_", "")
    t = t.replace("Approx._", "")
    t = t.replace("_", "")
    t = t.replace(" ", "")
    t = t.replace("(", "")
    t = t.replace(")", "")
    return t


def tokenize_labels(hg: str, isogg: str, clade_prefix: str) -> List[str]:
    raw = ",".join([hg or "", isogg or ""])
    parts = re.split(r"[;,>]", raw)
    out: List[str] = []
    for p in parts:
        t = normalize_token(p)
        if not t or t == ".":
            continue
        low = t.lower()
        if any(np in low for np in NOISE_PATTERNS):
            continue
        if "&" in t or "|" in t:
            continue
        if not t.startswith(clade_prefix):
            continue
        # Reject long free-text labels accidentally starting with the prefix.
        # Keep short alpha labels (e.g. CT, IJK, NO) and normal alphanumeric/hyphen clade tokens.
        if re.fullmatch(r"[A-Za-z]+", t) and len(t) > 3:
            continue
        out.append(t)
    return out


def hierarchical_prefixes(token: str, clade_prefix: str) -> List[str]:
    """
    Return path-like prefixes for tokens that look hierarchical (e.g. G2a2a1a2a1a1b).
    For label-like SNP names (e.g. G-Z6208), return [token].
    """
    t = token.rstrip("~*")
    prefixes: List[str] = []

    # Case: G2a-L91 -> include base hierarchy from G2a and the full label token.
    m_hy = re.match(rf"^({re.escape(clade_prefix)}[0-9A-Za-z]+)-", t)
    if m_hy:
        base = m_hy.group(1)
        prefixes.extend(hierarchical_prefixes(base, clade_prefix))
        prefixes.append(t)
        return list(dict.fromkeys(prefixes))

    # Pure hierarchical ISOGG-like token.
    m = re.match(rf"^{re.escape(clade_prefix)}([0-9A-Za-z]+)$", t)
    if not m:
        return [t]
    suffix = m.group(1)
    cur = clade_prefix
    prefixes.append(cur)
    for part in re.findall(r"[0-9]+|[A-Za-z]+", suffix):
        cur += part
        prefixes.append(cur)
    return list(dict.fromkeys(prefixes))


def id_based_label(row_id: str, labels: List[str]) -> str:
    """
    Build a synthetic SNP label like I-Y47125 from marker ID when row labels are coarse
    (e.g. HG=I1) and the ID itself carries the informative SNP name.
    """
    rid = (row_id or "").strip().strip('"')
    if not rid or rid == ".":
        return ""
    # Keep first token if IDs are compound.
    rid = rid.split(";")[0].split(",")[0]
    if not re.fullmatch(r"[A-Za-z][A-Za-z0-9]{1,20}", rid):
        return ""

    tops = {top_level_clade(t) for t in labels}
    tops.discard("")
    if len(tops) != 1:
        return ""
    top = next(iter(tops))
    if rid.startswith(f"{top}-"):
        return rid
    if rid.startswith(top) and len(rid) > 1 and rid[1].isdigit():
        return rid
    return f"{top}-{rid}"


def top_level_clade(token: str) -> str:
    t = token.strip().strip('"').rstrip("~*")
    m = re.match(r"^([A-T])", t)
    if not m:
        return ""
    return m.group(1)


def row_candidates(row, prefix=""):
    """Empty prefix expands each automatic label from its own top-level clade."""
    labels = tokenize_labels(row[6], row[7], prefix)
    if not labels:
        return set()
    candidates = set()
    for label in labels:
        root = prefix or top_level_clade(label)
        if root:
            candidates.update(hierarchical_prefixes(label, root))
    synth = id_based_label(row[2], labels)
    if synth:
        candidates.add(synth)
    return candidates


def rank_key(label, score, derived, ancestral):
    """Descending order for both clade selection and candidate ranking."""
    return score, derived, -ancestral, label


def candidate_style(token: str) -> str:
    t = token.rstrip("~*")
    if re.fullmatch(r"[A-T]", t):
        return "path"
    if re.fullmatch(r"[A-T][0-9A-Za-z]+", t):
        return "path"
    if re.fullmatch(r"[A-T][0-9A-Za-z]*-[A-Za-z0-9]+", t):
        return "snp_label"
    return "mixed"


def parse_int_field(value: str) -> int | None:
    v = (value or "").strip()
    if not v or v == ".":
        return None
    try:
        return int(float(v))
    except ValueError:
        return None


def main() -> int:
    ap = argparse.ArgumentParser(description="Rank clade paths from marker status rows.")
    ap.add_argument("--input", required=True, help="marker_status.tsv from y_haplo_from_markers.py")
    ap.add_argument("--out", required=True, help="output TSV")
    ap.add_argument("--yleaf-data", type=Path, help="frozen Yleaf data directory for explicit automatic topology")
    ap.add_argument("--crosswalk", type=Path, help="verified crosswalk for the Yleaf hg38 marker join")
    ap.add_argument("--assembly", choices=("hg38", "hs1"))
    ap.add_argument("--clade-report", type=Path,
                    help="write selected prefix, callable rows/loci and automatic votes as TSV")
    ap.add_argument("--clade-prefix", default="G", help="target clade prefix (default: G)")
    ap.add_argument(
        "--auto-clade",
        action="store_true",
        help="infer top-level clade (A-T) from marker evidence, then rank within it",
    )
    ap.add_argument(
        "--deam-derived-weight",
        type=float,
        default=DEAM_WEIGHT,
        help="weight for derived C>T / G>A markers (default: 0.5)",
    )
    ap.add_argument(
        "--normal-derived-weight",
        type=float,
        default=NORMAL_WEIGHT,
        help="weight for other derived markers (default: 1.0)",
    )
    ap.add_argument(
        "--ancestral-weight",
        type=float,
        default=ANCESTRAL_WEIGHT,
        help="weight for ancestral markers at candidate labels (default: -1.0)",
    )
    ap.add_argument(
        "--nocall-weight",
        type=float,
        default=0.0,
        help="weight for nocall/filtered markers at candidate labels (default: 0.0)",
    )
    ap.add_argument(
        "--tree",
        help="local tree TSV for placement and, with --auto-clade, defining-marker path ranking",
    )
    ap.add_argument(
        "--tree-out",
        help="per-node output TSV (default: <out> with .tree.tsv suffix)",
    )
    args = ap.parse_args()

    in_path = Path(args.input)
    if not in_path.exists():
        raise SystemExit(f"ERROR: input file not found: {in_path}")
    if not args.clade_prefix or any(c in args.clade_prefix for c in '\t\r\n"'):
        ap.error("expected a nonempty clade prefix without tabs, line breaks or quotes")
    out_path = Path(args.out)
    tree_out = Path(args.tree_out) if args.tree_out else out_path.with_suffix(
        out_path.suffix + ".tree.tsv")
    outputs = [out_path] + ([tree_out] if args.tree else [])
    if args.clade_report:
        outputs.append(args.clade_report)
    protected = [p for p in (in_path, companion_path(in_path), args.tree) if p]
    paths = None
    data = None
    if args.yleaf_data or args.crosswalk or args.assembly:
        if args.tree:
            ap.error("choose either --tree or --yleaf-data")
        if not (args.auto_clade and args.yleaf_data and args.crosswalk and args.assembly):
            ap.error("Yleaf ranking requires --auto-clade --yleaf-data --crosswalk --assembly")
        import marker_crosswalk
        from compare_marker_status_sets import load_rows
        from marker_provenance import fingerprint, verify_companion

        protected.extend([args.crosswalk, marker_crosswalk.companion(args.crosswalk),
                          *branch.yleaf_files(args.yleaf_data)])
        try:
            verified, meta = marker_crosswalk.read_crosswalk(args.crosswalk, fingerprint(args.crosswalk))
            if "derivation" not in meta:
                ap.error("use the second audit from a matched marker panel")
            data, _, panel, cols = load_rows(in_path, "id", "error", None, None)
            resolver = verify_companion(in_path, fingerprint(in_path), panel, cols, required=True)
            marker_crosswalk.check_dataset("ranking", args.assembly, resolver, data, verified, verified, meta)
            paths = branch.matched_paths(args.yleaf_data, verified)
        except (ValueError, OSError, csv.Error) as exc:
            ap.error(str(exc))
    try:
        protect_outputs(outputs, protected)
    except ValueError as exc:
        ap.error(str(exc))

    scorer = None
    if args.tree:
        try:
            scorer = ytree.TreeScorer(ytree.load_tree(args.tree), name=in_path.name)
        except ytree.TreeError as exc:
            raise SystemExit(f"ERROR: {exc}")

    parse_prefix = "" if args.auto_clade else args.clade_prefix

    derived_total = defaultdict(int)
    derived_transversion = defaultdict(int)
    derived_deamination = defaultdict(int)
    ancestral_total = defaultdict(int)
    nocall_total = defaultdict(int)
    ambiguous_total = defaultdict(int)
    other_total = defaultdict(int)
    score_total = defaultdict(float)
    derived_dp_sum = defaultdict(int)
    derived_dp_n = defaultdict(int)
    derived_dp_max = defaultdict(int)
    derived_gq_sum = defaultdict(int)
    derived_gq_n = defaultdict(int)
    candidates_seen: Set[str] = set()
    auto_rows = []
    callable_rows = defaultdict(int)
    callable_loci = defaultdict(set)

    with in_path.open("r", encoding="utf-8", newline="") as fh:
        reader = data.values() if data is not None else csv.reader(fh, delimiter="\t")
        for row in reader:
            if len(row) < 13:
                continue
            ref = row[3]
            alt = row[4].split(",")[0]
            row_id = row[2]
            gq = parse_int_field(row[9])
            dp = parse_int_field(row[10])
            status = row[12]

            # Before the label filter: tree scoring must see rows whose HG/ISOGG
            # fields are blank or unparseable, since a marker's node comes from
            # the tree file and not from the row's label.
            if scorer is not None:
                scorer.add(row_id, ytree.status_from_call(status),
                           transversion=not is_transition(ref, alt))

            if args.auto_clade:
                if status in {"derived", "ancestral"}:
                    auto_rows.append(row)
                continue
            cand_for_row = row_candidates(row, parse_prefix)
            if not cand_for_row:
                continue

            deam = is_deamination_transition(ref, alt)
            transv = not is_transition(ref, alt)
            derived_weight = args.deam_derived_weight if deam else args.normal_derived_weight
            row_clades = set()

            for c in cand_for_row:
                if not c.startswith(parse_prefix):
                    continue
                candidates_seen.add(c)
                if status == "derived":
                    derived_total[c] += 1
                    score_total[c] += derived_weight
                    if dp is not None:
                        derived_dp_sum[c] += dp
                        derived_dp_n[c] += 1
                        if dp > derived_dp_max[c]:
                            derived_dp_max[c] = dp
                    if gq is not None:
                        derived_gq_sum[c] += gq
                        derived_gq_n[c] += 1
                    if deam:
                        derived_deamination[c] += 1
                    if transv:
                        derived_transversion[c] += 1
                elif status == "ancestral":
                    ancestral_total[c] += 1
                    score_total[c] += args.ancestral_weight
                elif status in {"nocall", "filtered"}:
                    nocall_total[c] += 1
                    score_total[c] += args.nocall_weight
                elif status == "ambiguous":
                    ambiguous_total[c] += 1
                else:
                    other_total[c] += 1

                if status in {"derived", "ancestral"}:
                    row_clades.add(parse_prefix)
            for tc in row_clades:
                callable_rows[tc] += 1
                callable_loci[tc].add((row[0], row[1]))

    effective_prefix = args.clade_prefix
    if args.auto_clade:
        supported = None
        mode = "yleaf" if paths is not None else "labels"
        if scorer:
            mode = "local"
            tree = scorer.tree
            paths = {}
            for row in auto_rows:
                # Follow TreeScorer's first known alias and defining-marker policy.
                hit = next((tree.lookup(m) for m in ytree.marker_names(row[2]) if m in tree.markers), None)
                if hit and hit[1] == ytree.ROLE_DEFINING and tree.nodes[hit[0]].status != "refuted":
                    paths[row[2]] = tuple(tree.path_nodes(hit[0]))
            supported = {node for node in tree.nodes if scorer.supported(node)
                         and tree.nodes[node].status in ytree.DECISIVE_STATUSES}
        try:
            evidence = list(branch.observations(auto_rows, paths))
            decision = branch.decide(((s, r[12]) for s, r in evidence), args.deam_derived_weight,
                                     args.normal_derived_weight, args.ancestral_weight, supported)
        except ValueError as exc:
            ap.error(str(exc))
        winner = decision.winner
        effective_prefix = winner.clade if winner else "."
        print(f"Automatic path: {decision.reason} clade={effective_prefix} "
              f"path={winner.label if winner else '.'} tied={decision.tied}")
        by_node = defaultdict(list)
        for marker, row in evidence:
            by_node[marker.path[-1]].append(row)
        ranked = []
        for entry in decision.paths:
            if not winner or not entry.eligible or entry.clade != effective_prefix:
                continue
            c = entry.label
            ranked.append(c)
            score_total[c] = entry.score
            derived_total[c] = entry.derived
            ancestral_total[c] = entry.ancestral
            derived_deamination[c] = entry.damage
            for node in entry.path:
                for row in by_node[node]:
                    if row[12] != "derived":
                        continue
                    derived_transversion[c] += int(not is_transition(*row[3:5]))
                    dp, gq = parse_int_field(row[10]), parse_int_field(row[9])
                    if dp is not None:
                        derived_dp_sum[c] += dp
                        derived_dp_n[c] += 1
                        derived_dp_max[c] = max(derived_dp_max[c], dp)
                    if gq is not None:
                        derived_gq_sum[c] += gq
                        derived_gq_n[c] += 1
    else:
        ranked = sorted(candidates_seen,
                        key=lambda c: rank_key(c, score_total[c], derived_total[c], ancestral_total[c]),
                        reverse=True)

    with out_path.open("w", encoding="utf-8", newline="") as out:
        w = csv.writer(out, delimiter="\t")
        w.writerow(
            [
                "candidate",
                "score",
                "derived_total",
                "derived_transversion",
                "derived_deamination",
                "ancestral_total",
                "nocall_total",
                "ambiguous_total",
                "other_total",
                "net_support",
                "support_ratio",
                "derived_dp_sum",
                "derived_dp_mean",
                "derived_dp_max",
                "derived_gq_mean",
                "label_style",
            ]
        )
        for c in ranked:
            anc = ancestral_total[c]
            der = derived_total[c]
            dp_mean = (derived_dp_sum[c] / derived_dp_n[c]) if derived_dp_n[c] else 0.0
            gq_mean = (derived_gq_sum[c] / derived_gq_n[c]) if derived_gq_n[c] else 0.0
            w.writerow(
                [
                    c,
                    f"{score_total[c]:.3f}",
                    der,
                    derived_transversion[c],
                    derived_deamination[c],
                    anc,
                    nocall_total[c],
                    ambiguous_total[c],
                    other_total[c],
                    der - anc,
                    f"{(der / (anc + 1.0)):.3f}",
                    derived_dp_sum[c],
                    f"{dp_mean:.3f}",
                    derived_dp_max[c],
                    f"{gq_mean:.3f}",
                    candidate_style(c),
                ]
            )

    print(f"Done. wrote {out_path}")

    if scorer is not None:
        with tree_out.open("w", encoding="utf-8", newline="") as fh:
            tw = csv.writer(fh, delimiter="\t")
            tw.writerow(ytree.NODE_COLUMNS)
            tw.writerows(scorer.rows())
        print(f"Tree: {scorer.tree.path} -- placement {scorer.summary()}")
        for t in scorer.terminal():
            print(f"  path: {scorer.ladder(t)}")
            unpublished = [n for n in scorer.tree.path_nodes(t)
                           if scorer.tree.nodes[n].status != "published"]
            if unpublished:
                print("  NOTE: routes through node(s) no published tree carries: "
                      + ", ".join(unpublished))
        if scorer.excluded():
            print("  excluded (ancestral): " + ", ".join(
                f"{n} {scorer.def_ancestral[n]}/{scorer.def_derived[n]}"
                for n in scorer.excluded()))
        if scorer.conflicts():
            print("  CONFLICT at defining markers: " + ", ".join(scorer.conflicts()))
        print(f"  ({ytree.STATUS_LEGEND})")
        print(f"Done. wrote {tree_out}")

    if args.clade_report:
        with args.clade_report.open("w", encoding="utf-8", newline="") as fh:
            report = csv.writer(fh, delimiter="\t", lineterminator="\n")
            report.writerow(["clade", "selected", "callable_rows", "callable_loci",
                             "derived_votes", "ancestral_votes", "vote_score", "decision",
                             "score_tie_size", "path", "topology"])
            if args.auto_clade:
                best = {}
                for entry in decision.paths:
                    best.setdefault(entry.clade, entry)
                for tc, entry in sorted(best.items()):
                    n = entry.derived + entry.ancestral
                    report.writerow([tc, int(tc == effective_prefix), n, n, entry.derived,
                                     entry.ancestral, f"{entry.score:.3f}", decision.reason,
                                     decision.tied, entry.label, mode])
                if not best:
                    report.writerow([".", 0, 0, 0, 0, 0, ".", decision.reason, 0, ".", mode])
            else:
                report.writerow([effective_prefix, 0, callable_rows[effective_prefix],
                                 len(callable_loci[effective_prefix]), ".", ".", ".", "manual",
                                 ".", ".", "manual"])

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
