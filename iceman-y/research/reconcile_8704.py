"""Reproduce the registered FTDNA 8704 comparison on the final Ötzi BAM."""
import argparse
import csv
import gzip
import hashlib
import json
from pathlib import Path
import re
import subprocess
import sys
import tempfile
from collections import Counter, defaultdict

import pysam

CASE = Path(__file__).resolve().parents[1]
RESULTS = CASE / "results"
sys.path.insert(0, str(CASE.parent / "annotate"))
from ylib import mapq_audit, mutation_class, site_call, site_qc

BLOCKS = ("G-PF3239", "G-PF3178", "G-Z6209", "G-L166", "G-Z6215")
EXTRACTS = {"1412E2": ("D2049", "D2050"), "1412E3": ("D2051", "D2052")}
LIBS = [lib for pair in EXTRACTS.values() for lib in pair]
GROUPS = ["pooled", *EXTRACTS, *LIBS]
COHORTS = {"testB": "swiss", "testB_unhedged": "unhedged", "testC": "testC"}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def table(path):
    with open(path) as f:
        yield from csv.DictReader(f, delimiter="\t")


def write(path, rows):
    with path.open("w") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def panel(tree, index):
    with tree.open("rb") as f:
        require(hashlib.file_digest(f, "sha256").hexdigest() ==
                "4e9904c75820cc755ae929346c4599cedc03fcaa184af50ed052b84711c091f0",
                "expected FTDNA 8704")
    with index.open("rb") as f:
        require(hashlib.file_digest(f, "sha256").hexdigest() ==
                "e9b32009cd6ccc56f73af925b3d77f5f5b85429202a9a3c977a862f457a7606f",
                "expected the July marker index")
    with tree.open() as f:
        nodes = {n["name"]: n for n in json.load(f)["allNodes"].values()
                 if n["name"] in BLOCKS}
    names = {v["variant"] for n in nodes.values() for v in n["variants"]}
    local = defaultdict(set)
    with gzip.open(index, "rt") as f:
        for line in f:
            name, chrom, pos, a, d, _ = line.split("\t", 5)
            if name in names and chrom == "chrY":
                local[name].add((int(pos), a, d))
    sites = {}
    parent = None
    for block in BLOCKS:
        node = nodes[block]
        if parent:
            require(node["parentId"] == parent, block)
        parent = node["haplogroupId"]
        for v in node["variants"]:
            name, signed = v["variant"], v["position"]
            require(len(local[name]) == 1, name)
            (pos, a, d), = local[name]
            require((a, d) == (v["ancestral"], v["derived"]) and
                    (signed == pos or signed < 0 and name in ("Z6483", "Z6208")), name)
            require(pos not in sites and pos > 0, name)
            sites[pos] = dict(block=block, marker=name, ftdna_pos=signed, hg38=pos,
                              change=f"{a}>{d}", mutation=mutation_class(a, d))
    return sites


def split_bam(bam, sites, tmp):
    """Slice the existing whole-genome alignments once. Preserve all MQs and flags."""
    bed = tmp / "sites.bed"
    bed.write_text("".join(f"chrY\t{p-1}\t{p}\n" for p in sorted(sites)))
    pool = tmp / "pooled.bam"
    subprocess.run(["samtools", "view", "-b", "-M", "-L", bed, "-o", pool, bam], check=True)
    with pysam.AlignmentFile(pool) as src:
        rg = {}
        for record in src.header.to_dict()["RG"]:
            ident = record["ID"]
            lib, = re.findall(r"_(D\d+)_", ident)
            require(ident not in rg and record["SM"] == ident.removeprefix("ILLUMINA-"), ident)
            rg[ident] = lib
        require(Counter(rg.values()) == Counter({lib: 9 for lib in LIBS}), "unexpected libraries")
        for read in src:
            require(read.get_tag("RG") in rg, "unassigned read")
    for group in GROUPS:
        path = tmp / f"{group}.bam"
        if group != "pooled":
            ids = [key for key, lib in rg.items() if lib in EXTRACTS.get(group, (group,))]
            (tmp / "ids").write_text("\n".join(ids) + "\n")
            subprocess.run(["samtools", "view", "-b", "-R", tmp / "ids", "-o", path, pool],
                           check=True)
        pysam.index(str(path))
        yield group, path, bed


def pileup(path, bed, sites, group):
    # With BAQ off and no -f, mpileup prints literal bases instead of dots and commas.
    cmd = ["samtools", "mpileup", "-B", "-q25", "-Q20", "-d1000", "-l", bed,
           "--no-output-ends", *(["--no-output-ins", "--no-output-del"] * 2),
           "--output-extra", "QNAME,RG", path]
    pile = {}
    templates = defaultdict(set)
    for line in subprocess.check_output(cmd, text=True).splitlines():
        chrom, pos, _, depth, bases, _, names, groups = line.split("\t")
        if int(depth) == 0:
            continue
        p = int(pos)
        require(chrom == "chrY" and len(bases) == int(depth) and p not in pile, line[:30])
        require(set(bases.upper()) <= set("ACGTN*"), "unexpected base")
        pile[p] = Counter(bases.upper())
        for base, name, rg in zip(bases.upper(), names.split(","), groups.split(","), strict=True):
            if base == sites[p]["change"][-1]:
                templates[sites[p]["marker"]].add((rg, re.sub(r"^[MFR]_", "", name)))
    rows = {}
    for p, site in sites.items():
        bases = pile.get(p, Counter())
        dp = sum(bases.values())
        a, d = (bases[b] for b in site["change"].split(">"))
        raw, zero, top = mapq_audit(str(path), "chrY", p, 60)
        rows[p] = dict(site, group=group, depth=dp, anc_reads=a, der_reads=d, other_reads=dp-a-d,
                       call=site_call(dp, a, d, site["mutation"]), raw=raw, mq0=zero, mq60=top,
                       site_qc=site_qc(100 * zero / raw if raw else None, top, 1, 1))
    left, right = templates["L166"], templates["L167"]
    overlap = dict(group=group, L166=len(left), L167=len(right), shared=len(left & right),
                   distinct=len(left | right))
    return rows, overlap


def verify(rows):
    for group, children in {"pooled": EXTRACTS, **EXTRACTS}.items():
        for p, row in rows[group].items():
            for col in ("depth", "anc_reads", "der_reads", "other_reads", "raw", "mq0", "mq60"):
                require(row[col] == sum(rows[g][p][col] for g in children), (group, p, col))
    union = set()
    for file, count in (("iceman_y_L166_evidence", 14), ("z6219_node/iceman_yfull_L166_defining", 19),
                        ("iceman_y_ftdna_block_evidence", 23), ("iceman_y_L166_subtree_exhaustive", 8)):
        matched = set()
        for old in table(RESULTS / (file + ".tsv")):
            pos = old.get("pos", old.get("chrY_pos_hg38"))
            if not pos.isdigit():
                continue
            row = rows["pooled"].get(int(pos))
            if row and row["change"] == old["anc>der"]:
                for col in ("depth", "anc_reads", "der_reads", "other_reads", "site_qc"):
                    if col in old:
                        require(str(row[col]) == old[col], (file, pos, col, row[col], old[col]))
                matched.add(row["marker"])
        require(len(matched) == count, file)
        union.update(matched)
    print(len(union), "distinct loci match the older pooled tables")


def support(site, qc, call):
    if site["ftdna_pos"] < 0:
        return "local_only"
    if qc != "pass":
        return "no_decision"
    return {"DERIVED": "D", "ancestral": "A", "DERIVED_1read_transversion": "thin_D",
            "mixed": "mixed"}.get(call, "no_decision")


def ancient(sites):
    """One cell per assayed locus. Retain the source call even when QC failed."""
    output = []
    sites_by_name = {site["marker"]: site["block"] for site in sites.values()}
    for cohort, stem in COHORTS.items():
        data = defaultdict(dict)
        for panel_name in ("backbone_control", "L166_defining", "yfull_L166_defining",
                           "Z6494_exclusion"):
            for row in table(RESULTS / cohort / f"{stem}_{panel_name}.tsv"):
                if not row["pos"].isdigit() or row["chrom"] != "chrY":
                    continue
                p = int(row["pos"])
                if p not in sites or row["anc>der"] != sites[p]["change"]:
                    continue
                sample = row["sample"]
                value = tuple(row[k] for k in ("anc_reads", "der_reads", "other_reads",
                                               "call", "site_qc"))
                require(data[sample].setdefault(p, value) == value, (sample, p))
        require(len(data) == (5 if cohort == "testB_unhedged" else 15), cohort)
        for sample, values in sorted(data.items()):
            require(len(values) == 24, (sample, len(values)))
            cells = {}
            states = {}
            for p, site in sites.items():
                name = site["marker"]
                if p in values:
                    a, d, other, call, qc = values[p]
                    states[name] = support(site, qc, call)
                    cells[name] = f"{a}/{d}/{other} {call} {qc}"
                else:
                    cells[name] = "-"
            result = dict(cohort=cohort, sample=sample)
            result["intermediate"] = (any(states.get(m) == "D" for m in ("Z6219", "FGC5671"))
                                      and any(states.get(m) == "A" for m in ("L166", "L167")))
            for block in BLOCKS:
                result[block] = ",".join(f"{m}={states[m]}" for m in states
                                         if states[m] not in ("no_decision", "local_only")
                                         and sites_by_name[m] == block) or "-"
            output.append({**result, **cells})
    return output


def read_details(sample, bam, expected):
    """Audit the contributing fragments at the selected simple SNPs, without exporting names."""
    identifiers = {}
    with pysam.AlignmentFile(bam) as src:
        for marker, (p, counts) in expected.items():
            obs = Counter()
            for read in src.fetch("chrY", p-1, p):
                if read.flag & 0xF04 or read.mapping_quality < 25:
                    continue
                q = next((q for q, r in read.get_aligned_pairs() if r == p-1), None)
                if q is None or read.query_qualities[q] < 20:
                    continue
                rg = read.get_tag("RG")
                key = (rg, re.sub(r"^[MFR]_", "", read.query_name))
                template = identifiers.setdefault(key, len(identifiers) + 1)
                lib = re.search(r"_(D\d+)_", rg).group(1) if sample == "Otzi" else rg
                base = read.query_sequence[q]
                obs[base] += 1
                d5, d3 = q, read.query_length - 1 - q
                if read.is_reverse:
                    d5, d3 = d3, d5
                yield dict(sample=sample, library=lib, template=template, marker=marker,
                           hg38=p, start=read.reference_start+1, cigar=read.cigarstring,
                           strand="-" if read.is_reverse else "+", base=base,
                           bq=read.query_qualities[q], mq=read.mapping_quality,
                           dist_5p=d5, dist_3p=d3, nm=read.get_tag("NM"), md=read.get_tag("MD"))
            # Direct inspection must agree with the filtered pileup, including overlaps.
            require(obs == counts, (sample, marker, obs, counts))


def audit_reads(args, pool):
    targets = ("Z6219", "FGC5671", "Z6134", "L166", "L167", "Z6208")
    expected = {}
    for p, row in pool.items():
        if row["marker"] in targets:
            a, d = row["change"].split(">")
            require(row["other_reads"] == 0, row["marker"])
            expected[row["marker"]] = (p, Counter({a: row["anc_reads"], d: row["der_reads"]}))
    yield from read_details("Otzi", args.bam, expected)
    for sample, bam, source, markers in (
        ("I5118", args.i5118, "testB_unhedged/unhedged", ("Z6134",)),
        ("Aesch7", args.aesch7, "testC/testC", ("L166", "L167")),
    ):
        expected = {}
        for row in table(RESULTS / (source + "_yfull_L166_defining.tsv")):
            if row["sample"] == sample and row["marker"] in markers:
                a, d = row["anc>der"].split(">")
                counts = Counter({a: int(row["anc_reads"]), d: int(row["der_reads"])})
                require(row["site_qc"] == "pass" and sum(counts.values()) == int(row["depth"]), sample)
                expected[row["marker"]] = (int(row["pos"]), counts)
        require(set(expected) == set(markers), sample)
        yield from read_details(sample, bam, expected)


def profiles(bam, work):
    """Run the existing MD-based damage diagnostic on the first 200k eligible reads per extract."""
    for group, libs in EXTRACTS.items():
        path = work / f"{group}.profile.bam"
        count = 0
        with pysam.AlignmentFile(bam) as src, pysam.AlignmentFile(path, "wb", template=src) as out:
            ids = {rg["ID"] for rg in src.header.to_dict()["RG"]
                   if any(f"_{lib}_" in rg["ID"] for lib in libs)}
            for read in src.fetch("chrY"):
                if (read.flag & 0x904 or read.mapping_quality < 25 or not read.has_tag("MD")
                        or read.get_tag("RG") not in ids):
                    continue
                out.write(read)
                count += 1
                if count == 200000:
                    break
        require(count == 200000, group)
        pysam.index(str(path))
        run = subprocess.run([sys.executable, CASE.parent / "annotate/y_read_evidence.py",
                              "--bam", path, "--damage-profile", "--max-reads", str(count)],
                             text=True, capture_output=True, check=True)
        require("200000 reads" in run.stderr, run.stderr)
        for row in csv.DictReader(run.stdout.splitlines(), delimiter="\t"):
            yield dict(extract=group, **row)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bam", type=Path, required=True)
    parser.add_argument("--i5118", type=Path, required=True)
    parser.add_argument("--aesch7", type=Path, required=True)
    parser.add_argument("--tree", type=Path, required=True)
    parser.add_argument("--index", type=Path, default=CASE.parent / "resources/marker_index.tsv.gz")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    sites = panel(args.tree, args.index)
    rows, overlaps = {}, []
    with tempfile.TemporaryDirectory() as work:
        for group, path, bed in split_bam(args.bam, sites, Path(work)):
            rows[group], overlap = pileup(path, bed, sites, group)
            overlaps.append(overlap)
        damage = list(profiles(args.bam, Path(work)))
    verify(rows)
    evidence = []
    for p, site in sites.items():
        for group in GROUPS:
            row = rows[group][p]
            qc = row["site_qc"] if rows["pooled"][p]["site_qc"] == "pass" else "pooled_fail"
            row["support"] = support(site, qc, row["call"])
            evidence.append(row)
    others = ancient(sites)
    reads = list(audit_reads(args, rows["pooled"]))
    args.out.mkdir(parents=True, exist_ok=True)
    write(args.out / "otzi.tsv", evidence)
    write(args.out / "templates.tsv", overlaps)
    write(args.out / "ancient.tsv", others)
    write(args.out / "reads.tsv", reads)
    write(args.out / "damage.tsv", damage)


if __name__ == "__main__":
    main()
