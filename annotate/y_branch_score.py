"""Path-local scoring shared by automatic ranking, sensitivity and the public replay."""
from __future__ import annotations

from collections import Counter, defaultdict
from dataclasses import dataclass
from math import isfinite
import csv
import json
import re

from marker_provenance import fingerprint
from marker_schema import CALLABLE


def label_path(hg, isogg):
    """Use complete hierarchy segments. Never expand a SNP ID into a path."""
    paths = []
    for field in (hg, isogg):
        for raw in re.split("[,;>]", field.strip('"')):
            token = raw.strip(' "\'')
            match = re.fullmatch(r"([A-T](?:[0-9]+[a-z]?)*)(-[A-Za-z][A-Za-z0-9]*)?", token)
            if not match:
                continue
            base, suffix = match.groups()
            path = [base[0]]
            for part in re.findall("[0-9]+|[a-z]", base[1:]):
                path.append(path[-1] + part)
            if suffix:
                path.append(token)
            paths.append(tuple(path))
    if not paths or len({p[0] for p in paths}) != 1:
        return ()
    # Prefer the explicit hierarchy to a same-clade SNP name with no known parent.
    hierarchical = [p for p in paths if len(p) > 1 and "-" not in p[-1]]
    if hierarchical:
        paths = [p for p in paths if len(p) < 2 or "-" not in p[1]]
    longest = max(paths, key=len)
    if any(longest[:len(p)] != p for p in paths):
        return ()
    return longest


@dataclass(frozen=True)
class Site:
    path: tuple[str, ...]
    damage: bool


def site(row, path=None):
    if path is None:
        path = label_path(row[6], row[7])
    return Site(tuple(path), (row[3], row[4]) in (("C", "T"), ("G", "A")))


def observations(rows, paths=None):
    """One callable vote per compatible locus. Never transfer an alias's call."""
    grouped = defaultdict(list)
    for row in rows:
        grouped[row[0], int(row[1])].append(row)
    for coord, aliases in grouped.items():
        if len({tuple(row[3:6]) for row in aliases}) != 1:
            raise ValueError(f"incompatible REF/ALT/AA definitions at {coord}")
        calls = [row for row in aliases if row[12] in CALLABLE]
        if len({row[12] for row in calls}) > 1:
            raise ValueError(f"conflicting callable aliases at {coord}")
        mapped = {}
        for row in calls:
            entry = site(row, None if paths is None else paths.get(row[2], ()))
            if entry.path:
                mapped.setdefault(entry.path, (entry, row))
        if len(mapped) == 1:
            yield next(iter(mapped.values()))


@dataclass(frozen=True)
class PathScore:
    path: tuple[str, ...]
    score: float
    derived: int
    ancestral: int
    damage: int
    eligible: bool

    @property
    def label(self):
        return self.path[-1]

    @property
    def clade(self):
        # A name such as BT denotes an upstream branch, not clade B.
        return self.label[0] if re.match(r"^[A-T](?:$|[-0-9])", self.label) else self.label


@dataclass
class Decision:
    reason: str
    winner: PathScore | None
    tied: int
    paths: list[PathScore]


def decide(calls, discount=0.5, normal=1.0, ancestral=-1.0, supported=None):
    """Only direct endpoint support can nominate a path. Score its ancestors exactly once."""
    if not all(map(isfinite, (discount, normal, ancestral))) or ancestral > 0 or min(discount, normal) < 0:
        raise ValueError("expected finite nonnegative derived and nonpositive ancestral weights")
    direct = defaultdict(Counter)
    paths = {}
    for marker, state in calls:
        if not marker.path or state not in CALLABLE:
            continue
        node = marker.path[-1]
        paths[node] = marker.path
        direct[node][state] += 1
        if marker.damage and state == "derived":
            direct[node]["damage"] += 1

    def net(d, a, damage):
        return (d - damage) * normal + damage * discount + a * ancestral

    scores = []
    for node, path in paths.items():
        own = direct[node]
        d = a = damage = 0
        for parent in path:
            votes = direct.get(parent)
            if votes:
                d += votes["derived"]
                a += votes["ancestral"]
                damage += votes["damage"]
        total = net(d, a, damage)
        local = net(own["derived"], own["ancestral"], own["damage"])
        eligible = local > 0 and total > 0 and (supported is None or node in supported)
        scores.append(PathScore(path, total, d, a, damage, eligible))
    scores.sort(key=lambda s: (not s.eligible, -s.score, s.label))
    if not scores:
        return Decision("no_callable_path", None, 0, scores)
    if not scores[0].eligible:
        reason = "nonpositive" if any(v["derived"] for v in direct.values()) else "no_derived"
        if supported is not None and not supported and reason != "no_derived":
            reason = "tree_conflict"
        return Decision(reason, None, 0, scores)
    ties = sum(s.eligible and s.score == scores[0].score for s in scores)
    if ties > 1:
        return Decision("tie", None, ties, scores)
    return Decision("resolved", scores[0], 1, scores)


def yleaf_files(folder):
    return {folder / "hg_prediction_tables/tree.json": "b8d6da25c4061cffbb276c3839369a2e046d9677a70b06214642ce460132ce86",
            folder / "hg38/new_positions.txt": "c249a86420fb115e12348253d7bdaed061887eb5c093ab3795a1569d74c0df90"}


def yleaf_paths(folder, records):
    """Match only the frozen hg38 definitions. The key can be a verified crosswalk ID."""
    files = yleaf_files(folder)
    for path, digest in files.items():
        if fingerprint(path)["sha256"] != digest:
            raise ValueError(f"unexpected Yleaf release for {path.name}")
    tree, markers = files
    children = json.loads(tree.read_text())
    parents = {child: node for node, kids in children.items() for child in kids}
    wanted = {row[1] for row in records.values()}
    loci = defaultdict(list)
    with markers.open() as f:
        for chrom, name, node, pos, _, aa, der in csv.reader(f, delimiter="\t"):
            if chrom.lower() == "chry" and pos in wanted:
                loci[pos].append((name, node, aa, der))
    paths = {}
    for key, row in records.items():
        chrom, pos, names, ref, alt, ancestral = row[:6]
        if chrom != "chrY" or len(loci[pos]) != 1:
            continue
        name, node, aa, der = loci[pos][0]
        if (name not in names.split(",") or node not in children or
                aa != ancestral or {aa, der} != {ref, alt}):
            continue
        path = [node]
        while path[-1] in parents:
            path.append(parents[path[-1]])
        paths[key] = tuple(reversed(path))
    return paths


def matched_paths(folder, verified):
    return yleaf_paths(folder, {name: [*v["hg38"][:2], name, *v["hg38"][2:]]
                                for name, v in verified.items()})
