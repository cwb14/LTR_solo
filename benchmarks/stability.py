#!/usr/bin/env python3
"""How much the calls change when the input annotation changes a little.

Annotations of the same genome by different tools, or by one tool with other settings, differ by far more than a few
percent of their elements. Calls that change when 2% of the intact elements are left out are therefore not robust.

  1. stability.py leave-out <annotation> <out> [--fraction 0.02] [--seed 1]
     writes the annotation with a random share of its intact elements left out (rows shuffled), and <out>.left_out.tsv
  2. run ltr_solo on the full and on the reduced annotation
  3. stability.py compare <full run> <reduced run> --left-out <out>.left_out.tsv

The annotation is an LTR_peel prefix (<prefix>_depth*_clean_ltr.tsv) or a GFF3 file, as for ltr_solo --ltr. Repeat with
several seeds: the spread between seeds is the noise level of the numbers.
"""
import argparse
import bisect
import collections
import csv
import glob
import gzip
import random
import re
import sys


def leave_out(ann: str, out: str, fraction: float, seed: int) -> None:
    rng = random.Random(seed)
    if re.search(r"\.gff3?(\.gz)?$", ann, re.I):
        spans = _leave_out_gff3(ann, out, fraction, rng)
    else:
        spans = _leave_out_peel(ann, out, fraction, rng)
    with open(out + ".left_out.tsv", "w") as fo:                 # 1-based closed, as in GFF3 and LTR_peel ids
        fo.writelines(f"{c}\t{a}\t{b}\n" for c, a, b in sorted(spans))
    print(f"{len(spans)} intact elements left out (seed {seed}); list in {out}.left_out.tsv", file=sys.stderr)


def _leave_out_peel(prefix: str, out: str, fraction: float, rng: random.Random) -> list[tuple[str, int, int]]:
    files = sorted(glob.glob(glob.escape(prefix) + "_depth[0-9]*_clean_ltr.tsv"))
    if not files:
        sys.exit(f"no LTR_peel tables {prefix}_depth*_clean_ltr.tsv")
    tables = {}
    for f in files:
        with open(f) as fh:
            head = fh.readline()
            col = head.lstrip("#").rstrip("\n").split("\t").index("seq_id")
            tables[f] = (head, [(line.rstrip("\n").split("\t")[col], line) for line in fh])
    ids = sorted({i for _, rows in tables.values() for i, _ in rows})
    drop = set(rng.sample(ids, round(fraction * len(ids))))
    for f, (head, rows) in tables.items():
        keep = [line for i, line in rows if i not in drop]
        rng.shuffle(keep)
        with open(out + f[len(prefix):], "w") as fo:
            fo.write(head)
            fo.writelines(keep)
    spans = []
    for i in drop:
        m = re.match(r"(.+):(\d+)-(\d+)", i)
        if m:
            spans.append((m[1], int(m[2]), int(m[3])))
    return spans


def _leave_out_gff3(path: str, out: str, fraction: float, rng: random.Random) -> list[tuple[str, int, int]]:
    """An element is a feature with exactly two long_terminal_repeat children, as ltr_solo reads it. Leaving it out
    removes its line and every line below it."""
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt") as fh:
        lines = fh.read().split("\n##FASTA")[0].splitlines(keepends=True)
    parent, ltrs = {}, collections.defaultdict(list)
    for line in lines:
        c = line.rstrip("\n").split("\t")
        if line.startswith("#") or len(c) < 9:
            continue
        att = dict(x.split("=", 1) for x in c[8].split(";") if "=" in x)
        for p in filter(None, att.get("Parent", "").split(",")):
            if "ID" in att:
                parent[att["ID"]] = p
            if c[2] == "long_terminal_repeat":
                ltrs[p].append((c[0], int(c[3]), int(c[4])))
    elements = sorted(p for p, v in ltrs.items() if len(v) == 2 and v[0][0] == v[1][0])
    drop = set(rng.sample(elements, round(fraction * len(elements))))

    def gone(i: str | None) -> bool:
        seen = set()
        while i and i not in seen:
            if i in drop:
                return True
            seen.add(i)
            i = parent.get(i)
        return False

    head, body = [], []
    for line in lines:
        c = line.rstrip("\n").split("\t")
        if line.startswith("#") or len(c) < 9:
            (head if not body else body).append(line)
            continue
        att = dict(x.split("=", 1) for x in c[8].split(";") if "=" in x)
        if not (gone(att.get("ID")) or any(gone(p) for p in att.get("Parent", "").split(",") if p)):
            body.append(line)
    rng.shuffle(body)
    with open(out, "w") as fo:
        fo.writelines(head + body)
    return [(ltrs[e][0][0], min(x[1] for x in ltrs[e]), max(x[2] for x in ltrs[e])) for e in drop]


def _calls(run: str, skip: dict[str, list[tuple[int, int]]]) -> dict[str, list[tuple[int, int, str, float]]]:
    """(start, end, tier, probability) per sequence, 0-based half-open. A copy takes the tier of its insertion. Places that
    overlap a left-out element are dropped."""
    with open(run + "/solo.tsv") as fh:
        rows = list(csv.DictReader((x for x in fh if not x.startswith("##")), delimiter="\t"))
    tier = {r["event"]: r["confidence"] for r in rows if r["confidence"] != "copy"}
    out = collections.defaultdict(list)
    for r in rows:
        a, b = int(r["start"]) - 1, int(r["end"])
        v = skip.get(r["chrom"], [])
        i = bisect.bisect_left(v, (b,))
        if not any(min(b, y) > max(a, x) for x, y in v[max(0, i - 50):i]):
            out[r["chrom"]].append((a, b, tier.get(r["event"], r["confidence"]), float(r["probability"])))
    for v in out.values():
        v.sort()
    return out


def _same(x, v):
    """The place of `v` that overlaps x by at least half of each, the largest overlap first; None if there is none."""
    i, best = bisect.bisect_left(v, (x[1],)), None
    for y in v[max(0, i - 40):i]:
        ov = min(x[1], y[1]) - max(x[0], y[0])
        if ov >= .5 * (x[1] - x[0]) and ov >= .5 * (y[1] - y[0]) and (best is None or ov > best[0]):
            best = (ov, y)
    return best and best[1]


def compare(full: str, other: str, left_out: str | None) -> dict[str, int]:
    skip = collections.defaultdict(list)
    if left_out:
        with open(left_out) as fh:
            for line in fh:
                c, a, b = line.split()[:3]
                skip[c].append((int(a) - 1, int(b)))
        for v in skip.values():
            v.sort()
    A, B = _calls(full, skip), _calls(other, skip)
    n = collections.Counter()
    for c, v in A.items():
        for x in v:
            if x[2] == "low":
                continue
            n["calls"] += 1
            y = _same(x, B.get(c, []))
            d = abs(x[3] - y[3]) if y else 1.0
            if y is None or y[2] == "low":
                n["lost"] += 1
                n["lost, beyond a flip"] += d >= 0.05
            elif y[2] != x[2]:
                n["other tier"] += 1
                n["other tier, beyond a flip"] += d > 0.2
    for c, v in B.items():
        for y in v:
            if y[2] == "low":
                continue
            x = _same(y, A.get(c, []))
            if x is None or x[2] == "low":
                n["gained"] += 1
                n["gained, beyond a flip"] += (abs(x[3] - y[3]) if x else 1.0) >= 0.05
    return n


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="cmd", required=True)
    a = sub.add_parser("leave-out", help="write the annotation with a random share of its intact elements left out")
    a.add_argument("annotation", help="LTR_peel prefix or GFF3 file, as given to ltr_solo --ltr")
    a.add_argument("out", help="output: an LTR_peel prefix, or a GFF3 file name")
    a.add_argument("--fraction", type=float, default=0.02, help="share of intact elements left out (default 0.02)")
    a.add_argument("--seed", type=int, default=1, help="random seed (default 1)")
    b = sub.add_parser("compare", help="how the calls of a run on the reduced annotation differ from the full run")
    b.add_argument("full", help="ltr_solo output folder, full annotation")
    b.add_argument("other", help="ltr_solo output folder, reduced annotation")
    b.add_argument("--left-out", help="<out>.left_out.tsv of leave-out: places inside these elements are ignored")
    o = p.parse_args()
    if o.cmd == "leave-out":
        leave_out(o.annotation, o.out, o.fraction, o.seed)
        return
    n = compare(o.full, o.other, o.left_out)
    t = max(1, n["calls"])
    beyond = n["lost, beyond a flip"] + n["gained, beyond a flip"] + n["other tier, beyond a flip"]
    print(f"calls (high or medium) in the full run\t{n['calls']}")
    print(f"lost (now low or not found)\t{n['lost']}\t{n['lost'] / t:.4f}")
    print(f"gained (were low or not found)\t{n['gained']}\t{n['gained'] / t:.4f}")
    print(f"other tier (high <-> medium)\t{n['other tier']}\t{n['other tier'] / t:.4f}")
    print(f"changed beyond a threshold flip\t{beyond}\t{beyond / t:.4f}")


if __name__ == "__main__":
    main()
