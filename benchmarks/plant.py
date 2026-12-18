#!/usr/bin/env python3
"""Make a benchmark genome with known solo-LTRs from a real genome and its LTR_peel run.

Random intact elements that carry protein domains (chosen without looking at their TSD) are rewritten in place as
  solo       one LTR left by a crossover at a random point of the element's own two LTRs
  truncated  one LTR and part of the internal region, the other end lost
  partial    a piece (50-90%) of one LTR
and removed from the annotation, so a caller sees a real genome, its real background, and an annotation that does not
know them. Output: genome.fa, ann_depth0_clean_ltr.tsv (same columns, lifted), truth.tsv (0-based half-open).
"""
import argparse
import os
import random
import sys
from bisect import bisect_right

import edlib

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src"))
from ltr_solo.io import open_fasta, peel_tables, read_peel  # noqa: E402


def crossover(left: str, right: str, frac: float) -> str:
    """Left LTR up to a column of the pairwise alignment, right LTR from there on."""
    n = edlib.getNiceAlignment(edlib.align(left, right, mode="NW", task="path"), left, right)
    c = int(frac * len(n["query_aligned"]))
    return (n["query_aligned"][:c] + n["target_aligned"][c:]).replace("-", "")


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--genome", required=True)
    p.add_argument("--ltr", required=True, help="LTR_peel prefix")
    p.add_argument("-o", "--out", required=True, help="output folder")
    p.add_argument("--share", type=float, nargs=3, default=(.2, .1, .05), metavar=("SOLO", "TRUNC", "PARTIAL"))
    p.add_argument("--seed", type=int, default=1)
    a = p.parse_args()
    rng = random.Random(a.seed)
    os.makedirs(a.out, exist_ok=True)
    fa = open_fasta(a.genome)
    els = read_peel(a.ltr)
    by = {}
    for e in els:
        by.setdefault(e.chrom, []).append(e)
    pick = {}
    for c, v in by.items():
        v.sort(key=lambda e: (e.start, e.end))
        reach = 0
        for i, e in enumerate(v):
            alone = e.start >= reach and (i + 1 == len(v) or v[i + 1].start >= e.end)
            reach = max(reach, e.end)
            if not (alone and e.domains and not e.nested and min(e.l5, e.l3) >= 100 and e.end - e.start > e.l5 + e.l3 + 300):
                continue
            u = rng.random()
            kind = "solo" if u < a.share[0] else "truncated" if u < sum(a.share[:2]) else "partial" if u < sum(a.share) else None
            if kind:
                pick[e.name] = (e, kind)
    shift = {}
    with open(f"{a.out}/genome.fa", "w") as fo, open(f"{a.out}/truth.tsv", "w") as ft:
        ft.write("chrom\tstart\tend\tkind\tk2p\tltr_len\tfamily\tclass\tsource\tcross\n")
        for c in fa.references:
            s, out, pos, off = fa.fetch(c), [], 0, 0
            brk, offs = [0], [0]
            for e, kind in sorted((x for x in pick.values() if x[0].chrom == c), key=lambda x: x[0].start):
                L, R, I = s[e.start:e.start + e.l5], s[e.end - e.l3:e.end], s[e.start + e.l5:e.end - e.l3]
                f = rng.random()
                if kind == "solo":
                    new = crossover(L.upper(), R.upper(), f)
                elif kind == "truncated":
                    k = int(len(I) * rng.uniform(.1, .8))
                    new = L + I[:k] if rng.random() < .5 else I[-k:] + R
                else:
                    k = int(len(L) * rng.uniform(.5, .9))
                    new = L[:k] if rng.random() < .5 else L[-k:]
                out += [s[pos:e.start], new]
                ns = e.start + off
                ft.write(f"{c}\t{ns}\t{ns + len(new)}\t{kind}\t{e.k2p}\t{e.l5}\t{e.family}\t{e.cls}\t{e.name}\t{f:.3f}\n")
                pos = e.end
                off += len(new) - (e.end - e.start)
                brk.append(e.end)
                offs.append(off)
            out.append(s[pos:])
            shift[c] = (brk, offs)
            fo.write(f">{c}\n{''.join(out)}\n")
    head = open(peel_tables(a.ltr)[0]).readline()
    with open(f"{a.out}/ann_depth0_clean_ltr.tsv", "w") as fo:
        fo.write(head)
        for f in peel_tables(a.ltr):
            with open(f) as fh:
                fh.readline()
                for line in fh:
                    sid, rest = line.split("\t", 1)
                    loc, _, cls = sid.partition("#")
                    if loc in pick:
                        continue
                    c, _, se = loc.rpartition(":")
                    st, en = map(int, se.split("-"))
                    brk, offs = shift[c]
                    d = offs[bisect_right(brk, st - 1) - 1]
                    fo.write(f"{c}:{st + d}-{en + d}#{cls}\t{rest}")
    n = {}
    for _, k in pick.values():
        n[k] = n.get(k, 0) + 1
    print("planted:", n, file=sys.stderr)


if __name__ == "__main__":
    main()
