#!/usr/bin/env python3
"""Score ltr_solo-style calls against truth. FROZEN 2026-12-17: do not change while tuning the caller.

calls: TSV with chrom start end (1-based closed) and, if present, confidence. truth: TSV of plant.py (0-based half-open).
A solo is found when a call overlaps it reciprocally by >= 90%. Elements whose LTR length is within 10% of the median of
their family's elements with domains (>= 3) are 'well bounded'; the others may carry wrong LTR ends from the annotation,
which makes their truth doubtful, so both recalls are given. 'no relative': no other copy of the family was annotated.
"""
import argparse
import bisect
import collections
import os
import statistics
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src"))
from ltr_solo.io import read_peel  # noqa: E402

K = ((0, .02), (.02, .05), (.05, .1), (.1, 9))


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("calls")
    p.add_argument("truth")
    p.add_argument("--source", required=True, help="LTR_peel prefix the truth was planted from")
    p.add_argument("--after", required=True, help="LTR_peel prefix the caller was given")
    a = p.parse_args()
    L = collections.defaultdict(list)
    for e in read_peel(a.source):
        if e.domains:
            L[e.family].append(e.l5)
    left = collections.Counter(e.family for e in read_peel(a.after))
    T = collections.defaultdict(list)
    for line in list(open(a.truth))[1:]:
        x = line.rstrip("\n").split("\t")
        m = statistics.median(L[x[6]]) if len(L[x[6]]) >= 3 else 0
        T[x[0]].append((int(x[1]), int(x[2]), x[3], float(x[4]), abs(int(x[5]) - m) <= .1 * m, left[x[6]] > 0))
    for v in T.values():
        v.sort()
    with open(a.calls) as fh:
        h = fh.readline().rstrip("\n").split("\t")
        C = [dict(zip(h, l.rstrip("\n").split("\t"))) for l in fh]
    tiers = [("high",), ("high", "medium"), ("high", "medium", "low")] if "confidence" in h else [None]
    S = [(c, t) for c, v in T.items() for t in v if t[2] == "solo"]
    for tr in tiers:
        got, dec, n, hit = set(), collections.Counter(), 0, set()
        for x in C:
            if tr and x["confidence"] not in tr:
                continue
            n += 1
            c, s, e = x["chrom"], int(x["start"]) - 1, int(x["end"])
            v = T.get(c, [])
            i = bisect.bisect_left(v, (e,))
            for t in v[max(0, i - 3):i]:
                ov = min(e, t[1]) - max(s, t[0])
                if ov <= 0:
                    continue
                if t[2] == "solo":
                    if ov >= .9 * max(e - s, t[1] - t[0]):
                        got.add((c, t))
                elif ov > .5 * (e - s):
                    hit.add((c, t))
        for _, t in hit:
            dec[t[2]] += 1
        rec = lambda U: f"{sum(u in got for u in U) / max(1, len(U)):.3f} ({len(U)})"
        W = [u for u in S if u[1][4] and u[1][5]]
        print(f"{'+'.join(tr) if tr else 'all':16s} calls {n}  recall all {rec(S)}  with a relative {rec([u for u in S if u[1][5]])}  "
              f"well bounded {rec(W)}")
        print(" " * 17 + "well bounded by K2P " + "  ".join(f"{p}-{q}: {rec([u for u in W if p <= u[1][3] < q])}" for p, q in K))
        print(" " * 17 + "decoys called " + "  ".join(f"{k} {dec[k]}/{sum(t[2] == k for v in T.values() for t in v)}" for k in ("truncated", "partial")))


if __name__ == "__main__":
    main()
