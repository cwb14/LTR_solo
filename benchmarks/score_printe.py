#!/usr/bin/env python3
"""Score calls against a PrinTE simulation, in which every solo-LTR is known.

calls: TSV with chrom start end (1-based closed) and, if present, confidence.
truth: elements.tsv (0-based half-open) with chrom start end kind pieces. Solos later split by another insertion are left
out of recall and never counted against a call. A call is right when it overlaps a true solo reciprocally by >= 90%,
and 'right place, wrong ends' when at least half of both overlap. Where the truth gives true ages (age_k2p_true) and
the calls carry ages, the ages of the right high- and medium-confidence calls are scored too. A solo-LTR that was in the
genome before the simulation began has no true age and is left out of that line, which says how many there were.
"""
import argparse
import bisect
import collections
import statistics


def age_accuracy(pairs):
    """pairs: (estimate, range low, range high, true age) of right calls. Median of estimate / true and the share within
    2-fold, over the true ages above zero; how often the reported range holds the true age: of all, and (share, number)
    of the estimates below 0.01."""
    held = lambda v: (sum(lo <= t <= hi for _, lo, hi, t in v) / len(v) if v else float("nan"), len(v))
    r = [e / t for e, _, _, t in pairs if t > 0]
    return {"n": len(pairs), "median_ratio": statistics.median(r) if r else float("nan"),
            "within_2fold": sum(.5 <= x <= 2 for x in r) / len(r) if r else float("nan"),
            "inside": held(pairs)[0], "inside_young": held([p for p in pairs if p[0] < .01])}


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("calls")
    p.add_argument("truth")
    p.add_argument("--exclude", default="", help="comma-separated sequences to leave out")
    a = p.parse_args()
    skip = set(a.exclude.split(","))
    solo, other = collections.defaultdict(list), collections.defaultdict(list)
    with open(a.truth) as fh:
        h = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            x = dict(zip(h, line.rstrip("\n").split("\t")))
            if x["chrom"] in skip:
                continue
            if x["kind"] == "solo":
                solo[x["chrom"]].append((int(x["start"]), int(x["end"]), int(x["n_pieces"]) == 1, float(x["age_k2p_true"]) if x.get("age_k2p_true") else None))
            else:
                for q in x["pieces"].split(";"):
                    s, e = map(int, q.split("-"))
                    other[x["chrom"]].append((s, e, x["kind"]))
    for d in (solo, other):
        for v in d.values():
            v.sort()
    n_solo = sum(t[2] for v in solo.values() for t in v)
    with open(a.calls) as fh:
        h = fh.readline().rstrip("\n").split("\t")
        C = [x for x in (dict(zip(h, l.rstrip("\n").split("\t"))) for l in fh) if x["chrom"] not in skip]

    def best(v, s, e, back):
        i = bisect.bisect_left(v, (e,))
        return max(((min(e, t[1]) - max(s, t[0]), t) for t in v[max(0, i - back):i]), default=(0, None))

    for tr in (("high",), ("medium",), ("low",), ("high", "medium")) if "confidence" in h else (None,):
        k, got, prob = collections.Counter(), set(), []
        for x in C:
            if tr and x["confidence"] not in tr:
                continue
            s, e = int(x["start"]) - 1, int(x["end"])
            prob.append(float(x.get("probability", "nan")))
            ov, t = best(solo[x["chrom"]], s, e, 40)
            r = ov / max(e - s, t[1] - t[0]) if t else 0
            if r >= .9:
                k["right"] += 1
                got.add((x["chrom"], t))
            elif r >= .5 or (t and not t[2] and ov >= .5 * (e - s)):
                k["right place, wrong ends"] += 1
            else:
                ov, t = best(other[x["chrom"]], s, e, 400)
                k["in " + (t[2] if ov > .5 * (e - s) else "background")] += 1
        n = sum(k.values())
        print(f"{'+'.join(tr) if tr else 'all':12s} calls {n}  precision {k['right'] / max(1, n):.3f}  with loose ends "
              f"{(k['right'] + k['right place, wrong ends']) / max(1, n):.3f}  stated {sum(prob) / max(1, n):.3f}  "
              f"recall {sum(t[2] for _, t in got) / max(1, n_solo):.3f} of {n_solo}  {dict(k)}")
    pairs, unknown = [], 0
    for x in C:
        if x.get("confidence") in ("high", "medium") and "NA" not in (x.get("age", "NA"), x.get("age_low", "NA"), x.get("age_high", "NA")):
            s, e = int(x["start"]) - 1, int(x["end"])           # 1-based closed -> 0-based half-open
            ov, t = best(solo[x["chrom"]], s, e, 40)
            if t and ov / max(e - s, t[1] - t[0]) >= .9:
                if t[3] is None:
                    unknown += 1
                else:
                    pairs.append((float(x["age"]), float(x["age_low"]), float(x["age_high"]), t[3]))
    if pairs:
        a = age_accuracy(pairs)
        print(f"ages         {a['n']} right calls with an age and a known true age ({unknown} more: true age not known): "
              f"estimate / true median {a['median_ratio']:.2f}, within 2-fold {a['within_2fold']:.3f}, true age inside the "
              f"reported range {a['inside']:.3f} (estimates below 0.01: {a['inside_young'][0]:.3f} of {a['inside_young'][1]})")


if __name__ == "__main__":
    main()
