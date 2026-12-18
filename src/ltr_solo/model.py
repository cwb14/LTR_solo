"""How sure is each call? The genome's own intact elements and a shifted-flank control answer, not fixed cutoffs.

Step 1, the family. A library family is either a mobile LTR-RT or something else the annotation picked up. Real
insertions carry a target-site duplication (TSD) far more often than chance; a false family does not. The share of a
family's candidates that are real follows from its TSD rate, between the chance rate (same search, right flank taken
100 bp further on) and the rate of intact elements of the same age. A single copy needs no TSD.
Step 2, the copy. Bayes' rule joins the family's share with the copy's own TSD, missing or present.
"""
from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass

import numpy as np

PRIOR_N = 10        # candidates' worth of weight given to the class average when a family has few candidates
HIGH, MEDIUM = 0.90, 0.50   # probability of being real: conventional 'strong' and 'more likely than not'
AGE_BINS = (0, .02, .05, .10, .20, 9)   # LTR divergence (K2P)


@dataclass(slots=True)
class Yardstick:
    """P(TSD state | real insertion, age bin) and P(TSD state | not an insertion); states: exact, 1 mismatch, none."""
    real: np.ndarray        # bins x 3
    chance: np.ndarray      # 3
    n: np.ndarray           # intact elements per bin


def state(mm: int) -> int:
    return mm if mm < 2 else 2


def yardstick(intact: list[tuple[float, int]], chance_mm: list[int]) -> Yardstick:
    """intact: (k2p, TSD mismatches) of intact elements of classified families; chance_mm: shifted-flank searches."""
    chance = np.bincount([state(m) for m in chance_mm], minlength=3) + 1.0
    chance /= chance.sum()
    tot = np.bincount([state(m) for _, m in intact], minlength=3) + 1.0
    tot /= tot.sum()
    nb = len(AGE_BINS) - 1
    cnt = np.zeros((nb, 3))
    for k, m in intact:
        cnt[min(nb - 1, np.searchsorted(AGE_BINS, k, "right") - 1), state(m)] += 1
    n = cnt.sum(1)
    real = (cnt + PRIOR_N * tot) / (n + PRIOR_N)[:, None]
    # old insertions lose their TSD; an annotation thin in old elements must not make it seem they regain it
    for b in range(1, nb):
        if real[b, 0] > real[b - 1, 0]:
            real[b] = real[b - 1]
    return Yardstick(real, chance, n)


def real_share(states: np.ndarray, pr: np.ndarray, pc: np.ndarray, prior: float, weight: float) -> float:
    """Share of real insertions in a mixture (EM, with `weight` pseudo-candidates at `prior`)."""
    if not len(states):
        return prior
    a, b = pr[np.arange(len(states)), states], pc[states]
    p = prior
    for _ in range(200):
        z = p * a / (p * a + (1 - p) * b)
        q = (z.sum() + weight * prior) / (len(states) + weight)
        if abs(q - p) < 1e-6:
            break
        p = q
    return float(p)


def fit(families: list[str], classified: list[bool], ages: list[float], mms: list[int], ys: Yardstick,
        units: list[int] | None = None):
    """Per candidate: probability of being real. Also {family: (candidates, real share)} and the two class averages.
    `units`: the candidates the shares are learned from, one per insertion (default all)."""
    nb = len(AGE_BINS) - 1
    st = np.array([state(m) for m in mms], int)
    bins = np.clip(np.searchsorted(AGE_BINS, np.array(ages, float), "right") - 1, 0, nb - 1) if len(st) else st
    pr = ys.real[bins]
    cl = np.array(classified, bool)
    unit = np.zeros(len(st), bool)
    unit[np.arange(len(st)) if units is None else np.array(units, int)] = True
    avg = {}
    for c in (True, False):
        i = np.flatnonzero((cl == c) & unit)
        avg[c] = real_share(st[i], pr[i], ys.chance, 0.5, 2) if len(i) else 0.5
    by = defaultdict(list)
    for i, f in enumerate(families):
        by[f].append(i)
    prob, fam = np.zeros(len(st)), {}
    for f, ix in by.items():
        ix = np.array(ix)
        u = ix[unit[ix]]
        s = real_share(st[u], pr[u], ys.chance, avg[bool(cl[ix].any())], PRIOR_N)
        fam[f] = (len(u), s)
        a, b = pr[ix, st[ix]], ys.chance[st[ix]]
        prob[ix] = s * a / (s * a + (1 - s) * b)
    return prob, fam, avg


def tier(p: float) -> str:
    return "high" if p >= HIGH else "medium" if p >= MEDIUM else "low"
