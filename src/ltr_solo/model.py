"""How sure is each call? The genome's own intact elements and a shifted-flank control answer, not fixed cutoffs.

Step 1, the family. A library family is either a mobile LTR-RT or something else the annotation picked up. Real
insertions carry a target-site duplication (TSD) far more often than chance; a false family does not. The share of a
family's candidates that are real follows from its TSD rate, between the chance rate (same search, right flank taken
100 bp further on) and the rate of intact elements of the same age. A single copy needs no TSD.
Step 2, the copy. Bayes' rule joins the family's share with the copy's own TSD, missing or present.
Step 3, how sure the shares are. Everything the shares rest on is resampled: the intact elements, the shifted-flank
controls, the families behind a class average, the insertions of a family. A call keeps a tier only if its probability
reaches the tier's threshold in 95% of the resamples, so a share that could as well lie on the other side of a threshold
does not carry hundreds of calls across it. The reported probability is the average over the resamples.
"""
from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass

import numpy as np

PRIOR_N = 10        # candidates' worth of weight given to the class average when a family has few candidates
HIGH, MEDIUM = 0.90, 0.50   # probability of being real: conventional 'strong' and 'more likely than not'
AGE_BINS = (0, .02, .05, .10, .20, 9)   # LTR divergence (K2P)
RESAMPLES = 2000    # bootstrap resamples behind each tier: the error of a 95% share is then 0.5 points
LEVEL = 0.95        # share of the resamples in which a call must reach its tier's threshold (conventional confidence level)
NB = len(AGE_BINS) - 1


@dataclass(slots=True)
class Yardstick:
    """P(TSD state | real insertion, age bin) and P(TSD state | not an insertion); states: exact, 1 mismatch, none."""
    real: np.ndarray        # bins x 3
    chance: np.ndarray      # 3
    n: np.ndarray           # intact elements per bin
    counts: np.ndarray      # bins x 3: the intact elements themselves
    controls: np.ndarray    # 3: the shifted-flank searches themselves


def state(mm: int) -> int:
    return mm if mm < 2 else 2


def _rates(cnt: np.ndarray, ch: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    chance = ch + 1.0
    chance /= chance.sum()
    tot = cnt.sum(0) + 1.0
    tot /= tot.sum()
    real = (cnt + PRIOR_N * tot) / (cnt.sum(1) + PRIOR_N)[:, None]
    # old insertions lose their TSD; an annotation thin in old elements must not make it seem they regain it
    for b in range(1, NB):
        if real[b, 0] > real[b - 1, 0]:
            real[b] = real[b - 1]
    return real, chance


def yardstick(intact: list[tuple[float, int]], chance_mm: list[int]) -> Yardstick:
    """intact: (k2p, TSD mismatches) of intact elements of classified families; chance_mm: shifted-flank searches."""
    ch = np.bincount([state(m) for m in chance_mm], minlength=3).astype(float)
    cnt = np.zeros((NB, 3))
    for k, m in intact:
        cnt[min(NB - 1, np.searchsorted(AGE_BINS, k, "right") - 1), state(m)] += 1
    real, chance = _rates(cnt, ch)
    return Yardstick(real, chance, cnt.sum(1), cnt, ch)


def _shares(n: np.ndarray, a: np.ndarray, b: np.ndarray, prior: np.ndarray, weight: float) -> np.ndarray:
    """Share of real insertions in each row's mixture (EM, with `weight` pseudo-candidates at `prior`).
    n: rows x cells, candidates per cell (age bin x TSD state); a, b: P(cell's TSD state | real), P(| not)."""
    tot = n.sum(1)
    p = prior.astype(float)
    for _ in range(200):
        z = p[:, None] * a / (p[:, None] * a + (1 - p[:, None]) * b)
        q = ((n * z).sum(1) + weight * prior) / (tot + weight)
        done = np.abs(q - p).max(initial=0) < 1e-6
        p = q
        if done:
            break
    return p


def _model(n: np.ndarray, cls: np.ndarray, cnt: np.ndarray, ch: np.ndarray, w: np.ndarray | None = None):
    """Probability per family and cell, share per family, the two class averages. n: families x cells, one candidate
    per insertion; cls: the family is classified; cnt, ch: as in Yardstick; w: how often each family counts toward
    its class average (a resample of the families)."""
    real, chance = _rates(cnt, ch)
    a, b = real.ravel(), np.tile(chance, NB)
    prior, avg = np.full(len(n), .5), {}
    for c in (True, False):
        i = cls == c
        tot = (n[i] if w is None else n[i] * w[i, None]).sum(0)[None]
        avg[c] = float(_shares(tot, a, b, np.array([.5]), 2)[0]) if tot.sum() else 0.5
        prior[i] = avg[c]
    s = _shares(n, a, b, prior, PRIOR_N)
    return s[:, None] * a / (s[:, None] * a + (1 - s[:, None]) * b), s, avg


def fit(families: list[str], classified: list[bool], ages: list[float], mms: list[int], ys: Yardstick,
        units: list[int] | None = None, resamples: int = RESAMPLES):
    """Per candidate: probability of being real and tier. Also {family: (candidates, real share)} and the two class
    averages. `units`: the candidates the shares are learned from, one per insertion (default all). With resamples=0
    the tiers are cut on the single best estimate."""
    names = sorted(set(families))
    ix = {f: i for i, f in enumerate(names)}
    f = np.array([ix[x] for x in families], int)
    st = np.array([state(m) for m in mms], int)
    cell = np.clip(np.searchsorted(AGE_BINS, np.array(ages, float), "right") - 1, 0, NB - 1) * 3 + st if len(st) else st
    unit = np.zeros(len(st), bool)
    unit[np.arange(len(st)) if units is None else np.array(units, int)] = True
    cls = np.zeros(len(names), bool)
    np.logical_or.at(cls, f, np.array(classified, bool))
    n = np.zeros((len(names), NB * 3))
    np.add.at(n, (f[unit], cell[unit]), 1)
    p0, s0, avg = _model(n, cls, ys.counts, ys.controls)
    fam = {x: (int(n[i].sum()), float(s0[i])) for x, i in ix.items()}
    if not resamples or not len(st):
        return p0[f, cell], fam, avg, [tier(p) for p in p0[f, cell]]
    rng = np.random.default_rng(0)                  # fixed: the same input gives the same output
    tot = n.sum(1).astype(int)
    pv = np.where(tot[:, None] > 0, n / np.maximum(tot, 1)[:, None], 1 / n.shape[1])
    again = lambda v: rng.multinomial(int(v.sum()), v.ravel() / v.sum()).reshape(v.shape).astype(float) if v.sum() else v
    mean, hi, med = np.zeros_like(p0), np.zeros_like(p0), np.zeros_like(p0)
    for _ in range(resamples):
        w = np.zeros(len(names))
        for c in (True, False):
            i = np.flatnonzero(cls == c)
            if len(i):
                w[i] = rng.multinomial(len(i), np.full(len(i), 1 / len(i)))
        p, _, _ = _model(rng.multinomial(tot, pv).astype(float), cls, again(ys.counts), again(ys.controls), w)
        mean += p
        hi += p >= HIGH
        med += p >= MEDIUM
    t = np.where(hi >= LEVEL * resamples, "high", np.where(med >= LEVEL * resamples, "medium", "low"))
    return (mean / resamples)[f, cell], fam, avg, [str(x) for x in t[f, cell]]


def tier(p: float) -> str:
    return "high" if p >= HIGH else "medium" if p >= MEDIUM else "low"
