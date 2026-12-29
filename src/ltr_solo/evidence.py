"""From library hits to judged loci: exact ends, TSD, internal sequence beside the LTR, relation to known elements."""
from __future__ import annotations

from bisect import bisect_left, bisect_right
from collections import Counter
from dataclasses import dataclass
import math

import edlib

from .io import revcomp
from .library import EDGE

MAX_OVERHANG = 0.10     # share of the library LTR that may stay unaligned at the two ends together
ARM = 40                # bp of each LTR end re-aligned to place the ends to the base
ARM_ID = 0.60           # an arm matching worse than this is not there: the end is lost
TSD = 5             # bp duplicated at the target site by LTR retrotransposons (4-6)
NEAR = 30               # bp: internal sequence must start this close to where its LTR ends, and run this far past it
P_MOVE = 0.01           # evidence needed to move a library LTR's ends to where its insertions' duplications are


@dataclass(slots=True)
class Hit:
    rep: str
    start: int      # genome, 0-based half-open
    end: int
    strand: str
    q0: int         # library LTR, 0-based half-open, on the library strand
    q1: int
    qlen: int
    ident: float
    score: float


@dataclass(slots=True)
class Locus:
    chrom: str
    start: int
    end: int
    strand: str
    rep: str
    ident: float
    score: float
    complete: bool          # both LTR ends present
    inner: str = "."        # what adjoins it: internal sequence ('5', '3': which LTR it was), more of the same LTR ('t') or '.'
    tsd: str = "."
    tsd_mm: int = 9
    tsd_chance: int = 9     # the same search with the right flank taken 100 bp further on
    motif: str = "."
    where: str = "free"     # free, in_internal (inside a known element's internal region), known (its own LTR)
    host: int = -1
    past5: int | None = None    # bp that internal sequence after a 5' LTR, before a 3' LTR runs on past the end of this
    past3: int | None = None    # one; None where none adjoins it


def chain(hits: list[Hit], max_gap: int = 400) -> list[Hit]:
    """Join collinear pieces of one LTR copy that an indel split. Hits of one representative and strand."""
    out: list[Hit] = []
    for h in sorted(hits, key=lambda h: (h.rep, h.strand, h.start)):
        p = out[-1] if out else None
        if p and p.rep == h.rep and p.strand == h.strand and 0 <= h.start - p.end + 20 <= max_gap + 20:
            ahead = h.q0 - p.q1 if h.strand == "+" else p.q0 - h.q1
            if -20 <= ahead <= max_gap:
                w = (p.end - p.start, h.end - h.start)
                out[-1] = Hit(p.rep, p.start, max(p.end, h.end), p.strand, min(p.q0, h.q0), max(p.q1, h.q1), p.qlen,
                              (p.ident * w[0] + h.ident * w[1]) / sum(w), p.score + h.score)
                continue
        out.append(h)
    return out


def place_ends(seq: str, h: Hit, lib: str) -> tuple[int, int, bool]:
    """Exact start and end on the genome: the library LTR's outer ARM bp aligned near where the hit says they lie."""
    q = lib if h.strand == "+" else revcomp(lib)
    lo, hi = (h.q0, h.qlen - h.q1) if h.strand == "+" else (h.qlen - h.q1, h.q0)
    k = int(ARM * (1 - ARM_ID))
    ok = True
    a, b = h.start - lo, h.end + hi
    w0 = max(0, a - 25)
    r = edlib.align(q[:ARM], seq[w0:max(w0, a + ARM + 25)], mode="HW", task="locations", k=k)
    if r["editDistance"] >= 0 and r["locations"][0][0] is not None:
        a = w0 + min((x[0] for x in r["locations"]), key=lambda s: abs(w0 + s - a))
    else:
        ok = False
    w0 = max(0, b - ARM - 25)
    r = edlib.align(q[-ARM:], seq[w0:b + 25], mode="HW", task="locations", k=k)
    if r["editDistance"] >= 0 and r["locations"][0][0] is not None:
        b = w0 + min((x[1] for x in r["locations"]), key=lambda s: abs(w0 + s + 1 - b)) + 1
    else:
        ok = False
    a, b = max(0, a), min(len(seq), b)
    return (a, b, ok) if a < b else (h.start, h.end, False)     # an LTR cut by the end of the sequence


def find_tsd(seq: str, a: int, b: int, slop: int, shift: int = 0) -> tuple[int, str]:
    """(mismatches, left copy) of the 5 bp before [a, b) repeated right after it: 0 or 1 mismatch, else (9, '.').
    Ends may move by `slop` bp each, which also lets 4- and 6-bp duplications show. The 2-3 bp or 8-11 bp duplications
    of DNA transposons do not pass except by luck, at the rate the shifted control measures."""
    best = (9, 99, ".")
    for da in range(-slop, slop + 1):
        if a + da < TSD:
            continue                    # no room for a duplication before the start of the sequence
        left = seq[a + da - TSD:a + da]
        if len(left) < TSD or "N" in left or len(set(left)) == 1:
            continue
        for db in range(-slop, slop + 1):
            right = seq[b + db + shift:b + db + shift + TSD]
            if len(right) < TSD or "N" in right:
                continue
            mm = sum(x != y for x, y in zip(left, right))
            if mm <= 1:
                best = min(best, (mm, abs(da) + abs(db), left))
    return best[0], best[2]


def junctions(edges: list[Hit]) -> dict[tuple[str, str, str], list[tuple[int, int]]]:
    """Where each piece of internal sequence says its LTR ends: (library entry, strand, '5' or '3': which LTR adjoins
    it) -> sorted (junction, far end of the piece). Bases of the piece left unaligned next to the LTR are counted in."""
    out: dict[tuple[str, str, str], list[tuple[int, int]]] = {}
    for e in edges:
        five = e.rep.endswith("_a")
        gap = e.q0 if five else e.qlen - e.q1
        right = five == (e.strand == "+")       # the internal sequence lies after the LTR on the genome
        out.setdefault((e.rep[:-2], e.strand, "5" if five else "3"), []).append((e.start - gap, e.end) if right else (e.end + gap, e.start))
    for v in out.values():
        v.sort()
    return out


def end_score(h: Hit) -> float:
    """Score that charges the library bases left unaligned at the ends as mismatches are charged, so a library LTR
    annotated too long cannot beat the right one on a few better-matching bases."""
    return h.score - (h.q0 + h.qlen - h.q1) * h.score / max(1, h.q1 - h.q0)


def resolve(hits: list[Hit]) -> list[Hit]:
    """One hit per place: best end score first; a later hit stays if at least half of it is new ground."""
    kept: list[Hit] = []
    bins: dict[int, list[Hit]] = {}
    for h in sorted(hits, key=lambda h: -end_score(h)):
        near = {id(k): k for b in range(h.start // 5000, h.end // 5000 + 1) for k in bins.get(b, ())}.values()
        cov = sum(max(0, min(h.end, k.end) - max(h.start, k.start)) for k in near)
        if cov > 0.5 * (h.end - h.start):
            continue
        kept.append(h)
        for b in range(h.start // 5000, h.end // 5000 + 1):
            bins.setdefault(b, []).append(h)
    return kept


def in_array(seq: str, a: int, b: int, q: str) -> bool:
    """The same LTR `q` (genome strand) starts again right after the end, or ends right before the start: a unit of a
    tandem array, whose neighbors also always look like a target-site duplication."""
    k = int(ARM * 0.25)
    return any(edlib.align(arm, w, mode="HW", task="distance", k=k)["editDistance"] >= 0
               for arm, w in ((q[:ARM], seq[max(0, b - 10):b + ARM + 30]), (q[-ARM:], seq[max(0, a - ARM - 30):a + 10]))
               if len(w) >= ARM)


def regions(hits: list[Hit], size: int = 20_000, gap: int = 1000):
    """Hits in runs of about `size`, cut only where `gap` bp carry no hit, so each run can be judged on its own."""
    run: list[Hit] = []
    reach = 0
    for h in sorted(hits, key=lambda h: h.start):
        if len(run) >= size and h.start - reach > gap:
            yield run[0].start, reach, run
            run = []
        run.append(h)
        reach = max(reach, h.end) if len(run) > 1 else h.end
    if run:
        yield run[0].start, reach, run


def _runs_on(past: int | None) -> bool:
    return past is not None and past >= NEAR


def judge(chrom: str, seq: str, hits: list[Hit], edges: list[Hit], lib: dict[str, str], known: list[tuple[int, int, int]],
          internals: list[tuple[int, int, int]], slop: int = 1) -> list[Locus]:
    """Loci of one sequence. `known`: LTR intervals of annotated elements, `internals`: their internal regions, both
    (start, end, element index). `edges`: hits of the internal sequence that adjoins LTRs; rep ids end in _a / _z."""
    junc = junctions(edges)
    by_start = sorted(hits, key=lambda h: h.start)
    hstart = [h.start for h in by_start]
    hmax = max((h.end - h.start for h in hits), default=0)
    known = sorted(known)
    kstart = [k[0] for k in known]
    kmax = max((k[1] - k[0] for k in known), default=0)
    ints = sorted(internals)
    istart = [k[0] for k in ints]
    out = []
    for h in resolve(chain(hits)):
        j, over = bisect_left(kstart, h.end), 0
        while j > 0 and known[j - 1][0] > h.start - kmax:
            j -= 1
            over = max(over, min(h.end, known[j][1]) - max(h.start, known[j][0]))
        if over > 0.5 * (h.end - h.start):
            continue
        full = h.q0 + (h.qlen - h.q1) <= MAX_OVERHANG * h.qlen
        a, b, ok = place_ends(seq, h, lib[h.rep]) if full else (h.start, h.end, False)
        x = Locus(chrom, a, b, h.strand, h.rep, h.ident, h.score, full and ok)
        # internal sequence counts when its library entry also matches this LTR, it starts where the LTR ends and it
        # runs on past the LTR. The end is taken twice: as placed above, and as that entry's own match puts it, which
        # can differ when the best match is another entry with a shorter or longer LTR
        j = bisect_left(hstart, b)
        while j > 0 and by_start[j - 1].start > a - hmax:
            j -= 1
            g = by_start[j]
            if g.strand != h.strand or min(b, g.end) - max(a, g.start) <= 0.5 * (g.end - g.start):
                continue
            for role, gap in (("5", g.qlen - g.q1), ("3", g.q0)):
                right = (role == "5") == (g.strand == "+")
                v = junc.get((g.rep, g.strand, role), [])
                for at in ((b, g.end + gap) if right else (a, g.start - gap)):
                    for _, far in v[bisect_left(v, (at - NEAR,)):bisect_right(v, (at + NEAR, len(seq) + 1))]:
                        past = far - b if right else a - far
                        if role == "5":
                            x.past5 = past if x.past5 is None else max(x.past5, past)
                        else:
                            x.past3 = past if x.past3 is None else max(x.past3, past)
        x.inner = ("5" if _runs_on(x.past5) else "") + ("3" if _runs_on(x.past3) else "") or "."
        if x.complete and in_array(seq, a, b, lib[h.rep] if h.strand == "+" else revcomp(lib[h.rep])):
            x.inner = x.inner.strip(".") + "t"
        if x.complete:
            x.tsd_mm, x.tsd = find_tsd(seq, a, b, slop)
            x.tsd_chance = find_tsd(seq, a, b, slop, 100)[0]
            m = seq[a:a + 2] + seq[b - 2:b]
            x.motif = (m if h.strand == "+" else revcomp(m)).lower()
            x.motif = x.motif[:2] + ".." + x.motif[2:]
        j = bisect_right(istart, a)
        size = None
        for k in range(max(0, j - 200), j):
            if ints[k][1] >= b and (size is None or ints[k][1] - ints[k][0] < size):
                x.where, x.host, size = "in_internal", ints[k][2], ints[k][1] - ints[k][0]
        out.append(x)
    return out


def _binomial_tail(k: int, n: int) -> float:
    """P(X >= k), X ~ Binomial(n, 1/2)"""
    return sum(math.comb(n, i) for i in range(k, n + 1)) / 2 ** n if n < 1000 else 0.5 * math.erfc((k - .5 - n / 2) / math.sqrt(n / 2))


def _poisson_tail(k: int, lam: float) -> float:
    """P(X >= k), X ~ Poisson(lam)"""
    if lam > 500:                                           # exp(-lam) runs out of digits
        return 0.5 * math.erfc((k - .5 - lam) / math.sqrt(2 * lam))
    t, below = math.exp(-lam), 0.0
    for i in range(k):
        below += t
        t *= lam / (i + 1)
    return max(0.0, 1 - below)


def _varied(sites: list[tuple[str, str, str]]) -> bool:
    """Are these duplicated words target sites? sites: (word, 10 bp of the DNA around the copy on one side, on the other).
    Insertions hit random places, so two of them share a word about once in 4^5 pairs. A word of the LTR near both of its
    ends comes back in many copies, as itself or with a mutation: with its 15 one-base changes, 1 pair in 16 or more. The
    number of pairs that share a word must favor target sites by 1 / P_MOVE to 1 (likelihood ratio, Poisson). Copies with the
    same DNA around them are one insertion, counted once. 500 copies, evenly spaced, are enough to tell."""
    seen: dict[str, list[tuple[str, str]]] = {}
    alike = lambda u, v: sum(map(str.__eq__, u, v)) >= 7
    for word, u, v in sites[::len(sites) // 500 + 1]:
        g = seen.setdefault(word, [])
        if not any(alike(u, p) and alike(v, q) for p, q in g):
            g.append((u, v))
    pairs, same = math.comb(sum(map(len, seen.values())), 2), sum(math.comb(len(g), 2) for g in seen.values())
    site, word = 4 ** -TSD, 1 / (1 + 3 * TSD)
    return pairs * (word - site) - same * math.log(word / site) > -math.log(P_MOVE)


def best_offset(copies: list[Locus], fa, reach: int, slop: int) -> tuple[int, int] | None:
    """The pair of end offsets (5', 3'; bp outward) calibrate() moves one library LTR by, or None."""
    w = 2 * reach + 1
    d: dict[tuple[int, int], Counter] = {}                  # the words duplicated exactly at each pair of offsets
    run: dict[tuple[int, int], list[int]] = {}              # and how often it runs on by 2 bp, per side
    flank = []
    for x in copies:
        size = fa.get_reference_length(x.chrom)
        l0, r0 = max(0, x.start - reach - TSD - 10), max(0, x.end - reach - 10)
        left, right = fa.fetch(x.chrom, l0, min(size, x.start + reach + 10)).upper(), fa.fetch(x.chrom, r0, min(size, x.end + reach + TSD + 10)).upper()
        flank.append((x, left, x.start - l0, right, x.end - r0))
        at: dict[str, list[int]] = {}
        for dx in range(-reach, reach + 1):                 # start moved out by dx
            i = x.start - dx - TSD - l0
            u = left[i:i + TSD] if i >= 0 else ""
            if len(u) == TSD and "N" not in u and len(set(u)) > 1:
                at.setdefault(u, []).append(dx)
        for dy in range(-reach, reach + 1):                 # end moved out by dy
            j = x.end + dy - r0
            u = right[j:j + TSD] if j >= 0 else ""
            for dx in at.get(u, ()) if len(u) == TSD else ():
                i = x.start - dx - TSD - l0
                k = (dx, dy) if x.strand == "+" else (dy, dx)
                d.setdefault(k, Counter())[u if x.strand == "+" else revcomp(u)] += 1
                r = run.setdefault(k, [0, 0])
                fwd = x.strand == "+"                       # so that a side is the same end of the LTR in all copies
                after = left[i + TSD:i + TSD + 2]
                r[fwd] += i > 1 and j > 1 and left[i - 2:i] == right[j - 2:j]
                r[not fwd] += len(after) == 2 and after == right[j + TSD:j + TSD + 2]
    def sites(e5: int, e3: int) -> list[tuple[str, str, str]]:
        out = []
        for x, left, a, right, b in flank:
            dx, dy = (e5, e3) if x.strand == "+" else (e3, e5)
            i, j = a - dx - TSD, b + dy
            word = left[i:i + TSD] if i >= 0 else ""
            if len(word) == TSD and j >= 0 and word == right[j:j + TSD] and len(set(word)) > 1 and "N" not in word:
                u, v = left[:10], right[-10:]               # further out than any end tried, so never part of the LTR
                out.append((word, u, v) if x.strand == "+" else (revcomp(word), revcomp(v), revcomp(u)))
        return out

    # _varied() needs 13 insertions, and 7 different words among them, whatever the rest looks like
    order = sorted((-len(v), abs(k[0]) + abs(k[1]), *k) for k, v in d.items() if len(v) >= 7 and sum(v.values()) >= 13)
    best = next(((e5, e3) for _, _, e5, e3 in order if _varied(sites(e5, e3))), None)
    if best in (None, (0, 0)):
        return None
    e5, e3 = best
    n1 = len(d[best])
    # A 5-bp duplication runs on by 2 bp on one side in 1 copy of 16, a 6-bp one in 1 of 4, a longer one in most: the 8- and 9-bp
    # target sites of other transposons, a tandem repeat, the LTR itself. Its edges are no ends either, so nothing moves unless
    # the duplications are shown to run on in fewer than half of the copies
    n = sum(d[e5, e3].values())
    if _binomial_tail(n - max(run[e5, e3]), n) >= P_MOVE:
        return None
    # Chance is read from the other pairs on the same side of the two ends: words inside the LTR are alike in all copies and
    # show fewer different ones. The best pair, the library's own and their neighbors (4- and 6-bp duplications) are left out
    side = lambda k: (k[0] >= 0, k[1] >= 0) == (e5 >= 0, e3 >= 0)
    aside = {(i, j) for c in ((e5, e3), (0, 0)) for i in range(c[0] - 1, c[0] + 2) for j in range(c[1] - 1, c[1] + 2)
             if abs(i) <= reach and abs(j) <= reach and side((i, j))}
    cells = (reach + 1 if e5 >= 0 else reach) * (reach + 1 if e3 >= 0 else reach) - len(aside)
    lam = max(sum(len(v) for k, v in d.items() if side(k) and k not in aside) / cells, 1 / (w * w))
    if _poisson_tail(n1, lam) >= P_MOVE / (w * w):
        return None
    # the duplications as they will be read for the calls, at the library's ends and at the new ones
    old, new = Counter(), Counter()
    for x, left, a, right, b in flank:
        seq, b = left + "N" * 10 + right, len(left) + 10 + b
        for got, (o5, o3) in ((old, (0, 0)), (new, (e5, e3))):
            dx, dy = (o5, o3) if x.strand == "+" else (o3, o5)
            mm, u = find_tsd(seq, a - dx, b + dy, slop)
            if mm == 0:
                got[u if x.strand == "+" else revcomp(u)] += 1
    # a move within the slop changes coordinates, not what is read: there the exact duplications decide
    if max(abs(e5), abs(e3)) <= slop:
        new, old = d[e5, e3], d.get((0, 0), ())
    return best if len(new) > len(old) and _binomial_tail(len(new), len(new) + len(old)) < P_MOVE else None


def calibrate(loci: list[Locus], fa, length: dict[str, int], slop: int = 1, each=None) -> dict[str, tuple[int, int]]:
    """Set the ends of each library LTR by the target-site duplications of its own insertions.

    An LTR ends where the duplication begins. The library's ends come from a few intact copies and can be some bases
    off; every copy of that library LTR then misses its TSD together. Where they are too far in, the rest of the LTR also
    opens the library's internal sequence, and every copy looks like the LTR of a whole element; so copies with internal
    sequence beside them are read too. Over the complete copies of a library LTR outside tandem arrays, each pair of end offsets is scored by the number of different 5-bp words duplicated exactly there; the
    same word again is the same insertion copied, or part of the LTR itself. Pairs are left out where the words
    repeat too often to be random target sites. The ends move when the best pair is shown not to be part of a longer duplication (binomial, P_MOVE), stands out from
    the others (Poisson, P_MOVE divided by the number of pairs) and shows more different words than the library's own
    ends, read as the calls will be, with `slop` (binomial, P_MOVE). Every complete copy of that library
    LTR then takes the moved ends, and its TSD, shifted-flank control and end motif are read again there. So are internal
    sequence, which has to run on past the new end, and tandem arrays, with the copy's own sequence as the unit. Only EDGE bp of it are looked for, so where an end moves by most of that,
    copies that had internal sequence beside them keep the mark.
    Offsets reach as far as a copy's ends may stay unaligned and still count as complete: MAX_OVERHANG of the library
    LTR's `length`, and at least NEAR bp.
    `each` computes best_offset() for a list of (copies, reach, slop), in order; by default one after the other.
    Returns {library LTR: (bp its 5' end, its 3' end moved outward)}; changes `loci` in place."""
    copies: dict[str, list[Locus]] = {}
    for x in loci:
        if x.complete and "t" not in x.inner:
            copies.setdefault(x.rep, []).append(x)
    jobs = [(copies[r], max(NEAR, int(MAX_OVERHANG * length[r])), slop) for r in sorted(copies, key=lambda r: (-len(copies[r]), r))]
    off = each(jobs) if each else (best_offset(v, fa, reach, slop) for v, reach, slop in jobs)
    move = {v[0].rep: o for (v, _, _), o in zip(jobs, off) if o}
    for x in loci:
        if x.rep not in move or not x.complete:
            continue
        e5, e3 = move[x.rep]
        size = fa.get_reference_length(x.chrom)
        a, b = x.start - (e5 if x.strand == "+" else e3), x.end + (e3 if x.strand == "+" else e5)
        a, b = max(0, a), min(size, b)
        if b - a < TSD:
            continue
        lo = max(0, a - ARM - 40)
        seq = fa.fetch(x.chrom, lo, min(size, b + 100 + TSD + slop + 1)).upper()
        x.start, x.end = a, b
        x.tsd_mm, x.tsd = find_tsd(seq, a - lo, b - lo, slop)
        x.tsd_chance = find_tsd(seq, a - lo, b - lo, slop, 100)[0]
        m = seq[a - lo:a - lo + 2] + seq[b - lo - 2:b - lo]
        x.motif = (m if x.strand == "+" else revcomp(m)).lower()
        x.motif = x.motif[:2] + ".." + x.motif[2:]
        if x.past5 is not None:
            x.past5 -= e3
        if x.past3 is not None:
            x.past3 -= e5
        five = _runs_on(x.past5) or "5" in x.inner and e3 > EDGE - 2 * NEAR
        three = _runs_on(x.past3) or "3" in x.inner and e5 > EDGE - 2 * NEAR
        unit = "t" in x.inner or in_array(seq, a - lo, b - lo, seq[a - lo:b - lo])
        x.inner = ("5" if five else "") + ("3" if three else "") + ("t" if unit else "") or "."
    return move
