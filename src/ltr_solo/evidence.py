"""From library hits to judged loci: exact ends, TSD, internal sequence beside the LTR, relation to known elements."""
from __future__ import annotations

from bisect import bisect_left, bisect_right
from dataclasses import dataclass

import edlib

from .io import revcomp

MAX_OVERHANG = 0.10     # share of the library LTR that may stay unaligned at the two ends together
ARM = 40                # bp of each LTR end re-aligned to place the ends to the base
ARM_ID = 0.60           # an arm matching worse than this is not there: the end is lost
TSD = 5             # bp duplicated at the target site by LTR retrotransposons (4-6)
NEAR = 30               # bp: internal sequence must start this close to where its LTR ends, and run this far past it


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
        inner, j = set(), bisect_left(hstart, b)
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
                        if (far >= b + NEAR) if right else (far <= a - NEAR):
                            inner.add(role)
        x.inner = ("5" if "5" in inner else "") + ("3" if "3" in inner else "") or "."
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
