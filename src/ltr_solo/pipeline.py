"""The run: library, audition of the families on a sample, search, judgment, confidence."""
from __future__ import annotations

import hashlib
from bisect import bisect_left, bisect_right
import logging
import os
import pickle
import shutil
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from dataclasses import astuple, dataclass

from . import __version__
from .evidence import Hit, Locus, best_offset, calibrate, find_tsd, judge, regions
from .io import Element, InputError, open_fasta, read_elements, revcomp
from .library import Rep, build, cluster_flanks
from .model import RESAMPLES, fit, yardstick
from .search import blocks, engine, search

log = logging.getLogger("ltr_solo")

SAMPLE_WIN, SAMPLE_SHARE = 1_000_000, 0.05  # the audition searches 1-Mb windows spread over 5% of the genome
SAMPLE_MIN_BP = 200_000_000                 # below this the whole search is quick and nothing is auditioned
EVENT_FLANK, EVENT_ID = 50, 0.80            # calls whose 50-bp flanks agree on both sides descend from one insertion
DROP_N, DROP_SHARE = 30, 0.05               # a family leaves when >= 30 sampled candidates hold < 5% real insertions


@dataclass(slots=True)
class Result:
    loci: list[Locus]           # every judged locus
    calls: list[Locus]          # complete LTRs with no internal sequence beside them
    prob: list[float]           # of each call
    event: list[int]            # of each call; calls with the same number were copied from one solo-LTR
    reps: dict[str, Rep]
    families: dict              # family: (candidates, real share)
    dropped: dict               # families that failed the audition
    elements: list[Element]
    intact_tsd: list            # (k2p, TSD mismatches) of the intact elements used as the yardstick
    averages: dict
    tier: list[str]             # of each call: high, medium, low
    moved: dict                 # library LTR: (bp its 5' end, its 3' end were moved out to where the insertions' TSDs are)


def fam(r: Rep) -> str:
    return r.family if r.family not in (".", "") else r.id


def _one_class(reps: dict[str, Rep]) -> dict[str, Rep]:
    """Members of one family can carry different class names; the family takes the best supported one that is known."""
    votes: dict[str, Counter] = defaultdict(Counter)
    for r in reps.values():
        votes[fam(r)][r.cls] += r.n * (1 if unknown(r) else 1_000_000)
    for r in reps.values():
        r.cls = max(sorted(votes[fam(r)]), key=votes[fam(r)].get)
    return reps


def unknown(r: Rep) -> bool:
    return r.cls.split("/")[1:2] in (["unknown"], [])


PAD = 2000      # bp of sequence read beyond the outermost hits of a region
_W: dict = {}


def _init(genome: str, query: str) -> None:
    """Each worker opens the genome and reads the library once."""
    with open(query) as fh:
        _W["lib"] = {n[1:].strip(): s.strip() for n, s in zip(fh, fh)}
    _W["fa"] = open_fasta(genome)


def _offset(job) -> tuple[int, int] | None:
    copies, reach, slop = job
    return best_offset(copies, _W["fa"], reach, slop)


def _set_ends(loci: list[Locus], fa, genome: str, query: str, reps: dict[str, Rep], threads: int) -> dict[str, tuple[int, int]]:
    """calibrate() on `threads` processes."""
    with ProcessPoolExecutor(threads, initializer=_init, initargs=(genome, query)) as ex:
        return calibrate(loci, fa, {i: len(r.seq) for i, r in reps.items()}, each=lambda jobs: ex.map(_offset, jobs))


def _judge(job) -> list[Locus]:
    """One region of one sequence: read it, judge it in its own coordinates, give genome coordinates back."""
    chrom, lo, hi, hits, edges, known, inner = job
    off = max(0, lo - PAD)
    seq = _W["fa"].fetch(chrom, off, hi + PAD).upper()
    for h in hits + edges:
        h.start, h.end = h.start - off, h.end - off
    out = judge(chrom, seq, hits, edges, _W["lib"], [(a - off, b - off, i) for a, b, i in known],
                [(a - off, b - off, i) for a, b, i in inner])
    for x in out:
        x.start, x.end = x.start + off, x.end + off
    return out


def _jobs(chrom: str, hits: list[Hit], edges: list[Hit], elements: list[tuple[int, Element]]):
    """Judging jobs for one sequence. `elements`: (index, element) of the annotated elements on it."""
    edges = sorted(edges, key=lambda h: h.start)
    es = [h.start for h in edges]
    els = sorted(elements, key=lambda x: x[1].start)
    reach = max((e.end - e.start for _, e in els), default=0)
    st = [e.start for _, e in els]
    for lo, hi, hs in regions(hits):
        near = els[bisect_left(st, lo - reach - PAD):bisect_right(st, hi + PAD)]
        yield (chrom, lo, hi, hs, edges[bisect_left(es, lo - PAD):bisect_right(es, hi + PAD)],
               [k for n, e in near for k in ((e.start, e.start + e.l5, n), (e.end - e.l3, e.end, n))],
               [(e.start + e.l5, e.end - e.l3, n) for n, e in near])


def candidates(loci: list[Locus]) -> list[Locus]:
    """Complete LTRs with nothing of an element beside them, sorted by sequence name and position (so that reruns agree exactly)."""
    return sorted((x for x in loci if x.complete and x.inner == "."), key=lambda x: (x.chrom, x.start, x.end, x.rep))


def events(calls: list[Locus], family: list[str], fetch, work: str, mmseqs_dir: str, threads: int) -> list[int]:
    """Number the insertions behind the calls. A solo-LTR inside an element or segment that was later duplicated appears
    many times with the same flanks on both sides; that is one insertion, and a family must not be judged on it twice."""
    if not calls:
        return []
    path = f"{work}/flanks.fa"
    with open(path, "w") as fo:
        for i, x in enumerate(calls):
            s = fetch(x.chrom, max(0, x.start - EVENT_FLANK), x.start) + fetch(x.chrom, x.end, x.end + EVENT_FLANK)
            fo.write(f">{i}\n{(revcomp(s) if x.strand == '-' else s).upper() or 'N'}\n")
    out = [-1] * len(calls)
    groups = sorted(sorted(map(int, g)) for g in cluster_flanks(path, f"{work}/flanks", EVENT_ID, mmseqs_dir, threads))
    n = 0
    for g in groups:
        seen: dict[str, int] = {}
        for i in g:
            if family[i] not in seen:           # the same flanks around another LTR are another insertion
                seen[family[i]] = n
                n += 1
            out[i] = seen[family[i]]
    for i, e in enumerate(out):                 # a flank the clustering left out stands alone
        if e < 0:
            out[i], n = n, n + 1
    return out


def rate(calls: list[Locus], event: list[int], reps: dict[str, Rep], intact, resamples: int = RESAMPLES) -> tuple:
    """Probability and tier per call; age of a call for the TSD yardstick is its divergence from the family consensus."""
    ys = yardstick(intact, [x.tsd_chance for x in calls])
    first: dict[int, int] = {}
    for i, e in enumerate(event):
        first.setdefault(e, i)
    return fit([fam(reps[x.rep]) for x in calls], [not unknown(reps[x.rep]) for x in calls],
               [1 - x.ident for x in calls], [x.tsd_mm for x in calls], ys, sorted(first.values()), resamples)


class _Window:
    """Windows of a genome under their own names, in the shape search() reads."""

    def __init__(self, fa, wins):
        self.fa, self.wins = fa, {f"{c}|{a}": (c, a, b) for c, a, b in wins}

    def get_reference_length(self, name):
        c, a, b = self.wins[name]
        return b - a

    def fetch(self, name, start=0, end=None):
        c, a, b = self.wins[name]
        return self.fa.fetch(c, a + start, b if end is None else min(b, a + end))


def run(genome: str, ltr: str, work: str, threads: int) -> Result:
    os.makedirs(work, exist_ok=True)
    eng = engine()
    mm = shutil.which("mmseqs")
    if not mm:
        raise InputError("mmseqs not found; install the environment in environment.yml")
    fa = open_fasta(genome)
    names, bp = list(fa.references), sum(fa.lengths)
    elements = read_elements(ltr)
    if not elements:
        raise InputError(f"no intact elements in {ltr}: there are no LTRs to search with")
    lost = {e.chrom for e in elements} - set(names)
    if lost:
        log.warning("%d annotated sequences are not in the genome and are skipped, e.g. %s", len(lost), sorted(lost)[0])
        elements = [e for e in elements if e.chrom not in lost]
    st = os.stat(genome)
    # every field of every element: any of them can change the library, the classes or the confidence
    key = hashlib.sha256(repr((__version__, os.path.abspath(genome), st.st_size, st.st_mtime,
                               sorted(repr(astuple(e)) for e in elements))).encode()).hexdigest()[:16]
    log.info("genome %.1f Mb, %d intact elements", bp / 1e6, len(elements))
    reps = {r.id: r for r in _cached(work, f"library.{key}", lambda: build(genome, elements, f"{work}/lib", os.path.dirname(mm), threads))}
    reps = _one_class(reps)
    log.info("library: %d consensus LTRs, %.2f Mb", len(reps), sum(len(r.seq) for r in reps.values()) / 1e6)

    by = defaultdict(list)
    for i, e in enumerate(elements):
        by[e.chrom].append((i, e))
    intact = []
    for c, v in by.items():
        size = fa.get_reference_length(c)
        for _, e in v:
            if not e.nested and e.classified:
                lo = max(0, e.start - 10)                   # the element with the few bases around it, not the chromosome
                intact.append((e.k2p or 0.0, find_tsd(fa.fetch(c, lo, min(size, e.end + 10)).upper(), e.start - lo, e.end - lo, 1)[0]))
    if len(intact) < 50:
        log.warning("only %d classified intact elements to learn from; confidence is rough", len(intact))

    good = [r for r in reps.values() if r.ends != "annotated" or not unknown(r)]
    _fasta(f"{work}/edges.fa", [(f"{r.id}_a", r.edge5) for r in good if r.edge5] + [(f"{r.id}_z", r.edge3) for r in good if r.edge3])
    dropped = {}
    if bp >= SAMPLE_MIN_BP:
        dropped = _cached(work, f"audition.{key}", lambda: _audition(eng, genome, fa, names, bp, by, reps, intact, work, threads))
        log.info("audition: %d families behave like no insertion and are left out", len(dropped))
    use = {r.id: r.seq for r in reps.values() if fam(r) not in dropped}
    _fasta(f"{work}/query.fa", list(use.items()))

    loci: list[Locus] = []
    bl = blocks(names, list(fa.lengths))
    with ProcessPoolExecutor(threads, initializer=_init, initargs=(genome, f"{work}/query.fa")) as ex:
        for k, ns in enumerate(bl):
            loci += _cached(work, f"block{k}.{key}", lambda: _block(ex, eng, fa, ns, by, work, f"b{k}", bp, threads))
            log.info("searched %d of %d blocks", k + 1, len(bl))
    moved = _set_ends(loci, fa, genome, f"{work}/query.fa", reps, threads)
    log.info("ends of %d library LTRs set by the target-site duplications of their insertions", len(moved))
    calls = candidates(loci)
    event = events(calls, [fam(reps[x.rep]) for x in calls], fa.fetch, work, os.path.dirname(mm), threads)
    prob, families, avg, tiers = rate(calls, event, reps, intact)
    return Result(loci, calls, [float(p) for p in prob], event, reps, families, dropped, elements, intact, avg, tiers, moved)


def _block(ex, eng, fa, ns, by, work, tag, bp, threads) -> list[Locus]:
    h = search(eng, fa, ns, f"{work}/query.fa", work, tag, bp, threads)
    e = search(eng, fa, ns, f"{work}/edges.fa", work, tag + "e", bp, threads)
    return [x for v in ex.map(_judge, (j for c in ns for j in _jobs(c, h[c], e[c], by[c]))) for x in v]


def _audition(eng, genome, fa, names, bp, by, reps, intact, work, threads) -> dict:
    wins, every = [], int(SAMPLE_WIN / SAMPLE_SHARE)
    pos = every // 2
    for c, n in zip(names, fa.lengths):
        while pos < n:
            wins.append((c, pos, min(n, pos + SAMPLE_WIN)))
            pos += every
        pos -= n
        pos = max(pos, 0)
    w = _Window(fa, wins)
    _fasta(f"{work}/all.fa", [(r.id, r.seq) for r in reps.values()])
    h = search(eng, w, list(w.wins), f"{work}/all.fa", work, "s", bp, threads)
    e = search(eng, w, list(w.wins), f"{work}/edges.fa", work, "se", bp, threads)
    jobs = []
    for n, (c, a, b) in w.wins.items():         # back to genome coordinates
        for x in h[n] + e[n]:
            x.start, x.end = x.start + a, x.end + a
        jobs += _jobs(c, h[n], e[n], by[c])
    with ProcessPoolExecutor(threads, initializer=_init, initargs=(genome, f"{work}/all.fa")) as ex:
        loci = [x for v in ex.map(_judge, jobs) for x in v]
    _set_ends(loci, fa, genome, f"{work}/all.fa", reps, threads)
    calls = candidates(loci)
    ev = events(calls, [fam(reps[x.rep]) for x in calls], fa.fetch, work, os.path.dirname(shutil.which("mmseqs")), threads)
    _, fams, _, _ = rate(calls, ev, reps, intact, 0)
    return {f: (n, s) for f, (n, s) in fams.items() if n >= DROP_N and s < DROP_SHARE}


def _fasta(path: str, recs) -> None:
    with open(path, "w") as fo:
        fo.writelines(f">{n}\n{s}\n" for n, s in recs)


def _cached(work: str, name: str, make):
    """A finished stage is read back when the same inputs are run again in the same folder."""
    p = os.path.join(work, name + ".pkl")
    if os.path.exists(p):
        with open(p, "rb") as fh:
            return pickle.load(fh)
    x = make()
    with open(p + ".part", "wb") as fo:
        pickle.dump(x, fo)
    os.replace(p + ".part", p)
    return x
