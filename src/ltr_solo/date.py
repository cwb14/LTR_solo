"""Age of each solo-LTR, in the units of an intact element's LTR-pair divergence (K2P).

A copy has collected substitutions since it inserted. Those it shares with relatives were in its source; those found
in none of its nearest relatives arose in the copy. More relatives recognize more of what was in the source, but each
one can also carry, by its own mutation, the very base the copy gained, and hide it. A relative at divergence d does so
with probability about d/6 (half of d is its own; a third of substitutions give the same base), so old copies, whose
relatives are all distant, are compared with few of them and young copies with many. Twice the private count per site equals what the two LTRs of an
intact element of the same age would differ by, so ages of solo-LTRs and intact elements sit on one scale. The
divergence from the single nearest relative is given too; it also contains the relative's own substitutions and the
distance between their sources. The age is that of the INSERTION, not of the recombination that removed the rest.

A relative that is the same insertion, copied along with the DNA around it (a duplicated segment, the other subgenome
of a polyploid), is left out: it shares the copy's substitutions up to the duplication and would make the copy look
only as old as that.

How good the estimate is in this genome is measured, not assumed: one LTR of intact elements is dated the same way
with its own partner hidden, and compared with the pair.
"""
from __future__ import annotations

import logging
import math
import os
import random
import subprocess
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass

import edlib

from .io import Element, InputError, open_fasta, revcomp
from .search import parts

log = logging.getLogger("ltr_solo")

NEIGHBORS = 20          # at most this many nearest relatives define what is private
MASK = 0.10             # relatives are added, nearest first, until the chance that one hides a substitution reaches this
MIN_NEIGHBORS = 3       # fewer: no age
PER_FAMILY = 300        # elements per family whose LTRs go into the comparison set; more only adds run time
CHECK_N = 2000          # intact elements used to measure the error
CHECK_MIN_K = 0.005     # below this an LTR pair differs at too few sites to measure a ratio
RANGE = (0.1, 0.9)      # the reported range holds 80% of the checked elements
FLANK = 50              # bp on each side that tell one insertion from another
FLANK_ID = 0.80         # both flanks alike at this identity: the same insertion, duplicated with its surroundings
_PUR = "AG"


@dataclass(slots=True)
class Age:
    age: float          # 2 x private substitutions per site, K2P
    nearest: float      # K2P to the nearest relative
    neighbors: int
    sites: int


def k2p(ts: int, tv: int, n: int) -> float:
    if not n:
        return float("nan")
    p, q = ts / n, tv / n
    a, b = 1 - 2 * p - q, 1 - 2 * q
    return -0.5 * math.log(a) - 0.25 * math.log(b) if a > 0 and b > 0 else 1.0


def estimate(seq: str, hits: list[tuple[int, str, str]]) -> Age | None:
    """`hits`: (query start, aligned query, aligned relative) of the relatives of `seq`."""
    rel = []
    for q0, x, y in hits:
        pos, ts, tv, n, col = q0, 0, 0, 0, {}
        for u, v in zip(x, y):
            if u == "-":
                continue
            if u in "ACGT" and v in "ACGT":
                n += 1
                col[pos] = v
                if u != v:
                    if (u in _PUR) == (v in _PUR):
                        ts += 1
                    else:
                        tv += 1
            pos += 1
        if n:
            rel.append((k2p(ts, tv, n), col))
    if len(rel) < MIN_NEIGHBORS:
        return None
    rel.sort(key=lambda r: r[0])
    top, hidden = [], 0.0
    for r in rel[:NEIGHBORS]:
        hidden += r[0] / 6
        if len(top) >= MIN_NEIGHBORS and hidden > MASK:
            break
        top.append(r)
    ts = tv = n = 0
    for i, u in enumerate(seq):
        b = [c[i] for _, c in top if i in c]
        if len(b) < MIN_NEIGHBORS or u not in "ACGT":
            continue
        n += 1
        if u not in b:
            v = Counter(b).most_common(1)[0][0]
            if (u in _PUR) == (v in _PUR):
                ts += 1
            else:
                tv += 1
    if not n:
        return None
    return Age(2 * k2p(ts, tv, n), rel[0][0], len(top), n)


def same_site(a: tuple[str, str], b: tuple[str, str], minus: bool) -> bool:
    """Do two copies sit in the same surroundings? a, b: (left, right) flanks on the genome's forward strand."""
    if minus:
        b = (revcomp(b[1]), revcomp(b[0]))
    k = int(FLANK * (1 - FLANK_ID))
    return all(len(x) == FLANK and len(y) == FLANK and "N" not in x and edlib.align(x, y, mode="NW", task="distance", k=k)["editDistance"] >= 0
               for x, y in zip(a, b))


_FLANKS: dict[str, dict[str, tuple[str, str]]] = {}


def _flanks(path: str) -> dict[str, tuple[str, str]]:
    if path not in _FLANKS:
        with open(path) as fh:
            _FLANKS[path] = {n: (a, b) for n, a, b in (line.rstrip("\n").split("\t") for line in fh)}
    return _FLANKS[path]


def _part(job) -> tuple[dict[str, Age], int]:
    blastn, query, db, flanks = job
    fl = _flanks(flanks)
    with open(query) as fh:
        seqs = {n[1:].strip(): s.strip() for n, s in zip(fh, fh)}
    cmd = [blastn, "-task", "blastn", "-dust", "no", "-evalue", "1e-10", "-qcov_hsp_perc", "50", "-max_target_seqs", "100",
           "-max_hsps", "1", "-num_threads", "1", "-query", query, "-db", db,
           "-outfmt", "6 qseqid sseqid qstart qseq sseq sstrand"]
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode:
        raise InputError(f"blastn failed: {r.stderr.strip()[-300:]}")
    by, dup = defaultdict(list), set()
    for line in r.stdout.splitlines():
        q, s, q0, x, y, strand = line.split("\t")
        e = s.split("_")[0]
        if q[0] == "c" and e == "e" + q[1:]:        # a checked LTR never sees its own element
            continue
        if same_site(fl[q], fl[e], strand == "minus"):
            dup.add(q)
            continue
        by[q].append((int(q0) - 1, x, y))
    out = {}
    for q, hits in by.items():
        a = estimate(seqs[q], hits)
        if a:
            out[q] = a
    return out, sum(q[0] == "s" for q in dup)


def date(genome: str, elements: list[Element], calls: list[tuple[str, int, int]], work: str, eng: tuple[str, str],
         threads: int) -> tuple[list[Age | None], list[tuple[float, Age]]]:
    """Ages of `calls` (chrom, start, end; 0-based half-open) and the check: (own LTR-pair K2P, estimate) of intact
    elements dated with their partner LTR hidden."""
    blastn, mkdb = eng
    fa = open_fasta(genome)
    rng = random.Random(1)
    fam = defaultdict(list)
    for i, e in enumerate(elements):
        fam[e.family if e.family not in (".", "") else f"_{i}"].append(i)
    keep = sorted(i for v in fam.values() for i in (v if len(v) <= PER_FAMILY else rng.sample(v, PER_FAMILY)))
    os.makedirs(work, exist_ok=True)
    db = f"{work}/ltrs"
    with open(db + ".fa", "w") as fo:
        for i in keep:
            e = elements[i]
            fo.write(f">e{i}_5\n{fa.fetch(e.chrom, e.start, e.start + e.l5).upper()}\n"
                     f">e{i}_3\n{fa.fetch(e.chrom, e.end - e.l3, e.end).upper()}\n")
    r = subprocess.run([mkdb, "-in", db + ".fa", "-dbtype", "nucl", "-out", db], capture_output=True, text=True)
    if r.returncode:
        raise InputError(f"makeblastdb failed: {r.stderr.strip()[-300:]}")
    ok = [i for i in keep if elements[i].classified and not elements[i].nested and (elements[i].k2p or 0) >= CHECK_MIN_K]
    check = sorted(rng.sample(ok, min(CHECK_N, len(ok))))
    size = dict(zip(fa.references, fa.lengths))
    side = lambda c, a, b: (fa.fetch(c, max(0, a - FLANK), a).upper(), fa.fetch(c, b, min(size[c], b + FLANK)).upper())
    with open(f"{work}/q.fa", "w") as fo, open(f"{work}/q.flanks", "w") as ff:
        for i in keep:
            e = elements[i]
            ff.write("e%d\t%s\t%s\n" % (i, *side(e.chrom, e.start, e.end)))
        for n, (c, a, b) in enumerate(calls):
            fo.write(f">s{n}\n{fa.fetch(c, a, b).upper()}\n")
            ff.write("s%d\t%s\t%s\n" % (n, *side(c, a, b)))
        for i in check:
            e = elements[i]
            fo.write(f">c{i}\n{fa.fetch(e.chrom, e.start, e.start + e.l5).upper()}\n")
            ff.write("c%d\t%s\t%s\n" % (i, *side(e.chrom, e.start, e.end)))
    res: dict[str, Age] = {}
    qs = parts(f"{work}/q.fa", f"{work}/q")
    with ProcessPoolExecutor(threads) as ex:
        same = 0
        for d, k in ex.map(_part, ((blastn, q, db, f"{work}/q.flanks") for q in qs)):
            res.update(d)
            same += k
    log.info("%d solo-LTRs have an intact copy of the same insertion elsewhere (duplicated DNA); it is not used to date them", same)
    for f in os.listdir(work):
        if f.startswith(("q.", "ltrs.")):
            os.remove(os.path.join(work, f))
    return ([res.get(f"s{n}") for n in range(len(calls))],
            [(elements[i].k2p, res[f"c{i}"]) for i in check if f"c{i}" in res])


def error_range(check: list[tuple[float, Age]]) -> tuple[float, float, float] | None:
    """(low, median, high) of estimate / own over the checked elements; None when too few to say."""
    r = sorted(a.age / own for own, a in check)
    if len(r) < 30:
        return None
    q = lambda p: r[min(len(r) - 1, int(p * len(r)))]
    return q(RANGE[0]), q(0.5), q(RANGE[1])
