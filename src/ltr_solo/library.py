"""LTR library: LTRs grouped into subfamilies, one consensus each, with ends learned from the copies.

A consensus is closer to every copy than any copy is to another, so one sequence finds old, diverged solo-LTRs that no
single copy would, and the library stays small on large genomes.

Two copies of a family sit in unrelated places, so their sequences agree up to the true LTR end and stop agreeing
there. Each representative's two outer ends are put where that agreement breaks, whatever the annotation said. No TSD
or TG..CA is used, so both stay independent checks on the result.
"""
from __future__ import annotations

import math
import os
import shutil
import subprocess
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass

import edlib

from .io import Element, InputError, open_fasta, revcomp

MIN_LTR = 100       # bp; LTR_peel's own floor
SUB_ID = 0.80       # subfamily identity (the 80% of the 80-80-80 rule, Wicker et al. 2007)
MERGE_ID = 0.85     # corrected consensus LTRs more alike than this are one; the search reaches ~70%
SUB_COV = 0.80      # of both sequences, so short and long LTR versions stay apart
IN, OUT = 100, 60   # bp inside and outside an annotated end that the end search looks at
MAX_MEMBERS = 40    # copies compared per end; more changes nothing
MIN_MEMBERS = 4     # fewer independent copies cannot place an end
FLANK = 400         # bp beyond an annotated end searched for a borrowed end
EDGE = 150          # bp of internal sequence kept from beside each LTR
BORROW_ARM, BORROW_ID = 50, 0.75    # an end is borrowed when 50 bp of it align at 75% identity or better
DONORS = 8          # learned relatives tried, largest first


@dataclass(slots=True)
class Rep:
    id: str
    seq: str
    family: str
    cls: str
    n: int                      # elements in the subfamily
    shift5: int = 0             # bp the representative's ends moved (positive = outward)
    shift3: int = 0
    ends: str = "annotated"     # annotated, learned (from its own copies) or borrowed (from a learned relative)
    shared_flank: float = 0.0   # share of copies whose flanks also match: copies of a longer repeat, not insertions
    edge5: str = ""             # internal sequence that follows a 5' LTR / precedes a 3' LTR
    edge3: str = ""
    source: Element | None = None
    members: dict | None = None  # family name -> intact elements whose LTRs this one stands for


def oriented(fa, e: Element, a: int, b: int) -> str:
    """Sequence of genome interval [a, b) on the element's strand; out-of-range bases are N."""
    n = fa.get_reference_length(e.chrom)
    s = "N" * max(0, -a) + fa.fetch(e.chrom, max(0, a), min(n, b)).upper() + "N" * max(0, b - n)
    return revcomp(s) if e.strand == "-" else s


def ltr5(fa, e: Element, out: int = 0, inner: int = 0) -> str:
    """5' LTR on the element's strand, with `out` bp of outer flank and `inner` bp of internal sequence."""
    if e.strand == "-":
        return oriented(fa, e, e.end - e.l3 - inner, e.end + out)
    return oriented(fa, e, e.start - out, e.start + e.l5 + inner)


def ltr3(fa, e: Element, out: int = 0, inner: int = 0) -> str:
    if e.strand == "-":
        return oriented(fa, e, e.start - out, e.start + e.l5 + inner)
    return oriented(fa, e, e.end - e.l3 - inner, e.end + out)


def outward(rep: str, other: str) -> str | None:
    """rep and other read from inside an LTR outward. Per rep base: the aligned base of `other`, '-' where it has none.
    None when the two do not share the inner part."""
    k = edlib.align(rep[:40], other[:80], mode="HW", task="locations", k=14)
    if k["editDistance"] < 0:
        return None
    other = other[k["locations"][0][0] or 0:]
    nice = edlib.getNiceAlignment(edlib.align(rep, other, mode="SHW", task="path"), rep, other)
    return "".join(x for q, x in zip(nice["query_aligned"], nice["target_aligned"]) if q != "-")


def break_point(rep: str, rows: list[str]) -> tuple[int, float]:
    """Bases from the inside until the copies stop agreeing, and the share of copies that still follow the majority
    beyond the annotated end. Agreement is counted among all copies, so the representative's own mutations do not
    matter; both rates (inside, outside) are read from the same columns."""
    rows = [rep] + rows
    m = len(rows)
    cols = ["".join(r[i] for r in rows) for i in range(len(rep))]
    top = [max("ACGT", key=c.count) for c in cols]
    k = [c.count(b) for c, b in zip(cols, top)]
    p_in, p_out = sum(k[:40]) / (40 * m), sum(k[-20:]) / (20 * m)
    far = range(len(rep) - OUT + 10, len(rep))
    shared = sum(sum(r[i] == top[i] for i in far) > 0.75 * len(far) for r in rows) / m
    if p_in - p_out < 0.1:                          # no difference between inside and outside
        return len(rep), shared
    p_in = min(p_in, 0.99)
    hit, miss = math.log(p_in / p_out), math.log((1 - p_in) / (1 - p_out))
    best, at, run = 0.0, 0, 0.0
    for i, x in enumerate(k):
        run += x * hit + (m - x) * miss
        if run >= best:
            best, at = run, i + 1
    return at, shared


def consensus(seed: str, seqs: list[str]) -> str:
    """Majority sequence of `seqs` aligned to `seed`."""
    n = len(seed)
    votes = [dict.fromkeys("ACGT-", 0) for _ in range(n)]
    ins: list[dict[str, int]] = [{} for _ in range(n + 1)]
    used = 0
    for s in seqs:
        r = edlib.align(s, seed, mode="NW", task="path", k=int(0.45 * max(n, len(s))))
        if r["editDistance"] < 0:
            continue
        used += 1
        al = edlib.getNiceAlignment(r, s, seed)
        i, run = 0, ""
        for x, y in zip(al["query_aligned"], al["target_aligned"]):
            if y == "-":
                run += x
                continue
            if run:
                ins[i][run] = ins[i].get(run, 0) + 1
                run = ""
            if x in votes[i]:
                votes[i][x] += 1
            i += 1
        if run:
            ins[n][run] = ins[n].get(run, 0) + 1
    if used < 3:
        return seed
    out = []
    for i in range(n + 1):
        if ins[i] and sum(ins[i].values()) > used / 2:
            out.append(max(ins[i], key=lambda k: (ins[i][k], k)))
        if i < n:
            b = max("ACGT-", key=lambda k: (votes[i][k], k == seed[i]))
            out.append("" if b == "-" else b)
    return "".join(out)


def _cut(fa, e: Element, r: Rep) -> None:
    """Set the representative's sequence and the internal sequence beside each LTR from its end shifts."""
    s = oriented(fa, e, e.start - FLANK, e.end + FLANK)
    n5, n3 = (e.l3, e.l5) if e.strand == "-" else (e.l5, e.l3)
    a0, b0 = FLANK - r.shift5, FLANK + n5 + r.shift3                        # 5' LTR
    a1, b1 = len(s) - FLANK - n3 - r.shift5, len(s) - FLANK + r.shift3      # 3' LTR
    # outer 5' end from the 5' LTR, outer 3' end from the 3' LTR: that is where each end faces the genome
    body = s[a0:min(b0, FLANK + n5)]
    r.seq = body + s[b1 - r.shift3:b1] if r.shift3 > 0 else body
    r.edge5, r.edge3 = s[b0:min(b0 + EDGE, a1)], s[max(b0, a1 - EDGE):a1]


def _learn(job):
    """One subfamily: choose the representative, learn its ends."""
    genome, rid, els = job
    fa = open_fasta(genome)
    L = sorted((e.l5 + e.l3) / 2 for e in els)
    mid = L[len(L) // 2]
    # the member nearest the median length, not the longest: the longest is the one most likely annotated too far out
    i0 = min(range(len(els)), key=lambda i: (abs((els[i].l5 + els[i].l3) / 2 - mid), i))
    rep = els[i0]
    step = max(1, (len(els) - 1) // MAX_MEMBERS)
    others = [e for i, e in enumerate(els) if i != i0][::step][:MAX_MEMBERS]
    r = Rep(rid, "", rep.family, rep.cls, len(els), source=rep, members=dict(Counter(e.family for e in els)))
    _cut(fa, rep, r)
    if len(others) + 1 < MIN_MEMBERS:
        return r
    inn = min(IN, len(r.seq) // 2)
    w5 = ltr5(fa, rep, OUT)[:OUT + inn][::-1]               # outward over the 5' end
    w3 = ltr3(fa, rep, OUT)[-(OUT + inn):]                  # outward over the 3' end
    m5 = [m for e in others if (m := outward(w5, ltr5(fa, e, OUT + 40)[:OUT + 40 + inn][::-1]))]
    m3 = [m for e in others if (m := outward(w3, ltr3(fa, e, OUT + 40)[-(OUT + 40 + inn):]))]
    if min(len(m5), len(m3)) + 1 < MIN_MEMBERS:
        return r
    a5, s5 = break_point(w5, m5)
    a3, s3 = break_point(w3, m3)
    r.shared_flank = max(s5, s3)
    if a5 in (0, OUT + inn) or a3 in (0, OUT + inn):        # no break inside the window: keep the annotated ends
        return r
    r.shift5, r.shift3, r.ends = a5 - inn, a3 - inn, "learned"
    _cut(fa, rep, r)
    r.seq = consensus(r.seq, [r.seq] + [x for e in others if (x := _trimmed(fa, e, r.seq))])
    return r


def _trimmed(fa, e: Element, ltr: str) -> str | None:
    """The part of e's 5' LTR region that aligns to `ltr` end to end."""
    s = ltr5(fa, e, OUT, OUT)
    r = edlib.align(ltr, s, mode="HW", task="locations", k=int(0.35 * len(ltr)))
    if r["editDistance"] < 0:
        return None
    a, b = r["locations"][0]
    return s[a:b + 1]


def _borrow(job):
    """Ends for a subfamily too small to learn its own: where the ends of a learned relative align on it."""
    genome, r, donors = job
    e = r.source
    fa = open_fasta(genome)
    best = None
    L, R = ltr5(fa, e, FLANK), ltr3(fa, e, FLANK)
    for d in donors:
        k = int(BORROW_ARM * (1 - BORROW_ID))
        x = edlib.align(d[:BORROW_ARM], L, mode="HW", task="locations", k=k)
        y = edlib.align(d[-BORROW_ARM:], R, mode="HW", task="locations", k=k)
        if min(x["editDistance"], y["editDistance"]) < 0:
            continue
        a, b = x["locations"][0][0], y["locations"][-1][1] + 1
        s5, s3 = FLANK - a, b - (len(R) - FLANK)
        size = len(L) - FLANK + s5 + s3
        if not 0.8 * len(d) <= size <= 1.25 * len(d):       # the two ends found must enclose an LTR of that size
            continue
        key = x["editDistance"] + y["editDistance"]
        if best is None or key < best[0]:
            best = (key, s5, s3)
    if best:
        _, r.shift5, r.shift3 = best
        r.ends = "borrowed"
        _cut(fa, e, r)
    return r


def cluster(fasta: str, out: str, ident: float, bin_dir: str, threads: int) -> list[list[str]]:
    """Clusters of record names at `ident` identity over SUB_COV of both sequences."""
    cmd = [os.path.join(bin_dir, "mmseqs"), "easy-cluster", fasta, out, out + ".tmp", "--min-seq-id", str(ident), "-c",
           str(SUB_COV), "--cov-mode", "0", "--single-step-clustering", "1", "-k", "11", "-s", "7.5", "--threads", str(threads), "-v", "1"]
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode:
        raise InputError("mmseqs failed: " + (r.stderr or r.stdout).strip()[-300:])
    shutil.rmtree(out + ".tmp", ignore_errors=True)
    clu = defaultdict(list)
    with open(out + "_cluster.tsv") as fh:
        for line in fh:
            a, b = line.split()
            clu[a].append(b)
    return list(clu.values())


def cluster_flanks(fasta: str, out: str, ident: float, bin_dir: str, threads: int) -> list[list[str]]:
    """Clusters of short records that already share one orientation. easy-cluster starts with a k-mer step that can give
    other clusters each time it is run on the same file; its later steps do not, and are run here by themselves."""
    tmp = out + ".mm"
    shutil.rmtree(tmp, ignore_errors=True)
    os.makedirs(tmp)
    db, n = f"{tmp}/db", ["--threads", str(threads), "-v", "1"]
    for cmd in (["createdb", fasta, db, "--dbtype", "2", "--shuffle", "0", "-v", "1"],
                ["prefilter", db, db, f"{tmp}/pre", "-k", "11", "-s", "7.5", "-c", str(SUB_COV), "--cov-mode", "0",
                 "--exact-kmer-matching", "1", "--max-seqs", "300", *n],
                ["align", db, db, f"{tmp}/pre", f"{tmp}/aln", "--min-seq-id", str(ident), "-c", str(SUB_COV), "--cov-mode", "0",
                 "--alignment-mode", "3", *n],
                ["clust", db, f"{tmp}/aln", f"{tmp}/clu", *n],
                ["createtsv", db, db, f"{tmp}/clu", f"{tmp}/clu.tsv", *n]):
        r = subprocess.run([os.path.join(bin_dir, "mmseqs"), *cmd], capture_output=True, text=True)
        if r.returncode:
            raise InputError(f"mmseqs {cmd[0]} failed: " + (r.stderr or r.stdout).strip()[-300:])
    clu = defaultdict(list)
    with open(f"{tmp}/clu.tsv") as fh:
        for line in fh:
            a, b = line.split()
            clu[a].append(b)
    shutil.rmtree(tmp, ignore_errors=True)
    return list(clu.values())


def is_array(seq: str) -> bool:
    """A tandem array (satellite) annotated as an LTR: most of its 11-base words are repeats of one another."""
    n = len(seq) - 10
    return n > 0 and len({seq[i:i + 11] for i in range(n)}) < 0.5 * n


def merge(reps: list[Rep], out: str, bin_dir: str, threads: int) -> list[Rep]:
    """With ends corrected, many representatives are the same LTR: keep the best supported of each group."""
    rank = {"learned": 0, "borrowed": 1, "annotated": 2}
    by = {r.id: r for r in reps}
    with open(f"{out}/reps.fa", "w") as fo:
        fo.writelines(f">{r.id}\n{r.seq}\n" for r in reps)
    kept = []
    for c in cluster(f"{out}/reps.fa", f"{out}/merged", MERGE_ID, bin_dir, threads):
        g = sorted((by[i] for i in c), key=lambda r: (rank[r.ends], -r.n, r.id))
        g[0].n = sum(r.n for r in g)
        g[0].members = dict(sum((Counter(r.members or {}) for r in g), Counter()))
        kept.append(g[0])
    return sorted(kept, key=lambda r: (-r.n, r.id))


def build(genome: str, elements: list[Element], out: str, bin_dir: str, threads: int) -> list[Rep]:
    """Representatives of all LTRs; writes <out>/library.fa and <out>/edges.fa."""
    fa = open_fasta(genome)
    names = set(fa.references)
    use = [e for e in elements if e.chrom in names and min(e.l5, e.l3) >= MIN_LTR]
    if not use:
        raise InputError("no element of the LTR annotation lies on a sequence of the genome; do the names match?")
    os.makedirs(out, exist_ok=True)
    with open(f"{out}/ltrs.fa", "w") as fo:
        for i, e in enumerate(use):
            s = ltr5(fa, e)
            if s.count("N") < 0.1 * len(s):
                fo.write(f">{i}\n{s}\n")
    clu = cluster(f"{out}/ltrs.fa", f"{out}/clu", SUB_ID, bin_dir, threads)
    jobs = [(genome, f"r{k}", [use[i] for i in sorted(v)]) for k, v in enumerate(sorted(([int(i) for i in c] for c in clu), key=lambda v: (-len(v), v[0])))]
    with ProcessPoolExecutor(threads) as ex:
        reps = list(ex.map(_learn, jobs, chunksize=8))
        donors = defaultdict(list)
        for r in reps:
            if r.ends == "learned" and len(donors[r.family]) < DONORS:
                donors[r.family].append(r.seq)
        reps = list(ex.map(_borrow, ((genome, r, donors[r.family] if r.ends == "annotated" and r.family != "." else []) for r in reps),
                           chunksize=8))
    reps = merge([r for r in reps if len(r.seq) >= MIN_LTR and not is_array(r.seq)], out, bin_dir, threads)
    with open(f"{out}/library.fa", "w") as f1, open(f"{out}/edges.fa", "w") as f2:
        for r in reps:
            f1.write(f">{r.id}\n{r.seq}\n")
            f2.write(f">{r.id}_a\n{r.edge5}\n>{r.id}_z\n{r.edge3}\n")
    return reps
