"""Library against genome, one block of sequences at a time, so disk and memory stay small on large genomes."""
from __future__ import annotations

import heapq
import os
import shutil
import subprocess
from concurrent.futures import ThreadPoolExecutor

from .evidence import Hit
from .io import InputError

BLOCK = 100_000_000     # bp searched at once; a longer sequence is its own block
EVALUE = "1e-5"         # against the whole genome, whatever the block
MIN_QCOV = 25           # % of a library LTR one alignment must cover; smaller scraps are never a solo-LTR
PART = 20_000           # bp of library per blastn process; fixed, so that results never depend on the number of threads
PIECE = 10_000_000      # bp of a sequence held in memory at a time while a block is written
FMT = "6 qseqid qlen qstart qend sseqid sstart send nident length bitscore"


def engine() -> tuple[str, str]:
    """Paths of blastn and makeblastdb."""
    b = shutil.which("blastn"), shutil.which("makeblastdb")
    if not all(b):
        raise InputError("blastn and makeblastdb not found; install the environment in environment.yml")
    return b


def blocks(names: list[str], lengths: list[int]) -> list[list[str]]:
    out, cur, size = [], [], 0
    for n, k in zip(names, lengths):
        if cur and size + k > BLOCK:
            out.append(cur)
            cur, size = [], 0
        cur.append(n)
        size += k
    return out + [cur] if cur else out


def parts(query: str, base: str, size: int = PART) -> list[str]:
    """The query FASTA (one line per sequence) split into files of about `size` bp, the same split on every machine."""
    with open(query) as fh:
        recs = list(zip(fh, fh))
    recs.sort(key=lambda r: (-len(r[1]), r[0]))
    k = max(1, -(-sum(len(r[1]) for r in recs) // size))
    bins: list[list] = [[0, i, []] for i in range(min(k, len(recs)))]
    heapq.heapify(bins)
    for r in recs:
        b = heapq.heappop(bins)
        b[0] += len(r[1])
        b[2].append(r)
        heapq.heappush(bins, b)
    out = []
    for _, i, rs in bins:
        out.append(f"{base}.q{i}.fa")
        with open(out[-1], "w") as fo:
            fo.writelines(x + y for x, y in rs)
    return out


def _run(cmd: list[str]) -> None:
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode:
        raise InputError(f"{os.path.basename(cmd[0])} failed: {r.stderr.strip()[-300:]}")


def search(eng, fa, names: list[str], query: str, work: str, tag: str, genome_bp: int, threads: int) -> dict[str, list[Hit]]:
    """Hits of `query` on the sequences `names`, as {sequence: hits}."""
    blastn, mkdb = eng
    base = os.path.join(work, tag)
    with open(base + ".fa", "w") as fo:
        for i, n in enumerate(names):       # numbered, because BLAST rewrites some names
            fo.write(f">s{i}\n")
            for off in range(0, fa.get_reference_length(n), PIECE):
                fo.write(fa.fetch(n, off, off + PIECE).upper())
            fo.write("\n")
    _run([mkdb, "-in", base + ".fa", "-dbtype", "nucl", "-out", base + ".db"])
    # blastn shares one search poorly among threads, so the library is split into single-thread searches.
    # Simple repeats may not start an alignment (dust) but may lie inside one (soft masking).
    qs = parts(query, base)
    with ThreadPoolExecutor(max(1, threads)) as ex:
        list(ex.map(lambda q: _run(
            [blastn, "-task", "blastn", "-evalue", EVALUE, "-dbsize", str(genome_bp), "-dust", "yes", "-soft_masking", "true",
             "-qcov_hsp_perc", str(MIN_QCOV), "-max_target_seqs", str(max(500, len(names))), "-num_threads", "1",
             "-query", q, "-db", base + ".db", "-outfmt", FMT, "-out", q + ".tsv"]), qs))
    hits: dict[str, list[Hit]] = {n: [] for n in names}
    for p in qs:
        with open(p + ".tsv") as fh:
            for line in fh:
                q, ql, a0, a1, s, a, b, ni, n, bits = line.split()
                x, y = int(a), int(b)
                hits[names[int(s[1:])]].append(Hit(q, min(x, y) - 1, max(x, y), "+" if x <= y else "-", int(a0) - 1, int(a1),
                                                   int(ql), int(ni) / int(n), float(bits)))
    for f in os.listdir(work):
        if f.startswith(tag + "."):
            os.remove(os.path.join(work, f))
    return hits
