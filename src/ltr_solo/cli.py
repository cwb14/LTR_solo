"""ltr_solo: find, date and classify solo-LTRs."""
from __future__ import annotations

import argparse
import logging
import os
import sys

from . import __version__
from .date import date
from .io import InputError
from .pipeline import run
from .report import KEPT, rows, text, write
from .search import engine

log = logging.getLogger("ltr_solo")


def main(argv=None) -> int:
    p = argparse.ArgumentParser(prog="ltr_solo", description="Find, date and classify solo-LTRs in a genome, starting from "
                                "its intact LTR retrotransposons.")
    p.add_argument("--genome", required=True, help="genome FASTA, plain or bgzip")
    p.add_argument("--ltr", required=True, help="intact LTR retrotransposons: an LTR_peel output prefix, or a GFF3 from EDTA, LTR_retriever or DANTE_LTR")
    p.add_argument("-o", "--out", default="ltr_solo_out", help="output folder (default %(default)s)")
    p.add_argument("-t", "--threads", type=int, default=16, help="CPU threads (default %(default)s)")
    p.add_argument("-v", "--verbose", action="store_true", help="print progress")
    p.add_argument("--version", action="version", version=__version__)
    a = p.parse_args(argv)
    if a.threads < 1:
        p.error("--threads must be at least 1")
    h = logging.StreamHandler(sys.stderr)
    h.setFormatter(logging.Formatter("[%(asctime)s] %(message)s", "%H:%M:%S"))
    log.handlers[:] = [h]
    log.setLevel(logging.INFO if a.verbose else logging.WARNING)
    log.propagate = False
    cores = len(os.sched_getaffinity(0)) if hasattr(os, "sched_getaffinity") else os.cpu_count() or 1
    threads, work = min(a.threads, cores), os.path.join(a.out, "work")
    if threads < a.threads:
        log.warning("this machine offers %d cores: using %d threads", cores, threads)
    try:
        r = run(a.genome, a.ltr, work, threads)
        rs = rows(r)
        kept = [w for w in rs if w.label in KEPT]
        log.info("dating %d solo-LTRs", len(kept))
        ages, check = date(a.genome, r.elements, [(w.x.chrom, w.x.start, w.x.end) for w in kept], os.path.join(work, "date"),
                           engine(), threads)
        for w, age in zip(kept, ages):
            w.age = age
        s = write(a.out, a.genome, r, rs, check)
    except InputError as ex:
        print(f"error: {ex}", file=sys.stderr)
        return 1
    except KeyboardInterrupt:
        print("interrupted; run the same command again to resume", file=sys.stderr)
        return 130
    print(text(s, r), end="")
    try:
        from .plot import figure
        log.info("drawing the overview figure")
        figure(a.out, a.genome, a.ltr)
    except Exception as ex:             # the tables are written; a figure that cannot be drawn must not lose the run
        print(f"warning: no figure was drawn ({type(ex).__name__}: {ex})", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
