"""A tiny genome with everything a run must tell apart."""
import os
import random
import shutil

import pysam
import pytest

from ltr_solo.io import revcomp


def mutate(s, d, rng):
    return "".join(rng.choice("ACGT".replace(b, "")) if rng.random() < d else b for b in s)


def pytest_sessionstart(session):
    """On the CI machine a missing search tool is a failure, not a reason to skip."""
    if os.environ.get("CI") and not (shutil.which("blastn") and shutil.which("mmseqs")):
        raise pytest.UsageError("blastn and mmseqs must be installed on CI")


def make_toy(d, solos=12, family=True, lower=False, bgzip=False):
    """Three families x 6 intact elements, a third without a TSD; `solos` solo-LTRs (the first four without a TSD);
    4 truncated copies (LTR + internal, no second LTR); 4 half LTRs. Returns paths and the truth, 0-based half-open."""
    rng = random.Random(11)
    dna = lambda k: "".join(rng.choice("ACGT") for _ in range(k))
    g, rows, truth = [dna(3000)], [], []
    pos = lambda: sum(map(len, g))

    def add(piece, kind=None, strand="+", tsd=True):
        t = dna(5)
        a = pos() + 5
        g.append((t if tsd else dna(5)) + (piece if strand == "+" else revcomp(piece)) + (t if tsd else dna(5)) + dna(2500))
        if kind:
            truth.append((a, a + len(piece), kind, strand))
        return a

    fams = []
    for f in range(3):
        ltr, inner = "TG" + dna(396 + 150 * f) + "CA", dna(3000)
        fams.append((ltr, inner))
        for i in range(6):
            strand = "+-"[i % 2]
            e = mutate(ltr, .02, rng) + mutate(inner, .02, rng) + mutate(ltr, .02, rng)
            a = add(e, strand=strand, tsd=i % 3 > 0)
            rows.append((f"chr1:{a + 1}-{a + len(e)}#LTR/Copia/Ale", len(ltr), strand, f"fam{f}"))
    for i in range(solos):
        ltr, _ = fams[i % 3]
        add(mutate(ltr, .03, rng), "solo", "+-"[i % 2], tsd=i >= 4)
    for i in range(4):
        ltr, inner = fams[i % 3]
        add(mutate(ltr + inner[:1200], .03, rng), "truncated", "+-"[i % 2])
    for i in range(4):
        add(mutate(fams[i % 3][0][:200], .03, rng), "partial", "+-"[i % 2])
    fa = d / "toy.fa"
    seq = "".join(g)
    if lower:
        seq = seq.lower()
    fa.write_text(">chr1 toy\n" + "\n".join(seq[i:i + 80] for i in range(0, len(seq), 80)) + "\n>chr2\n" + dna(20000) + "\n")
    if bgzip:
        pysam.tabix_compress(str(fa), str(fa) + ".gz")
        fa = d / "toy.fa.gz"
    pysam.faidx(str(fa))
    with open(d / "toy_LTRs_depth0_clean_ltr.tsv", "w") as fo:
        fo.write("#seq_id\tltr5_len\tltr3_len\tk2p\tstrand" + ("\tfamily" if family else "") + "\tdomains\tnest_status\n")
        for name, n, strand, f in rows:
            fo.write(f"{name}\t{n}\t{n}\t0.04\t{strand}" + (f"\t{f}" if family else "") + "\tGAG|RT\t.\n")
    return {"genome": str(fa), "ltr": str(d / "toy_LTRs"), "truth": truth, "dir": d}


@pytest.fixture(scope="session")
def toy(tmp_path_factory):
    return make_toy(tmp_path_factory.mktemp("toy"))
