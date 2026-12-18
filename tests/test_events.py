import inspect
import random
import shutil

import pytest

from ltr_solo.evidence import Locus
from ltr_solo.io import revcomp
from ltr_solo.pipeline import events


def locus(chrom, start, end, strand, rep):
    names = list(inspect.signature(Locus).parameters)
    kw = {k: 0 for k in names}
    kw.update(chrom=chrom, start=start, end=end, strand=strand, rep=rep)
    return Locus(**kw)


@pytest.mark.skipif(not shutil.which("mmseqs"), reason="needs mmseqs")
def test_duplicated_solo_is_one_event_and_separate_insertions_are_not(tmp_path):
    rng = random.Random(3)
    dna = lambda k: "".join(rng.choice("ACGT") for _ in range(k))
    ltr, host = dna(300), dna(400)
    carried = host[:200] + ltr + host[200:]
    g, calls = dna(500), []
    for k in range(6):                      # one solo, copied with its host, on both strands
        a = len(g) + 200
        g += (carried if k % 2 == 0 else revcomp(carried)) + dna(500)
        calls.append(locus("c", a, a + 300, "+-"[k % 2], "r1"))
    for k in range(5):                      # separate insertions of the same LTR
        g += ltr + dna(500)
        calls.append(locus("c", len(g) - 800, len(g) - 500, "+", "r1"))
    ev = events(calls, ["f"] * 11, lambda c, a, b: g[a:b], str(tmp_path), shutil.which("mmseqs").rsplit("/", 1)[0], 2)
    assert len(set(ev[:6])) == 1 and len(set(ev[6:])) == 5 and not set(ev[:6]) & set(ev[6:])
