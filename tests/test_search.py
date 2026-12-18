import random
import shutil

import pysam
import pytest

from ltr_solo.io import open_fasta, revcomp
from ltr_solo.search import blocks, engine, search


@pytest.mark.skipif(not shutil.which("blastn"), reason="needs blastn")
@pytest.mark.parametrize("threads", [1, 8])
def test_hits_have_right_coordinates_on_both_strands(tmp_path, threads):
    rng = random.Random(1)
    dna = lambda k: "".join(rng.choice("ACGT") for _ in range(k))
    lib = {f"r{i}": dna(300 + 10 * i) for i in range(5)}
    g, truth = dna(1000), []
    for i, (k, s) in enumerate(lib.items()):
        truth.append((k, len(g), len(g) + len(s), "+-"[i % 2]))
        g += (s if i % 2 == 0 else revcomp(s)) + dna(1000)
    p, q = tmp_path / "g.fa", tmp_path / "q.fa"
    p.write_text(f">chr|1 x\n{g.lower()}\n>empty_of_hits\n{dna(500)}\n")
    q.write_text("".join(f">{k}\n{s}\n" for k, s in lib.items()))
    pysam.faidx(str(p))
    fa = open_fasta(str(p))
    h = search(engine(), fa, list(fa.references), str(q), str(tmp_path), "t", len(g), threads)
    assert sorted((x.rep, x.start, x.end, x.strand) for x in h["chr|1"]) == truth and h["empty_of_hits"] == []
    assert not list(tmp_path.glob("t.*"))


def test_blocks_keep_order_and_never_split_a_sequence():
    assert blocks(["a", "b", "c", "d"], [60_000_000, 50_000_000, 300_000_000, 1]) == [["a"], ["b"], ["c"], ["d"]]
    assert blocks(["a", "b"], [1, 1]) == [["a", "b"]] and blocks([], []) == []
