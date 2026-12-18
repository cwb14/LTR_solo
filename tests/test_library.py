import random

import edlib
import pysam

from ltr_solo.io import Element, revcomp
from ltr_solo.library import _borrow, _learn, Rep, _cut


def mutate(s, d, rng):
    return "".join(rng.choice("ACGT".replace(b, "")) if rng.random() < d else b for b in s)


def make(tmp_path, wrong, n=8, d=0.04, seed=5):
    """n copies of one element on both strands; copy i has both LTRs annotated wrong(i) bp too long at each end."""
    rng = random.Random(seed)
    dna = lambda k: "".join(rng.choice("ACGT") for _ in range(k))
    ltr, inner = "TG" + dna(396) + "CA", dna(1500)
    g, els = dna(1000), []
    for i in range(n):
        s = mutate(ltr, d, rng) + mutate(inner, d, rng) + mutate(ltr, d, rng)
        strand = "+-"[i % 2]
        a = len(g)
        g += (s if strand == "+" else revcomp(s)) + dna(1000)
        w = wrong(i)
        els.append(Element("c", a - w, a + 2300 + w, 400 + 2 * w, 400 + 2 * w, strand, "fam1", "LTR/Copia/Ale", .05))
    p = tmp_path / "g.fa"
    p.write_text(">c\n" + g + "\n")
    pysam.faidx(str(p))
    return str(p), els, ltr, inner


def same(a, b):
    return len(a) == len(b) and sum(x == y for x, y in zip(a, b)) > .85 * len(a)


def test_ends_learned_although_every_copy_is_annotated_too_long(tmp_path):
    g, els, ltr, inner = make(tmp_path, lambda i: 12 + i)
    r = _learn((g, "r0", els))
    assert r.ends == "learned" and abs(len(r.seq) - 400) <= 2 and same(r.seq[:100], ltr[:100])


def test_right_ends_stay(tmp_path):
    g, els, ltr, inner = make(tmp_path, lambda i: 0)
    r = _learn((g, "r0", els))
    assert r.ends == "learned" and (r.shift5, r.shift3) == (0, 0) and same(r.edge5, inner[:150]) and same(r.edge3, inner[-150:])


def test_two_copies_keep_annotation_and_borrow_from_a_relative(tmp_path):
    g, els, ltr, inner = make(tmp_path, lambda i: 90 if i == 0 else 0)
    r = _learn((g, "r0", els[:1]))
    assert r.ends == "annotated" and len(r.seq) == 580
    r = _borrow((g, r, [ltr]))
    assert r.ends == "borrowed" and len(r.seq) == 400 and same(r.seq, ltr)


def test_cut_gives_ltr_and_internal_edges_on_both_strands(tmp_path):
    import ltr_solo.io as io
    g, els, ltr, inner = make(tmp_path, lambda i: 0, d=0.0)
    for e in els[:2]:
        r = Rep("x", "", "f", "c", 1)
        _cut(io.open_fasta(g), e, r)
        assert (r.seq, r.edge5, r.edge3) == (ltr, inner[:150], inner[-150:])


def test_consensus_is_closer_to_the_ancestor_than_any_copy(tmp_path):
    g, els, ltr, inner = make(tmp_path, lambda i: 0, n=15, d=0.08)
    r = _learn((g, "r0", els))
    assert r.ends == "learned" and abs(len(r.seq) - 400) <= 2
    assert edlib.align(r.seq, ltr)["editDistance"] < 8           # each copy differs at ~32


def test_consensus_follows_a_majority_indel():
    from ltr_solo.library import consensus
    rng = random.Random(1)
    s = "".join(rng.choice("ACGT") for _ in range(200))
    plus = s[:90] + "GATTACA" + s[90:]
    assert consensus(s, [s] + [plus] * 5) == plus
    assert consensus(plus, [plus] + [s] * 5) == s


def test_ends_hold_over_many_families(tmp_path):
    off = []
    for seed in range(25):
        g, els, ltr, inner = make(tmp_path, lambda i: 0, n=8, d=0.07, seed=seed)
        r = _learn((g, "r0", els))
        off += [abs(r.shift5), abs(r.shift3)]
    assert sorted(off)[len(off) // 2] == 0 and sum(x <= 2 for x in off) >= .9 * len(off)


def test_copies_of_a_longer_repeat_show_shared_flanks(tmp_path):
    g, els, ltr, inner = make(tmp_path, lambda i: 0, d=0.03)
    # annotate 100 bp too little at each end: what lies beside the 'LTR' is the same in every copy
    for e in els:
        e.start, e.end, e.l5, e.l3 = e.start + 100, e.end - 100, 200, 200
    r = _learn((g, "r0", els))
    assert r.ends == "annotated" and r.shared_flank > .9


def test_satellite_arrays_are_not_ltrs():
    from ltr_solo.library import is_array
    rng = random.Random(2)
    unit = "".join(rng.choice("ACGT") for _ in range(155))
    array = mutate(unit * 20, .05, rng)
    assert is_array(array) and not is_array("".join(rng.choice("ACGT") for _ in range(3000)))
    assert not is_array(unit * 2 + "".join(rng.choice("ACGT") for _ in range(900)))     # a short repeat inside an LTR is fine
