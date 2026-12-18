import random
import shutil

import pysam
import pytest

from ltr_solo.date import Age, date, error_range, estimate, k2p, same_site
from ltr_solo.io import Element, revcomp


def mutate(s, d, rng):
    return "".join(rng.choice("ACGT".replace(b, "")) if rng.random() < d else b for b in s)


def test_k2p():
    assert k2p(0, 0, 100) == 0 and abs(k2p(5, 5, 1000) - 0.01007) < 1e-4 and k2p(0, 0, 0) != k2p(0, 0, 0)


def test_private_substitutions_only():
    rng = random.Random(1)
    src = "".join(rng.choice("ACGT") for _ in range(400))
    shared = mutate(src, .05, rng)                      # a subfamily: these differences are not the copy's own
    q = list(shared)
    for i in (10, 150, 300):
        q[i] = "ACGT"[("ACGT".index(q[i]) + 1) % 4]
    q = "".join(q)
    a = estimate(q, [(0, q, shared)] * 3 + [(0, q, src)] * 5)
    assert a.neighbors == 8 and a.sites == 400 and abs(a.age - 2 * 3 / 400) < 2e-3 and abs(a.nearest - 3 / 400) < 1e-3
    assert estimate(q, [(0, q, src)] * 2) is None       # too few relatives to say


@pytest.mark.skipif(not shutil.which("blastn"), reason="needs blastn")
def test_ages_of_solos_follow_truth_and_the_check_measures_the_error(tmp_path):
    rng = random.Random(7)
    dna = lambda k: "".join(rng.choice("ACGT") for _ in range(k))
    src, inner = dna(800), dna(1500)
    g, els, calls, truth = dna(500), [], [], []
    for i in range(60):                                 # intact elements of ages 0.01-0.08 (LTR-pair divergence)
        k = rng.uniform(.01, .08)
        l5, l3 = mutate(src, k / 2, rng), mutate(src, k / 2, rng)
        a = len(g)
        g += l5 + inner + l3 + dna(300)
        els.append(Element("c", a, a + 3100, 800, 800, "+", "fam1", "LTR/Copia/Ale", k))
    for k in (.01, .04, .10):
        for _ in range(8):
            a = len(g)
            g += mutate(src, k / 2, rng) + dna(300)
            calls.append(("c", a, a + 800))
            truth.append(k)
    p = tmp_path / "g.fa"
    p.write_text(">c\n" + g + "\n")
    pysam.faidx(str(p))
    ages, check = date(str(p), els, calls, str(tmp_path / "w"), (shutil.which("blastn"), shutil.which("makeblastdb")), 4)
    assert all(a is not None for a in ages)
    young, old = [a.neighbors for a, k in zip(ages, truth) if k == .01], [a.neighbors for a, k in zip(ages, truth) if k == .10]
    assert min(young) > max(old) >= 3                   # distant relatives: fewer are used
    mean = lambda k: sum(a.age for a, t in zip(ages, truth) if t == k) / 8
    assert abs(mean(.01) - .01) < .005 and abs(mean(.04) - .04) < .012 and abs(mean(.10) - .10) < .025
    assert len(check) == 60
    lo, mid, hi = error_range(check)
    assert lo < mid < hi and .7 < mid < 1.3
    assert error_range(check[:5]) is None


def test_same_site_tells_a_duplicated_insertion_from_another_insertion():
    rng = random.Random(3)
    dna = lambda k: "".join(rng.choice("ACGT") for _ in range(k))
    a = (dna(50), dna(50))
    b = (mutate(a[0], .05, rng), mutate(a[1], .05, rng))
    assert same_site(a, b, False) and not same_site(a, b, True)
    assert same_site(a, (revcomp(b[1]), revcomp(b[0])), True)
    assert not same_site(a, (b[0], dna(50)), False)             # one shared flank is not enough
    assert not same_site((a[0][:30], a[1]), b, False)           # at a sequence end: cannot tell


@pytest.mark.skipif(not shutil.which("blastn"), reason="needs blastn")
def test_a_duplicated_copy_of_the_same_insertion_does_not_make_a_solo_look_young(tmp_path):
    rng = random.Random(11)
    dna = lambda k: "".join(rng.choice("ACGT") for _ in range(k))
    src, inner = dna(800), dna(1500)
    g, els = dna(500), []
    for i in range(30):
        l5, l3 = mutate(src, .02, rng), mutate(src, .02, rng)
        a = len(g)
        g += l5 + inner + l3 + dna(300)
        els.append(Element("c", a, a + 3100, 800, 800, "+", "fam1", "LTR/Copia/Ale", .04))
    old = mutate(src, .05, rng)                         # an insertion of age 0.10, then its region was duplicated:
    left, right = dna(300), dna(300)
    a = len(g)
    g += left + old + inner + old + right               # one copy stays intact (its LTRs kept alike here on purpose)
    els.append(Element("c", a + 300, a + 3400, 800, 800, "+", "fam1", "LTR/Copia/Ale", .10))
    b = len(g)
    g += left + mutate(old, .002, rng) + right + dna(300)   # the other became a solo-LTR
    p = tmp_path / "g.fa"
    p.write_text(">c\n" + g + "\n")
    pysam.faidx(str(p))
    ages, _ = date(str(p), els, [("c", b + 300, b + 1100)], str(tmp_path / "w"), (shutil.which("blastn"), shutil.which("makeblastdb")), 2)
    assert .06 < ages[0].age < .15                      # 0.10, not the 0.004 since the duplication
