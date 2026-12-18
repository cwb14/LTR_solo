import random

from ltr_solo.evidence import Hit, chain, find_tsd, judge, resolve
from ltr_solo.io import revcomp

rng = random.Random(3)


def dna(n):
    return "".join(rng.choice("ACGT") for _ in range(n))


LTR = "TG" + dna(396) + "CA"


def genome(ins, left=dna(500), right=dna(500), tsd="ACGTC"):
    return left + tsd + ins + tsd + right


def hit(a, b, strand="+", q0=0, q1=400, score=700.0, rep="r0"):
    return Hit(rep, a, b, strand, q0, q1, 400, 0.95, score)


def test_solo_both_strands_exact_ends_and_tsd():
    for strand, ins in (("+", LTR), ("-", revcomp(LTR))):
        g = genome(ins)
        # the search lost 6 bp at each end
        x, = judge("c", g, [hit(511, 899, strand, 6, 394)], [], {"r0": LTR}, [], [])
        assert (x.start, x.end) == (505, 905)
        assert x.complete and x.tsd == "ACGTC" and x.tsd_mm == 0 and x.motif == "tg..ca" and x.inner == "."


def test_internal_sequence_beside_marks_truncated_copy():
    inner = dna(150)
    for strand in "+-":
        body = LTR + inner
        g = genome(body if strand == "+" else revcomp(body))
        a, b = (505, 905) if strand == "+" else (655, 1055)
        e = Hit("r0_a", b if strand == "+" else a - 150, b + 150 if strand == "+" else a, strand, 0, 150, 150, 1.0, 300)
        x, = judge("c", g, [hit(a, b, strand)], [e], {"r0": LTR}, [], [])
        assert x.inner == "5"


def test_internal_sequence_of_an_unrelated_element_does_not_count():
    g = genome(LTR + dna(150))
    e = Hit("r9_a", 905, 1055, "+", 0, 150, 150, 1.0, 300)
    x, = judge("c", g, [hit(505, 905)], [e], {"r0": LTR}, [], [])
    assert x.inner == "."


def test_internal_sequence_is_placed_by_the_ends_of_its_own_library_entry():
    # the best match (r0) is 60 bp shorter than this copy's LTR; r1 has the full LTR, and its internal sequence follows
    longer = LTR + dna(60)
    g = genome(longer + dna(150))
    full = Hit("r1", 505, 965, "+", 0, 460, 460, 0.95, 600.0)
    e = Hit("r1_a", 965, 1115, "+", 0, 150, 150, 1.0, 300)
    x, = judge("c", g, [hit(505, 905), full], [e], {"r0": LTR, "r1": longer}, [], [])
    assert (x.rep, x.end, x.inner) == ("r0", 905, "5")


def test_internal_sequence_at_the_placed_end_counts_when_its_entry_matched_only_part_of_the_ltr():
    # r1's LTR match stops early and points 55 bp past the real end, yet r1's internal sequence starts right at the end
    longer = LTR[:300] + dna(160)
    g = genome(LTR + dna(150))
    part = Hit("r1", 505, 805, "+", 0, 300, 460, 0.95, 400.0)
    e = Hit("r1_a", 905, 1055, "+", 0, 150, 150, 1.0, 300)
    x, = judge("c", g, [hit(505, 905), part], [e], {"r0": LTR, "r1": longer}, [], [])
    assert (x.rep, x.inner) == ("r0", "5")


def test_internal_sequence_counts_when_its_first_bases_did_not_align():
    for strand in "+-":
        body = LTR + dna(150)
        g = genome(body if strand == "+" else revcomp(body))
        a, b = (505, 905) if strand == "+" else (655, 1055)
        e = Hit("r0_a", b + 40 if strand == "+" else a - 150, b + 150 if strand == "+" else a - 40, strand, 40, 150, 150, 1.0, 220)
        x, = judge("c", g, [hit(a, b, strand)], [e], {"r0": LTR}, [], [])
        assert x.inner == "5"


def test_internal_sequence_before_a_3prime_ltr_both_strands():
    for strand in "+-":
        body = dna(150) + LTR
        g = genome(body if strand == "+" else revcomp(body))
        a, b = (655, 1055) if strand == "+" else (505, 905)
        e = Hit("r0_z", a - 150 if strand == "+" else b, a if strand == "+" else b + 150, strand, 0, 150, 150, 1.0, 300)
        x, = judge("c", g, [hit(a, b, strand)], [e], {"r0": LTR}, [], [])
        assert x.inner == "3"


def test_library_entry_that_is_a_piece_of_the_ltr_is_not_internal_sequence():
    # r2's "LTR" is the first 250 bp of this LTR, so its "internal sequence" is the rest of the LTR: nothing runs past it
    g = genome(LTR)
    piece = Hit("r2", 505, 755, "+", 0, 250, 250, 0.95, 400.0)
    e = Hit("r2_a", 755, 905, "+", 0, 150, 150, 1.0, 300)
    x, = judge("c", g, [hit(505, 905), piece], [e], {"r0": LTR, "r2": LTR[:250]}, [], [])
    assert (x.rep, x.inner) == ("r0", ".")


def test_internal_sequence_away_from_the_junction_does_not_count():
    g = genome(LTR + dna(300))
    e = Hit("r0_a", 965, 1115, "+", 0, 150, 150, 1.0, 300)
    x, = judge("c", g, [hit(505, 905)], [e], {"r0": LTR}, [], [])
    assert x.inner == "."


def test_known_ltr_is_skipped_and_internal_host_is_named():
    g = genome(LTR)
    assert judge("c", g, [hit(505, 905)], [], {"r0": LTR}, [(500, 910, 0)], []) == []
    x, = judge("c", g, [hit(505, 905)], [], {"r0": LTR}, [], [(100, 1200, 7)])
    assert x.where == "in_internal" and x.host == 7


def test_half_an_ltr_is_not_complete():
    g = genome(LTR[:200])
    x, = judge("c", g, [hit(505, 705, "+", 0, 200)], [], {"r0": LTR}, [], [])
    assert not x.complete


def test_chain_joins_pieces_split_by_an_indel():
    for strand, qs in (("+", ((0, 200), (200, 400))), ("-", ((200, 400), (0, 200)))):
        h, = chain([Hit("r0", 100, 300, strand, *qs[0], 400, .9, 300), Hit("r0", 350, 550, strand, *qs[1], 400, .9, 300)])
        assert (h.start, h.end, h.q0, h.q1) == (100, 550, 0, 400)
    assert len(chain([hit(100, 500), hit(520, 920)])) == 2      # two full copies in tandem stay two


def test_resolve_keeps_best_hit_per_place():
    assert len(resolve([hit(100, 500), hit(105, 495, score=500, rep="r1"), hit(2000, 2400)])) == 2


def test_tsd_chance_is_low():
    g = dna(400000)
    n = sum(find_tsd(g, i, i + 300, 1)[0] == 0 for i in range(100, 390000, 130))
    assert n / 3000 < 0.06


def test_tandem_unit_is_flagged_and_lone_ltr_is_not():
    from ltr_solo.evidence import in_array
    rng = random.Random(8)
    dna = lambda k: "".join(rng.choice("ACGT") for _ in range(k))
    u, L, R = dna(155), dna(500), dna(500)
    array, lone = L + u * 6 + R, L + u + R
    assert all(in_array(array, 500 + 155 * i, 655 + 155 * i, u) for i in range(6))     # first and last unit too
    assert not in_array(lone, 500, 655, u)


def test_tsd_is_the_ltr_kind_only():
    rng = random.Random(4)
    dna = lambda k: "".join(rng.choice("ACGT") for _ in range(k))

    def rate(n, mm):
        """Share of 300 random sites with an n-bp duplication that show as a TSD with <= mm mismatches."""
        k = 0
        for _ in range(300):
            dup, body = dna(n), "TG" + dna(96) + "CA"
            g = dna(50) + dup + body + dup + dna(50)
            k += find_tsd(g, 50 + n, 150 + n, 1)[0] <= mm
        return k / 300

    assert rate(5, 0) == 1
    assert rate(4, 1) == 1 and rate(6, 1) == 1          # 4- and 6-bp duplications still show
    assert rate(8, 0) < .1 and rate(9, 0) < .1          # hAT, Mutator
    assert rate(2, 0) < .1 and rate(3, 0) < .3          # Stowaway; Tourist, CACTA: by luck only
    g = dna(300) + "ACGTC" + "TG" + dna(296) + "CA" + "ACTTC" + dna(300)
    assert find_tsd(g, 305, 605, 1) == (1, "ACGTC")


def test_regions_cut_only_in_hit_free_gaps():
    from ltr_solo.evidence import regions
    hs = [hit(i * 100, i * 100 + 150) for i in range(50)] + [hit(10_000 + i * 100, 10_150 + i * 100) for i in range(50)]
    r = list(regions(hs, size=10))
    assert [(a, b, len(v)) for a, b, v in r] == [(0, 5050, 50), (10_000, 15_050, 50)] and list(regions([])) == []


def test_an_ltr_cut_by_the_start_of_a_sequence_is_not_complete_and_keeps_start_before_end():
    from ltr_solo.evidence import place_ends
    full = "TG" + dna(1996) + "CA"
    seq = full[150:] + dna(3000) + full + dna(500)          # the first copy lost 150 bp to the start of the contig
    a, b, ok = place_ends(seq, Hit("r0", 0, 1850, "+", 150, 2000, 2000, 1.0, 3000.0), full)
    assert (a, b, ok) == (0, 1850, False)


def test_no_tsd_is_called_where_the_sequence_starts_at_the_ltr():
    g = LTR + "ACGTC" + dna(600)
    assert find_tsd(g, 0, 400, 1) == (9, ".")
    assert find_tsd(g, 0, 400, 0) == (9, ".")
