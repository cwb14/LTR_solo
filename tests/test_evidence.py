import random

from ltr_solo.evidence import Hit, Locus, calibrate, chain, find_tsd, judge, resolve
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


class _Fa:
    """One sequence, in the shape calibrate() reads."""

    def __init__(self, seq):
        self.seq = seq

    def get_reference_length(self, name):
        return len(self.seq)

    def fetch(self, name, start, end):
        return self.seq[start:end]


LEN = {"r0": 300}


def _copies(n, tsd_len=5, same_word=False, seed=5):
    """n insertions of one 300-bp LTR, both strands, each with its own duplication; returns sequence and true (start, end, strand)."""
    rng = random.Random(seed)
    rnd = lambda k: "".join(rng.choice("ACGT") for _ in range(k))
    ltr = "TG" + rnd(296) + "CA"
    word = rnd(tsd_len)
    seq, sites = "", []
    for i in range(n):
        t = word if same_word else rnd(tsd_len)
        while len(set(t)) == 1:
            t = rnd(tsd_len)
        strand = "+-"[i % 2]
        seq += rnd(400) + t
        sites.append((len(seq), len(seq) + 300, strand))
        seq += (ltr if strand == "+" else revcomp(ltr)) + t
    return seq + rnd(400), sites


def _loci(sites, e5, e3):
    """The copies as a library LTR that is e5 bp short at its 5' end and e3 bp short at its 3' end would place them."""
    out = []
    for a, b, s in sites:
        da, db = (e5, e3) if s == "+" else (e3, e5)
        out.append(Locus("c", a + da, b - db, s, "r0", .95, 500.0, True))
    return out


def test_library_ends_move_to_where_the_insertions_are_duplicated():
    seq, sites = _copies(30)
    loci = _loci(sites, 4, 3)
    assert calibrate(loci, _Fa(seq), LEN) == {"r0": (4, 3)}
    assert [(x.start, x.end) for x in loci] == [(a, b) for a, b, _ in sites]
    assert all(x.tsd_mm == 0 and x.motif == "tg..ca" for x in loci)
    right = _loci(sites, 0, 0)
    assert calibrate(right, _Fa(seq), LEN) == {} and [(x.start, x.end) for x in right] == [(a, b) for a, b, _ in sites]


def test_library_ends_stay_without_enough_or_the_right_kind_of_evidence():
    seq, sites = _copies(4)
    assert calibrate(_loci(sites, 4, 3), _Fa(seq), LEN) == {}                # four copies cannot move an end
    seq, sites = _copies(30, same_word=True)
    assert calibrate(_loci(sites, 4, 3), _Fa(seq), LEN) == {}                # one word everywhere: part of the repeat, not a TSD
    seq, sites = _copies(30, tsd_len=9)
    assert calibrate(_loci(sites, 4, 3), _Fa(seq), LEN) == {}                # 9-bp duplications: another kind of transposon
    seq, sites = _copies(30)
    flagged = _loci(sites, 4, 3)
    for x in flagged:
        x.inner = "t"
    assert calibrate(flagged, _Fa(seq), LEN) == {}                           # units of a tandem array say nothing


def test_a_word_of_the_ltr_near_both_ends_is_not_a_duplication():
    """Every copy carries the LTR's own word at the same place inside both ends; its mutated forms are different words,
    but far fewer than as many random target sites would show."""
    rng = random.Random(9)
    rnd = lambda k: "".join(rng.choice("ACGT") for _ in range(k))
    ltr = "TG" + rnd(7) + "ATCGGCA" + rnd(268) + "CTCGGCT" + rnd(7) + "CA"     # unlike bases around the word: 5 bp alike, no more
    seq, sites = "", []
    for i in range(150):
        x = list(ltr)
        if i % 4 == 0:                                          # the same mutation in both words keeps them alike
            k, b = rng.randrange(5), rng.choice("ACGT")
            x[10 + k] = x[285 + k] = b
        t, u = rnd(5), rnd(5)                                   # no target-site duplication
        seq += rnd(400) + t
        sites.append((len(seq), len(seq) + 300, "+"))
        seq += "".join(x) + u
    assert calibrate(_loci(sites, 0, 0), _Fa(seq + rnd(400)), LEN) == {}


def test_the_search_for_the_ends_grows_with_the_ltr():
    """An end 45 bp short is found for a library LTR of 600 bp (10% = 60 bp) and is out of reach for one of 300 bp."""
    seq, sites = _copies(40)
    assert calibrate(_loci(sites, 0, 45), _Fa(seq), {"r0": 600}) == {"r0": (0, 45)}
    assert calibrate(_loci(sites, 0, 45), _Fa(seq), {"r0": 300}) == {}


def test_longer_duplications_with_mutations_do_not_move_the_ends():
    """8- and 9-bp target sites of other transposons: a mutation leaves a 5- or 6-bp piece of some of them, which is no 5-bp TSD."""
    for k, (size, rate, n) in enumerate([(8, .05, 100), (8, .02, 300), (9, .05, 100), (8, .10, 50)] + [(8, .10, 100)] * 10):
        seq, sites = _copies(n, tsd_len=size, seed=20 + k)
        rng, s = random.Random(40 + k), list(seq)
        for a, b, _ in sites:
            for i in [*range(a - size, a), *range(b, b + size)]:
                if rng.random() < rate:
                    s[i] = rng.choice("ACGT")
        loci = _loci(sites, 0, 0)
        assert calibrate(loci, _Fa("".join(s)), LEN) == {}, (size, rate, n)


def test_many_copies_without_any_duplication_are_not_moved():
    seq, sites = _copies(1500, seed=8)
    rng, s = random.Random(9), list(seq)
    for a, b, _ in sites:
        s[a - 5:a] = rng.choices("ACGT", (3, 2, 2, 3), k=5)
    assert calibrate(_loci(sites, 0, 0), _Fa("".join(s)), LEN) == {}


def test_an_end_one_base_off_is_set_right_although_the_duplications_are_read_either_way():
    seq, sites = _copies(60, seed=12)
    loci = _loci(sites, 1, 0)
    assert calibrate(loci, _Fa(seq), LEN) == {"r0": (1, 0)}
    assert [(x.start, x.end) for x in loci] == [(a, b) for a, b, _ in sites]


def test_six_bp_duplications_set_the_ends_too():
    """Read as 5 bp they fit at two pairs of ends, 1 bp off at one side or the other."""
    seq, sites = _copies(100, tsd_len=6, seed=14)
    assert calibrate(_loci(sites, 4, 3), _Fa(seq), LEN)["r0"] in {(5, 3), (4, 4)}


def _word_near_both_ends(n, flanked=False, seed=30):
    """n copies of an LTR that holds the same 5-bp word 20 bp inside its 5' end and (outside the library LTR) 6 bp past its 3' end,
    both mutated over time: a duplication at (-20, 6) in many copies that is no target site."""
    rng = random.Random(seed)
    rnd = lambda k: "".join(rng.choice("ACGT") for _ in range(k))
    ltr = list("TG" + rnd(304) + "CA")
    ltr[15:20] = ltr[303:308] = "GTCCG"
    seq, sites = "", []
    for i in range(n):
        c = "".join(rng.choice("ACGT") if rng.random() < .15 else b for b in ltr)
        seq += rnd(300)
        s = "+-"[i % 2]
        a, b = (0, 297) if s == "+" else (11, 308)
        sites.append((len(seq) + a, len(seq) + b, s))
        seq += c if s == "+" else revcomp(c)
    return seq + rnd(300), sites


def test_a_mutated_word_of_the_ltr_near_both_ends_is_no_target_site():
    for n in (60, 400):
        seq, sites = _word_near_both_ends(n, seed=n)
        assert calibrate(_loci(sites, 0, 0), _Fa(seq), LEN) == {}, n


def test_insertions_copied_with_their_surroundings_count_once_and_still_set_the_ends():
    rng = random.Random(33)
    blocks, sites, seq = [], [], ""
    for k in range(40):
        s, v = _copies(1, seed=100)                         # the same LTR each time, at a site of its own
        a, b, _ = v[0]
        t, (u, w) = "".join(rng.choice("ACGT") for _ in range(5)), ("".join(rng.choice("ACGT") for _ in range(200)) for _ in "ab")
        blocks.append((u + t, s[a:b], t + w))
    for _ in range(4):
        for u, e, w in blocks:
            sites.append((len(seq) + len(u), len(seq) + len(u) + len(e), "+"))
            seq += "".join(x if rng.random() > .05 else rng.choice("ACGT") for x in u + e + w)
    assert calibrate(_loci(sites, 4, 3), _Fa(seq), LEN) == {"r0": (4, 3)}


def test_tail_probabilities():
    from ltr_solo.evidence import _binomial_tail, _poisson_tail
    assert abs(_poisson_tail(3, 1.0) - 0.0803) < 1e-4 and abs(_binomial_tail(8, 10) - 0.0547) < 1e-4
    assert abs(_poisson_tail(520, 499.9) - _poisson_tail(520, 500.1)) < .01 and _poisson_tail(10, 5000.0) == 1.0
    assert abs(_binomial_tail(520, 999) - _binomial_tail(520, 1000)) < .02


def _short_with_internal(short, solos=60, intact=60, seed=50):
    """A library LTR that is `short` bp short at its 3' end: solo-LTRs, and 5' LTRs of elements nobody annotated, internal
    sequence after them. The library's internal piece starts with the missing end of the LTR. Judged as in a run."""
    rng = random.Random(seed)
    rnd = lambda k: "".join(rng.choice("ACGT") for _ in range(k))
    ltr, internal = "TG" + rnd(1196) + "CA", rnd(400)
    seq, truth = rnd(500), []
    for i in range(solos + intact):
        t, solo, s = rnd(5), i % 2 == 0, "+-"[i // 2 % 2]
        while len(set(t)) == 1:
            t = rnd(5)
        e = ltr if solo else ltr + internal
        a = len(seq) + 5 + (0 if s == "+" or solo else len(internal))
        truth.append((a, a + 1200, s, solo))
        seq += t + (e if s == "+" else revcomp(e)) + (t if solo else rnd(5)) + rnd(500)
    lib = ltr[:1200 - short]
    hits, edges = [], []
    for a, b, s, solo in truth:
        a0, b0 = (a, b - short) if s == "+" else (a + short, b)
        hits.append(Hit("r0", a0, b0, s, 0, len(lib), len(lib), 1.0, 2.0 * len(lib)))
        n = short if solo else 150
        x = (b0, b0 + n) if s == "+" else (a0 - n, a0)
        edges.append(Hit("r0_a", *x, s, 0, n, 150, 1.0, 2.0 * n))
    return _Fa(seq), judge("c", seq, hits, edges, {"r0": lib}, [], []), truth, len(lib)


def test_a_short_library_ltr_is_found_out_although_its_own_end_looks_like_internal_sequence():
    fa, loci, truth, n = _short_with_internal(43)
    assert {x.inner for x in loci} == {"5"}                                 # every copy looks like the LTR of a whole element
    assert calibrate(loci, fa, {"r0": n}) == {"r0": (0, 43)}
    got = {(x.start, x.end): x.inner for x in loci}
    assert got == {(a, b): "." if solo else "5" for a, b, _, solo in truth}  # solo-LTRs are free, elements stay recognized


def test_the_flag_stays_where_the_internal_piece_is_too_short_to_tell():
    """150 bp of internal sequence are looked for; an end that moves by most of that leaves nothing to judge by."""
    fa, loci, truth, n = _short_with_internal(95)
    assert calibrate(loci, fa, {"r0": n}) == {"r0": (0, 95)}
    assert {x.inner for x in loci} == {"5"}


def test_ends_that_are_right_do_not_move_beside_internal_sequence():
    fa, loci, truth, n = _short_with_internal(0)
    assert calibrate(loci, fa, {"r0": n}) == {}
    assert [x.inner == "." for x in sorted(loci, key=lambda x: x.start)] == [solo for *_, solo in truth]


def test_an_end_moved_inward_marks_no_copy_that_had_no_internal_sequence():
    """A library LTR learned 35 bp into a flank all insertions share (a conserved target site): its copies are placed too
    long, the end moves in, and nothing beside them is internal sequence."""
    seq, sites = _copies(40)
    loci = _loci(sites, 0, -35)
    assert calibrate(loci, _Fa(seq), {"r0": 600}) == {"r0": (0, -35)}
    assert [(x.start, x.end) for x in loci] == [(a, b) for a, b, _ in sites]
    assert {x.inner for x in loci} == {"."}


def test_units_of_a_tandem_array_are_found_again_at_the_moved_ends():
    """A library LTR 45 bp short at its 3' end: units of a tandem array are not recognized at the short ends and carry
    the same false mark as the solo-LTRs. Once the end moves, the solo-LTRs are free and the units are units again."""
    rng = random.Random(8)
    rnd = lambda k: "".join(rng.choice("ACGT") for _ in range(k))
    ltr, short = "TG" + rnd(1196) + "CA", 45
    lib = ltr[:-short]
    seq, truth = rnd(500), []
    for i in range(60 + 6):
        s = "+-"[i % 2]
        if i < 60:
            t = rnd(5)
            a = len(seq) + 5
            truth.append((a, a + 1200, s, "solo"))
            seq += t + (ltr if s == "+" else revcomp(ltr)) + t + rnd(500)
        else:
            unit = ltr * 4
            a = len(seq)
            truth += [(a + 1200 * k, a + 1200 * (k + 1), s, "unit") for k in range(4)]
            seq += (unit if s == "+" else revcomp(unit)) + rnd(500)
    hits, edges = [], []
    for a, b, s, _ in truth:
        a0, b0 = (a, b - short) if s == "+" else (a + short, b)
        hits.append(Hit("r0", a0, b0, s, 0, len(lib), len(lib), 1.0, 2.0 * len(lib)))
        edges.append(Hit("r0_a", *((b0, b0 + short) if s == "+" else (a0 - short, a0)), s, 0, short, 150, 1.0, 2.0 * short))
    loci = judge("c", seq, hits, edges, {"r0": lib}, [], [])
    assert {x.inner for x in loci} == {"5"}
    assert calibrate(loci, _Fa(seq), {"r0": len(lib)}) == {"r0": (0, short)}
    kind = {(a, b): k for a, b, _, k in truth}
    assert {(kind.get((x.start, x.end)), x.inner) for x in loci} == {("solo", "."), ("unit", "t")}
