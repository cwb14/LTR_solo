import numpy as np

from ltr_solo.model import fit, tier, yardstick

REAL, CHANCE = [.65, .15, .20], [.04, .15, .81]


def draw(rng, p, n):
    return list(rng.choice([0, 1, 9], size=n, p=p))


def setup(seed=1):
    rng = np.random.default_rng(seed)
    ys = yardstick([(0.01, m) for m in draw(rng, REAL, 2000)], draw(rng, CHANCE, 5000))
    return rng, ys


def test_false_family_is_rejected_and_real_family_keeps_copies_without_tsd():
    rng, ys = setup()
    mms = draw(rng, REAL, 300) + draw(rng, CHANCE, 3000)
    prob, fam, _, _ = fit(["good"] * 300 + ["junk"] * 3000, [True] * 300 + [False] * 3000, [.01] * 3300, mms, ys)
    assert fam["good"][1] > .9 and fam["junk"][1] < .05
    no_tsd = np.array(mms) == 9
    assert prob[:300][no_tsd[:300]].min() > .5          # a real family's copies without a TSD stay
    assert (prob[300:] >= .5).mean() < .06              # junk copies with a lucky TSD stay few


def test_probabilities_match_the_truth_in_mixed_families():
    rng, ys = setup(2)
    F, C, M, T = [], [], [], []
    for f in range(120):
        share = rng.uniform()
        for _ in range(40):
            real = rng.random() < share
            F.append(str(f)); C.append(True); T.append(real)
            M += draw(rng, REAL if real else CHANCE, 1)
    prob, _, _, _ = fit(F, C, [.01] * len(F), M, ys)
    T = np.array(T)
    for lo, hi in ((0, .3), (.3, .7), (.7, .9), (.9, 1.01)):
        i = (prob >= lo) & (prob < hi)
        assert abs(prob[i].mean() - T[i].mean()) < .08


def test_old_elements_never_regain_their_tsd():
    _, ys = setup()
    assert (np.diff(ys.real[:, 0]) <= 1e-9).all()


def test_no_candidates():
    _, ys = setup()
    prob, fam, _, tiers = fit([], [], [], [], ys)
    assert len(prob) == 0 and fam == {} and tiers == []


def test_tiers():
    assert [tier(p) for p in (.95, .7, .2)] == ["high", "medium", "low"]


def test_a_family_on_a_threshold_does_not_carry_its_copies_across_it():
    """Copies without a TSD in a family whose share puts them at about 0.5: the single best estimate calls them medium or
    low by a hair, so a few copies more or less flip them all. Resampled tiers leave them low both times; a family whose
    copies nearly all carry a TSD keeps its copies without one."""
    rng, ys = setup(3)
    n = 400
    mixed = [0] * 211 + [1] * 60 + [9] * 129            # four fifths real: a copy without a TSD is then real with probability 0.5
    good = draw(rng, REAL, n)
    out = []
    for extra in (0, 6):                                # six more copies with a TSD
        mms = mixed + [0] * extra + good
        fams = ["mixed"] * (len(mixed) + extra) + ["good"] * n
        prob, _, _, tiers = fit(fams, [True] * len(fams), [.01] * len(fams), mms, ys)
        _, _, _, point = fit(fams, [True] * len(fams), [.01] * len(fams), mms, ys, resamples=0)
        i = [k for k, (f, m) in enumerate(zip(fams, mms)) if f == "mixed" and m == 9]
        j = [k for k, (f, m) in enumerate(zip(fams, mms)) if f == "good" and m == 9]
        out.append(({tiers[k] for k in i}, {point[k] for k in i}, {tiers[k] for k in j}, float(prob[i[0]])))
    assert abs(out[0][3] - .5) < .08 and abs(out[1][3] - .5) < .08          # the fixture sits on the threshold
    assert out[0][0] == out[1][0] == {"low"}
    assert out[0][2] == out[1][2] and "low" not in out[0][2]


def test_the_same_input_gives_the_same_tiers():
    rng, ys = setup(4)
    mms = draw(rng, REAL, 200) + draw(rng, CHANCE, 200)
    a = fit(["a"] * 200 + ["b"] * 200, [True] * 400, [.03] * 400, mms, ys)
    b = fit(["a"] * 200 + ["b"] * 200, [True] * 400, [.03] * 400, mms, ys)
    assert a[3] == b[3] and (a[0] == b[0]).all()
