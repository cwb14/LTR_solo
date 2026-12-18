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
    prob, fam, _ = fit(["good"] * 300 + ["junk"] * 3000, [True] * 300 + [False] * 3000, [.01] * 3300, mms, ys)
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
    prob, _, _ = fit(F, C, [.01] * len(F), M, ys)
    T = np.array(T)
    for lo, hi in ((0, .3), (.3, .7), (.7, .9), (.9, 1.01)):
        i = (prob >= lo) & (prob < hi)
        assert abs(prob[i].mean() - T[i].mean()) < .08


def test_old_elements_never_regain_their_tsd():
    _, ys = setup()
    assert (np.diff(ys.real[:, 0]) <= 1e-9).all()


def test_no_candidates():
    _, ys = setup()
    prob, fam, _ = fit([], [], [], [], ys)
    assert len(prob) == 0 and fam == {}


def test_tiers():
    assert [tier(p) for p in (.95, .7, .2)] == ["high", "medium", "low"]
