import importlib.util
import os

import pytest

_spec = importlib.util.spec_from_file_location("score_printe", os.path.join(os.path.dirname(__file__), "..", "benchmarks", "score_printe.py"))
score_printe = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(score_printe)


def test_age_accuracy_says_how_often_the_reported_range_holds_the_true_age():
    # (estimate, range low, range high, true age)
    pairs = [(0.02, 0.01, 0.04, 0.03), (0.02, 0.01, 0.04, 0.05), (0.005, 0.004, 0.008, 0.012), (0.2, 0.15, 0.3, 0.1)]
    a = score_printe.age_accuracy(pairs)
    assert a["n"] == 4
    assert a["median_ratio"] == pytest.approx((0.005 / 0.012 + 0.02 / 0.03) / 2)
    assert a["within_2fold"] == 0.5             # 0.67 and 2.0 are; 0.4 and 0.42 are not
    assert a["inside"] == 0.25                  # only the first true age lies in its range
    assert a["inside_young"] == (0.0, 1)        # one estimate below 0.01, its range misses


def test_a_true_age_of_zero_counts_for_the_range_but_has_no_ratio():
    a = score_printe.age_accuracy([(0.02, 0.01, 0.04, 0.03), (0.0, 0.0, 0.001, 0.0), (0.002, 0.001, 0.004, 0.0)])
    assert a["n"] == 3
    assert a["median_ratio"] == pytest.approx(0.02 / 0.03) and a["within_2fold"] == 1.0     # of the one true age above zero
    assert a["inside"] == pytest.approx(2 / 3)
    assert a["inside_young"] == (0.5, 2)


def test_ages_are_scored_from_the_tables(tmp_path, capsys):
    # truth: 0-based half-open; calls: 1-based closed. The first solo-LTR is 9 bp long, so that a call read without
    # the conversion overlaps it by 8 of 9 bp and is no longer a right call.
    (tmp_path / "truth.tsv").write_text("chrom\tstart\tend\tkind\tn_pieces\tpieces\tage_k2p_true\n"
                                        "c\t100\t109\tsolo\t1\t100-109\t0.03\n"
                                        "c\t1000\t1200\tsolo\t1\t1000-1200\t0.05\n"
                                        "c\t2000\t2200\tsolo\t1\t2000-2200\t0.04\n"
                                        "c\t3000\t3200\tsolo\t1\t3000-3200\t0.0\n"       # inserted in the last step
                                        "c\t4000\t4200\tsolo\t1\t4000-4200\t\n"          # older than the simulated time
                                        "c\t6000\t6200\tsolo\t1\t6000-6200\t0.02\n")
    (tmp_path / "solo.tsv").write_text("chrom\tstart\tend\tconfidence\tprobability\tage\tage_low\tage_high\n"
                                       "c\t101\t109\thigh\t0.99\t0.0200\t0.0100\t0.0400\n"
                                       "c\t1001\t1200\tmedium\t0.70\tNA\tNA\tNA\n"
                                       "c\t2001\t2200\thigh\t0.99\t0.0300\tNA\tNA\n"        # too few test elements: no range
                                       "c\t3001\t3200\thigh\t0.99\t0.0000\t0.0000\t0.0010\n"
                                       "c\t4001\t4200\thigh\t0.99\t0.0900\t0.0500\t0.2000\n"
                                       "c\t5001\t5200\thigh\t0.99\t0.0300\t0.0200\t0.0500\n"  # no solo-LTR there
                                       "c\t6001\t6200\tlow\t0.30\t0.2000\t0.1000\t0.4000\n")  # not a call
    import sys
    argv, sys.argv = sys.argv, ["score_printe.py", str(tmp_path / "solo.tsv"), str(tmp_path / "truth.tsv")]
    try:
        score_printe.main()
    finally:
        sys.argv = argv
    line = [x for x in capsys.readouterr().out.splitlines() if x.startswith("ages")][0]
    assert "2 right calls with an age and a known true age (1 more: true age not known)" in line
    assert "estimate / true median 0.67, within 2-fold 1.000, true age inside the reported range 1.000" in line
    assert "(estimates below 0.01: 1.000 of 1)" in line
