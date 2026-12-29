import importlib.util
import os

from ltr_solo.io import read_gff3, read_peel

_spec = importlib.util.spec_from_file_location("stability", os.path.join(os.path.dirname(__file__), "..", "benchmarks", "stability.py"))
stability = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(stability)


def test_leave_out_drops_whole_elements_from_ltr_peel_tables(tmp_path):
    t = tmp_path / "g_depth0_clean_ltr.tsv"
    rows = [f"c:{1000 * i + 1}-{1000 * i + 900}#LTR/Gypsy/Tekay\t100\t100\n" for i in range(10)]
    t.write_text("#seq_id\tltr5_len\tltr3_len\n" + "".join(rows))
    stability.leave_out(str(tmp_path / "g"), str(tmp_path / "r"), 0.2, 3)
    kept = read_peel(str(tmp_path / "r"))
    gone = [l.split() for l in open(tmp_path / "r.left_out.tsv")]
    assert len(kept) == 8 and len(gone) == 2
    assert {(e.start + 1, e.end) for e in kept} | {(int(a), int(b)) for _, a, b in gone} == {(1000 * i + 1, 1000 * i + 900) for i in range(10)}


def test_leave_out_drops_an_element_and_everything_below_it_from_a_gff3(tmp_path):
    lines = ["##gff-version 3\n"]
    for i in range(5):
        a = 1000 * i + 1
        lines += [f"c\tx\trepeat_region\t{a - 5}\t{a + 904}\t.\t+\t.\tID=rr{i}\n",
                  f"c\tx\tLTR_retrotransposon\t{a}\t{a + 899}\t.\t+\t.\tID=el{i};Parent=rr{i};Classification=LTR/Copia\n",
                  f"c\tx\tlong_terminal_repeat\t{a}\t{a + 99}\t.\t+\t.\tParent=el{i}\n",
                  f"c\tx\tlong_terminal_repeat\t{a + 800}\t{a + 899}\t.\t+\t.\tParent=el{i}\n"]
    (tmp_path / "g.gff3").write_text("".join(lines))
    stability.leave_out(str(tmp_path / "g.gff3"), str(tmp_path / "r.gff3"), 0.4, 1)
    kept = read_gff3(str(tmp_path / "r.gff3"))
    gone = [l.split() for l in open(tmp_path / "r.gff3.left_out.tsv")]
    assert len(kept) == 3 and len(gone) == 2
    assert not any(f"Parent=el{int(a) // 1000}\n" in l for _, a, _ in gone for l in open(tmp_path / "r.gff3"))


def _run(d, rows):
    d.mkdir()
    head = "chrom\tstart\tend\tconfidence\tprobability\tevent\n"
    (d / "solo.tsv").write_text(head + "".join("\t".join(map(str, r)) + "\n" for r in rows))
    return str(d)


def test_compare_counts_only_changes_beyond_a_threshold_flip(tmp_path):
    full = _run(tmp_path / "a", [("c", 101, 400, "high", .99, 1), ("c", 1001, 1300, "medium", .6, 2),
                                 ("c", 2001, 2300, "high", .95, 3), ("c", 3001, 3300, "copy", .95, 3),
                                 ("c", 4001, 4300, "medium", .52, 4), ("c", 5001, 5300, "high", .97, 5)])
    other = _run(tmp_path / "b", [("c", 101, 400, "high", .99, 1),          # the same
                                  ("c", 1001, 1300, "high", .95, 2),        # medium -> high, probability +0.35
                                  ("c", 2001, 2300, "high", .95, 3), ("c", 3001, 3300, "copy", .95, 3),
                                  ("c", 4001, 4300, "low", .49, 4),         # a flip across 0.5
                                  ("c", 6001, 6300, "medium", .7, 6)])      # new; 5001-5300 is in a left-out element
    (tmp_path / "out.tsv").write_text("c\t5001\t5300\n")
    n = stability.compare(full, other, str(tmp_path / "out.tsv"))
    assert n["calls"] == 5 and n["lost"] == 1 and n["gained"] == 1 and n["other tier"] == 1
    assert n["lost, beyond a flip"] + n["gained, beyond a flip"] + n["other tier, beyond a flip"] == 2
