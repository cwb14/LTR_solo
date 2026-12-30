import pysam

from ltr_solo.evidence import Locus
from ltr_solo.library import Rep
from ltr_solo.io import Element
from ltr_solo.pipeline import Result
from ltr_solo.report import rows, write


def test_copies_follow_their_insertion_into_the_gff3_and_fasta(tmp_path):
    fa = tmp_path / "g.fa"
    fa.write_text(">c\n" + "ACGTTGCA" * 500 + "\n")
    pysam.faidx(str(fa))
    rep = Rep(id="r0", family="f0", cls="LTR/Copia/Ale", seq="ACGT" * 50, n=3, source=Element("c", 3000, 3900, 200, 200))
    at = [100, 500, 900, 1300, 1700]
    calls = [Locus("c", a, a + 200, "+", "r0", .95, 300.0, True) for a in at]
    event, tiers = [0, 0, 1, 1, 2], ["high", "high", "low", "low", "medium"]
    r = Result(calls, calls, [.95, .95, .2, .2, .6], event, {"r0": rep}, {"f0": (3, .5)}, {}, [], [], {}, tiers, {})
    rs = rows(r)
    assert [w.label for w in rs] == ["high", "copy", "low", "copy", "medium"]
    write(str(tmp_path), str(fa), r, rs, [])
    gff = [l.split("\t") for l in open(tmp_path / "solo.gff3") if not l.startswith("#")]
    assert [int(g[3]) - 1 for g in gff] == [100, 500, 1700]         # GFF3 1-based closed
    assert sum(l.startswith(">") for l in open(tmp_path / "solo.fa")) == 3
    assert sum(1 for _ in open(tmp_path / "solo.tsv")) == 6         # the table keeps every candidate


def test_an_insertion_is_counted_at_its_first_copy(tmp_path):
    """Whatever the others show: of many copies one has a TSD by chance."""
    rep = Rep(id="r0", family="f0", cls="LTR/Copia/Ale", seq="ACGT" * 50, n=3, source=Element("c", 3000, 3900, 200, 200))
    calls = [Locus("c", a, a + 200, "+", "r0", .95, 300.0, True) for a in (100, 500, 900)]
    r = Result(calls, calls, [.2, .97, .97], [0, 0, 0], {"r0": rep}, {"f0": (1, .5)}, {}, [], [], {}, ["low", "high", "high"], {})
    assert [w.label for w in rows(r)] == ["low", "copy", "copy"]


def table(path):
    with open(path) as fh:
        h = fh.readline().rstrip("\n").split("\t")
        return [dict(zip(h, l.rstrip("\n").split("\t"))) for l in fh]


OLD = ["chrom", "start", "end", "strand", "family", "class", "confidence", "probability", "identity", "tsd", "tsd_mismatches",
       "ends", "inside_element", "age", "age_low", "age_high", "nearest_relative", "relatives", "event", "copies"]


def written(tmp_path, moved=None, dropped=None, ages=None, check=()):
    """Four families of three classifications. fA: an insertion with one copy (high) and a single one (medium);
    fB: a low-confidence candidate with one copy; fC: one high-confidence insertion; fD: no candidate.
    ages: row number -> age. Returns the summary text."""
    from ltr_solo.date import Age
    from ltr_solo.report import text
    fa = tmp_path / "g.fa"
    fa.write_text(">c\n" + "ACGTTGCA" * 500 + "\n")
    pysam.faidx(str(fa))
    el = Element("c", 3000, 3900, 200, 200)
    reps = {"r0": Rep(id="r0", family="fA", cls="LTR/Copia/Ale", seq="ACGT" * 50, n=3, source=el),
            "r1": Rep(id="r1", family="fA", cls="LTR/Copia/Ale", seq="ACGT" * 100, n=1, source=el),
            "r2": Rep(id="r2", family="fB", cls="LTR/Copia/Ale", seq="AACC" * 60, n=2, source=el),
            "r3": Rep(id="r3", family="fC", cls="LTR/Gypsy/CRM", seq="GGTT" * 75, n=2, source=el),
            "r4": Rep(id="r4", family="fD", cls="LTR/unknown/unknown", seq="CCAT" * 40, n=4, source=el)}
    at = [(100, "r0"), (500, "r0"), (900, "r2"), (1300, "r2"), (1700, "r1"), (2300, "r3")]
    calls = [Locus("c", a, a + 200, "+", rep, .95, 300.0, True) for a, rep in at]
    event, tiers, prob = [0, 0, 1, 1, 2, 3], ["high", "high", "low", "low", "medium", "high"], [.95, .95, .2, .2, .65, 1.0]
    r = Result(calls, calls, prob, event, reps, {"fA": (2, .9), "fB": (1, .2), "fC": (1, 1.0)}, dropped or {}, [], [], {}, tiers,
               moved or {})
    rs = rows(r)
    for k, v in (ages or {}).items():
        rs[k].age = Age(v, v, 3, 200)
    return text(write(str(tmp_path), str(fa), r, rs, list(check)), r)


def test_new_columns_come_after_all_the_others(tmp_path):
    written(tmp_path)
    with open(tmp_path / "solo.tsv") as fh:
        assert fh.readline().rstrip("\n").split("\t") == OLD + ["length", "copy_of", "id"]


def test_a_copy_names_the_confidence_of_the_candidate_it_copies(tmp_path):
    written(tmp_path)
    t = table(tmp_path / "solo.tsv")
    assert [r["confidence"] for r in t] == ["high", "copy", "low", "copy", "medium", "high"]
    assert [r["copy_of"] for r in t] == [".", "high", ".", "low", ".", "."]
    gff = [l.rstrip("\n").split("\t")[8] for l in open(tmp_path / "solo.gff3") if not l.startswith("#")]
    assert ["copy_of=high" in g for g in gff] == [False, True, False, False]       # the low candidate and its copy stay out


def test_one_id_names_a_candidate_in_the_table_the_gff3_and_the_fasta(tmp_path):
    written(tmp_path)
    t = table(tmp_path / "solo.tsv")
    assert [r["id"] for r in t] == [f"soloLTR{i:06d}" for i in range(1, 7)]
    by_start = {r["start"]: r["id"] for r in t}
    gff = [l.rstrip("\n").split("\t") for l in open(tmp_path / "solo.gff3") if not l.startswith("#")]
    assert [g[8].split(";")[0] for g in gff] == [f"ID={by_start[g[3]]}" for g in gff] and len(gff) == 4
    heads = [l.rstrip("\n") for l in open(tmp_path / "solo.fa") if l.startswith(">")]
    assert heads[0] == ">c:101-300(+) fA LTR/Copia/Ale high soloLTR000001"       # the id is the last word
    assert [h.split()[-1] for h in heads] == [by_start[g[3]] for g in gff]


def test_ids_stay_one_width_and_sort_in_row_order_in_a_table_of_any_size():
    from ltr_solo.report import _ids
    assert _ids(3) == ["soloLTR000001", "soloLTR000002", "soloLTR000003"]
    big = _ids(1_000_000)
    assert (big[0], big[-1]) == ("soloLTR0000001", "soloLTR1000000") and big == sorted(big)


def test_the_table_gives_the_length_of_each_candidate(tmp_path):
    written(tmp_path)
    assert [r["length"] for r in table(tmp_path / "solo.tsv")] == ["200"] * 6      # start and end are 1-based closed


def test_the_summary_says_whose_copies_they_are(tmp_path):
    txt = written(tmp_path)
    assert "2 copies, the same LTR again with the same DNA on both sides: 1 of 1 solo-LTR, 1 of low-confidence candidates" in txt


def summary(copies, supers):
    from ltr_solo.report import text
    s = {"n": {"high": 9, "medium": 1, "low": 4, "copy": 30}, "expected": {"high": .99, "medium": .8, "low": .2}, "copies": copies,
         "superfamilies": supers, "range": None, "checked": 0, "dated": 0, "within2": None}
    return text(s, Result([], [], [], [], {}, {}, {}, [], [], {}, [], {}))


def test_the_summary_gives_the_largest_group_when_several_solo_ltrs_have_copies():
    txt = summary((25, 3, 20), {})
    assert "30 copies, the same LTR again with the same DNA on both sides: 25 of 3 solo-LTRs (at most 20 of one), 5 of low-confidence candidates" in txt
    assert "per intact element" not in txt          # nothing to list: no line


def test_the_summary_says_so_when_no_solo_ltr_has_a_copy():
    assert "30 copies, the same LTR again with the same DNA on both sides: 0 of the solo-LTRs, 30 of low-confidence candidates" in summary((0, 0, 0), {})


def test_ltr_length_is_that_of_the_median_intact_element():
    from ltr_solo.report import _median_length
    # (length, intact elements): the shortest is 100, the one with most elements 500, the median element has 300
    assert _median_length([(500, 3), (100, 2), (300, 2)]) == 300
    assert _median_length([(250, 1)]) == 250


def test_families_table_gives_the_ltr_length(tmp_path):
    written(tmp_path)
    fam = {r["family"]: r for r in table(tmp_path / "families.tsv")}
    assert fam["fA"]["ltr_length"] == "200"     # three elements with a 200-bp consensus LTR, one with a 400-bp one
    assert fam["fC"]["ltr_length"] == "300"
    assert list(fam["fA"])[-1] == "note"


def test_classes_table_sums_the_families_of_one_classification(tmp_path):
    written(tmp_path, ages={0: .02, 4: .04, 5: .1})
    cl = {r["class"]: r for r in table(tmp_path / "classes.tsv")}
    assert set(cl) == {"LTR/Copia/Ale", "LTR/Gypsy/CRM", "LTR/unknown/unknown"}
    a = cl["LTR/Copia/Ale"]
    assert (a["families"], a["intact"], a["solo_high"], a["solo_medium"], a["low"], a["copies"]) == ("2", "6", "1", "1", "1", "2")
    assert a["solo_expected"] == "1.8" and a["solo_to_intact"] == "0.30"        # .95 + .65 + .2 over 6 intact elements
    assert a["median_age"] == "0.0300"                                          # of its two dated solo-LTRs
    assert (cl["LTR/Gypsy/CRM"]["solo_to_intact"], cl["LTR/Gypsy/CRM"]["median_age"]) == ("0.50", "0.1000")
    u = cl["LTR/unknown/unknown"]
    assert (u["families"], u["intact"], u["solo_expected"], u["solo_to_intact"], u["median_age"]) == ("1", "4", "0.0", "0.00", "NA")


def test_the_summary_gives_solo_to_intact_by_superfamily(tmp_path):
    txt = written(tmp_path)
    assert ("solo-LTRs per intact element, every candidate counted by its probability (expected solo-LTRs / intact elements): "
            "Copia 1.8 / 6 = 0.30; Gypsy 1.0 / 2 = 0.50; other or unknown 0.0 / 4 = 0.00") in txt
    assert "Copia 1.8 / 6 = 0.30; other or unknown 0.6 / 3 = 0.20" in summary((0, 0, 0), {"Copia": [6, 2, 1.8], "other": [3, 0, .6]})


def test_a_family_left_out_of_the_search_is_not_in_the_ratio_of_its_class(tmp_path):
    txt = written(tmp_path, dropped={"fD": 0})
    assert "LTR/unknown/unknown" not in {r["class"] for r in table(tmp_path / "classes.tsv")}
    assert "Gypsy 1.0 / 2 = 0.50" in txt and "other or unknown" not in txt
    assert {r["family"]: r for r in table(tmp_path / "families.tsv")}["fD"]["note"].startswith("left out")
    heads = [l.rstrip("\n") for l in open(tmp_path / "library.fa") if l.startswith(">")]
    assert [h.endswith(" left_out") for h in heads] == [False, False, False, False, True]


def test_the_library_is_written_as_it_was_searched(tmp_path):
    written(tmp_path, moved={"r0": (-2, 3), "r3": (4, -5)})     # r0: 5' end moved in by 2 bp, 3' end out by 3 bp
    recs = open(tmp_path / "library.fa").read().split("\n")[:-1]
    lib = dict(zip(recs[::2], recs[1::2]))
    assert len(lib) == 5
    assert lib[">r0 family=fA class=LTR/Copia/Ale elements=3 ends=annotated moved=-2,3"] == "ACGT" * 50
    assert lib[">r3 family=fC class=LTR/Gypsy/CRM elements=2 ends=annotated moved=4,-5"] == "GGTT" * 75
    assert lib[">r2 family=fB class=LTR/Copia/Ale elements=2 ends=annotated"] == "AACC" * 60
    fam = {r["family"]: r for r in table(tmp_path / "families.tsv")}
    assert (fam["fA"]["ltr_length"], fam["fC"]["ltr_length"]) == ("201", "299")     # 200 - 2 + 3 and 300 + 4 - 5


def test_an_age_of_zero_is_not_printed_with_a_minus_sign():
    from ltr_solo.report import _f
    assert (_f(-0.0), _f(-0.00001), _f(0.0), _f(-0.0002), _f(-0.004, 2)) == ("0.0000", "0.0000", "0.0000", "-0.0002", "0.00")


def test_no_upper_age_limit_when_the_dating_check_cannot_give_one(tmp_path):
    """A tenth of the test elements dated zero: the low end of estimate / true is 0, and an age has no upper limit."""
    from ltr_solo.date import Age
    check = [(.05, Age(0.0, .01, 3, 200))] * 4 + [(.05, Age(.05, .01, 3, 200))] * 26
    written(tmp_path, ages={0: .02}, check=check)
    r = table(tmp_path / "solo.tsv")[0]
    assert (r["age"], r["age_low"], r["age_high"]) == ("0.0200", "0.0200", "NA")
