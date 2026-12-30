import shutil

import pytest

from ltr_solo.cli import main

pytestmark = pytest.mark.skipif(not (shutil.which("blastn") and shutil.which("mmseqs")), reason="needs blastn and mmseqs")


def table(path):
    with open(path) as fh:
        h = fh.readline().rstrip("\n").split("\t")
        return [dict(zip(h, l.rstrip("\n").split("\t"))) for l in fh]


@pytest.fixture(scope="module")
def run(toy, tmp_path_factory):
    out = tmp_path_factory.mktemp("out")
    assert main(["--genome", toy["genome"], "--ltr", toy["ltr"], "-o", str(out), "-t", "4"]) == 0
    return out


def test_every_solo_is_found_and_nothing_else(toy, run):
    calls = [r for r in table(run / "solo.tsv") if r["confidence"] in ("high", "medium")]
    solos = [(a, b, s) for a, b, k, s in toy["truth"] if k == "solo"]
    assert len(calls) == len(solos) == 36
    for (a, b, s), r in zip(solos, calls):             # both in genome order; ends within 2 bp, 1-based closed on file
        assert abs(int(r["start"]) - 1 - a) <= 2 and abs(int(r["end"]) - b) <= 2 and r["strand"] == s
        assert r["family"].startswith("fam") and r["class"] == "LTR/Copia/Ale"
    assert sum(abs(int(r["start"]) - 1 - a) + abs(int(r["end"]) - b) == 0 for (a, b, s), r in zip(solos, calls)) >= 8
    no_tsd = [r for r in calls if r["tsd"] == "."]
    assert len(no_tsd) == 4 and all(r["confidence"] == "medium" for r in no_tsd)     # called without a TSD, and said so


def test_rerun_reuses_finished_stages_and_gives_the_same_table(toy, run, capsys):
    before = (run / "solo.tsv").read_text()
    assert main(["--genome", toy["genome"], "--ltr", toy["ltr"], "-o", str(run), "-t", "2"]) == 0
    assert (run / "solo.tsv").read_text() == before


def test_the_order_of_the_annotation_rows_does_not_change_the_result(toy, run, tmp_path):
    head, *rows = open(toy["ltr"] + "_depth0_clean_ltr.tsv").read().splitlines()
    (tmp_path / "rev_depth0_clean_ltr.tsv").write_text("\n".join([head] + rows[::-1]) + "\n")
    assert main(["--genome", toy["genome"], "--ltr", str(tmp_path / "rev"), "-o", str(tmp_path / "out"), "-t", "2"]) == 0
    for f in ("solo.tsv", "families.tsv", "rejected.tsv"):
        assert (tmp_path / "out" / f).read_text() == (run / f).read_text()


def test_bad_input_is_one_clear_line(toy, tmp_path, capsys):
    assert main(["--genome", toy["genome"], "--ltr", str(tmp_path / "nothing"), "-o", str(tmp_path / "o")]) == 1
    assert "no LTR_peel tables" in capsys.readouterr().err
    assert main(["--genome", str(tmp_path / "no.fa"), "--ltr", toy["ltr"], "-o", str(tmp_path / "o")]) == 1
    assert "genome not found" in capsys.readouterr().err


def test_files_agree_with_each_other_and_with_the_genome(toy, run):
    import pysam
    from ltr_solo.io import revcomp
    t = [r for r in table(run / "solo.tsv") if r["confidence"] != "low"]
    gff = [l.rstrip("\n").split("\t") for l in open(run / "solo.gff3") if not l.startswith("#")]
    fa = pysam.FastaFile(toy["genome"])
    seqs = dict(zip(*[iter(open(run / "solo.fa").read().split("\n")[:-1])] * 2))
    assert len(t) == len(gff) == len(seqs) == 36
    for r, g in zip(t, gff):
        assert (g[0], g[3], g[4], g[6], g[2]) == (r["chrom"], r["start"], r["end"], r["strand"], "solo_LTR")
        s = fa.fetch(r["chrom"], int(r["start"]) - 1, int(r["end"]))       # 1-based closed on file
        assert seqs[f">{r['chrom']}:{r['start']}-{r['end']}({r['strand']}) {r['family']} {r['class']} {r['confidence']} {r['id']}"] == \
            (revcomp(s) if r["strand"] == "-" else s)
        assert 0 <= float(r["age"]) < .2 and int(r["relatives"]) >= 3     # planted at 3% from the source: age about 0.06
    fam = {r["family"]: r for r in table(run / "families.tsv")}
    assert all(fam[f"fam{i}"]["intact"] == "6" and int(fam[f"fam{i}"]["solo_high"]) + int(fam[f"fam{i}"]["solo_medium"]) == 12 for i in range(3))


def test_truncated_and_partial_copies_are_listed_with_a_reason(toy, run):
    rej = table(run / "rejected.tsv")
    for a, b, kind, s in toy["truth"]:
        if kind == "solo":
            continue
        hit = [r for r in rej if int(r["start"]) - 1 < b and int(r["end"]) > a]
        assert hit and all(r["reason"].startswith("internal_sequence" if kind == "truncated" else "partial_LTR") for r in hit), (kind, hit)
    assert "solo-LTRs" in (run / "summary.txt").read_text()
