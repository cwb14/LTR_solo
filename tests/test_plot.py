import csv
import shutil

import pytest

from conftest import make_toy
from ltr_solo.cli import main
from ltr_solo.plot import figure

pytestmark = pytest.mark.skipif(not (shutil.which("blastn") and shutil.which("mmseqs")), reason="needs blastn and mmseqs")


def numbers(path):
    with open(path) as fh:
        return {r["number"]: r["value"] for r in csv.DictReader(fh, delimiter="\t")}


def check_files(out):
    from matplotlib.image import imread
    pdf, png, tsv = out / "figure.pdf", out / "figure.png", out / "figure_numbers.tsv"
    assert pdf.exists() and png.exists() and tsv.exists()
    data = pdf.read_bytes()
    assert data.count(b"/Type /Page") - data.count(b"/Type /Pages") == 2          # the figure, then the legend
    assert imread(png).shape[1] >= 1500
    return numbers(tsv)


def test_figure_on_a_run(toy, tmp_path):
    out = tmp_path / "out"
    assert main(["--genome", toy["genome"], "--ltr", toy["ltr"], "-o", str(out), "-t", "4"]) == 0
    figure(str(out), toy["genome"], toy["ltr"])
    n = check_files(out)
    with open(out / "solo.tsv") as fh:
        called = sum(r["confidence"] in ("high", "medium") for r in csv.DictReader(fh, delimiter="\t"))
    assert int(n["solo-LTRs called (high and medium confidence)"]) == called == 36
    assert float(n["solo-LTRs with a TSD, recomputed from the genome (%)"]) == pytest.approx(
        float(n["solo-LTRs with a TSD (%)"]))                                     # the figure's rule is the run's rule
    assert "example solo-LTR" in n and "copies of the solo-LTRs called (not drawn again)" in n


def test_the_figure_counts_the_copies_of_called_solo_ltrs_only(tmp_path):
    from test_report import written
    from ltr_solo.plot import load
    written(tmp_path)                       # one copy of a high-confidence solo-LTR, one of a low-confidence candidate
    D = load(str(tmp_path), str(tmp_path / "g.fa"), str(tmp_path / "no_such_annotation"))
    assert D["labels"]["copy"] == 2 and D["copies_called"] == 1


def test_figure_with_no_solo_ltr(tmp_path):
    t = make_toy(tmp_path, solos=0)
    out = tmp_path / "out"
    assert main(["--genome", t["genome"], "--ltr", t["ltr"], "-o", str(out), "-t", "4"]) == 0
    figure(str(out), t["genome"], t["ltr"])
    n = check_files(out)
    assert n["solo-LTRs called (high and medium confidence)"] == "0" and "example solo-LTR" not in n
