"""Inputs that must not break a run."""
import os
import shutil

import pytest

from conftest import make_toy
from ltr_solo.cli import main

pytestmark = pytest.mark.skipif(not (shutil.which("blastn") and shutil.which("mmseqs")), reason="needs blastn and mmseqs")


def kept(out):
    with open(out / "solo.tsv") as fh:
        h = fh.readline().rstrip("\n").split("\t")
        return [r for r in (dict(zip(h, l.rstrip("\n").split("\t"))) for l in fh) if r["confidence"] in ("high", "medium")]


@pytest.mark.parametrize("how", [dict(lower=True), dict(bgzip=True), dict(family=False)])
def test_same_solos_whatever_the_form_of_the_input(tmp_path, how):
    t = make_toy(tmp_path, **how)
    assert main(["--genome", t["genome"], "--ltr", t["ltr"], "-o", str(tmp_path / "o"), "-t", "4"]) == 0
    calls = kept(tmp_path / "o")
    solos = [x for x in t["truth"] if x[2] == "solo"]
    assert len(calls) == 12
    assert all(abs(int(r["start"]) - 1 - a) <= 2 and abs(int(r["end"]) - b) <= 2 for (a, b, _, _), r in zip(solos, calls))


def test_no_solos_is_an_answer_not_an_error(tmp_path, capsys):
    t = make_toy(tmp_path, solos=0)
    assert main(["--genome", t["genome"], "--ltr", t["ltr"], "-o", str(tmp_path / "o"), "-t", "4"]) == 0
    assert kept(tmp_path / "o") == [] and capsys.readouterr().out.startswith("ltr_solo")
    assert (tmp_path / "o" / "solo.gff3").read_text().startswith("##gff-version 3")


def test_empty_annotation_and_foreign_sequence_names(tmp_path, capsys):
    t = make_toy(tmp_path)
    p = tmp_path / "toy_LTRs_depth0_clean_ltr.tsv"
    full = p.read_text()
    p.write_text(full.split("\n")[0] + "\n")
    assert main(["--genome", t["genome"], "--ltr", t["ltr"], "-o", str(tmp_path / "o")]) == 1
    assert "no intact elements" in capsys.readouterr().err
    p.write_text(full.replace("chr1:", "Chr01:"))
    assert main(["--genome", t["genome"], "--ltr", t["ltr"], "-o", str(tmp_path / "o")]) == 1
    assert "do the names match" in capsys.readouterr().err


def families(out):
    with open(out / "families.tsv") as fh:
        h = fh.readline().rstrip("\n").split("\t")
        return [dict(zip(h, l.rstrip("\n").split("\t"))) for l in fh]


def test_families_are_counted_without_family_names(tmp_path):
    t = make_toy(tmp_path, family=False)
    assert main(["--genome", t["genome"], "--ltr", t["ltr"], "-o", str(tmp_path / "o"), "-t", "4"]) == 0
    f = families(tmp_path / "o")
    assert sum(int(r["intact"]) for r in f) == 18 and all(int(r["intact"]) == 6 for r in f)
    assert sum(int(r["solo_high"]) + int(r["solo_medium"]) for r in f) == 12


def test_a_changed_annotation_is_not_answered_from_the_cache(tmp_path):
    t = make_toy(tmp_path)
    assert main(["--genome", t["genome"], "--ltr", t["ltr"], "-o", str(tmp_path / "o"), "-t", "4"]) == 0
    assert {r["class"] for r in kept(tmp_path / "o")} == {"LTR/Copia/Ale"}
    p = tmp_path / "toy_LTRs_depth0_clean_ltr.tsv"
    p.write_text(p.read_text().replace("LTR/Copia/Ale", "LTR/Gypsy/Tekay"))
    assert main(["--genome", t["genome"], "--ltr", t["ltr"], "-o", str(tmp_path / "o"), "-t", "4"]) == 0
    assert {r["class"] for r in kept(tmp_path / "o")} == {"LTR/Gypsy/Tekay"}


def test_the_sample_search_of_large_genomes_runs_and_keeps_real_families(tmp_path, monkeypatch):
    import ltr_solo.pipeline as pl
    monkeypatch.setattr(pl, "SAMPLE_MIN_BP", 0)             # treat the toy as a large genome,
    monkeypatch.setattr(pl, "SAMPLE_WIN", 5_000)            # with windows small enough to fall inside it
    t = make_toy(tmp_path)
    assert main(["--genome", t["genome"], "--ltr", t["ltr"], "-o", str(tmp_path / "o"), "-t", "4"]) == 0
    assert len(kept(tmp_path / "o")) == 12
    assert any(f.startswith("audition.") for f in os.listdir(tmp_path / "o" / "work"))
