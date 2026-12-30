import os

import pytest

from ltr_solo.io import InputError, _class, read_elements, read_gff3, read_peel

D = os.path.join(os.path.dirname(__file__), "data")


def test_edta_gff3_excerpt():
    els = read_gff3(os.path.join(D, "edta.gff3"))
    e = els[0]
    # chr_2 repeat_region 86964-97307; LTRs 86968-87302 and 96969-97303 (1-based closed) -> 0-based half-open
    assert (e.chrom, e.start, e.end, e.l5, e.l3) == ("chr_2", 86967, 97303, 335, 335)
    assert e.family == "TE_00001034" and e.cls == "LTR/unknown/unknown" and not e.classified and abs(e.k2p - 0.009) < 1e-6
    assert len(els) >= 3 and all(x.cls.startswith("LTR/") for x in els)        # TIR elements and helitrons are not read
    assert any(x.classified for x in els)


def test_dante_ltr_gff3_excerpt():
    els = read_gff3(os.path.join(D, "dante_ltr.gff3"))
    e = els[0]
    assert (e.chrom, e.start, e.end, e.l5, e.l3, e.strand) == ("CALYLY010000001.1", 5387, 10834, 383, 382, "-")
    assert e.cls == "LTR/Copia/Ale" and e.classified and e.family == "." and abs(e.k2p - 0.01504) < 1e-5 and e.domains


def test_class_names():
    assert _class("LTR/Gypsy") == "LTR/Gypsy/unknown" and _class("LTR/unknown") == "LTR/unknown/unknown"
    assert _class("Class_I|LTR|Ty3/gypsy|non-chromovirus|OTA|Tat|Ogre") == "LTR/Gypsy/Ogre"
    assert _class("LTR/Copia/Ale") == "LTR/Copia/Ale"


def test_superfamily_of_a_classification():
    from ltr_solo.io import superfamily
    assert [superfamily(c) for c in ("LTR/Gypsy/Tekay", "LTR/Copia/Ale", "LTR/Ty1_copia/x", "LTR/Ty3_gypsy/x")] == ["Gypsy", "Copia", "Copia", "Gypsy"]
    assert [superfamily(c) for c in ("LTR/unknown/unknown", "mixture/mixture/unknown", "LTR", "", None)] == ["other"] * 5


def test_peel_ids_are_one_based_closed_and_old_tables_are_refused(tmp_path):
    p = tmp_path / "x_depth0_clean_ltr.tsv"
    p.write_text("#seq_id\tltr5_len\tltr3_len\tk2p\tfamily\nchr1:101-5100#LTR/Gypsy/Tekay\t400\t410\t0.02\tfam7\n")
    e, = read_peel(str(tmp_path / "x"))
    assert (e.chrom, e.start, e.end, e.l5, e.l3, e.cls, e.family, e.k2p) == ("chr1", 100, 5100, 400, 410, "LTR/Gypsy/Tekay", "fam7", .02)
    assert read_elements(str(tmp_path / "x")) == [e]
    p.write_text("#name\tltr5_len\nq\t3\n")
    with pytest.raises(InputError, match="old LTR_peel"):
        read_peel(str(tmp_path / "x"))


def test_gff3_without_ltr_elements_is_refused(tmp_path):
    p = tmp_path / "a.gff3"
    p.write_text("##gff-version 3\nchr1\tx\tgene\t1\t100\t.\t+\t.\tID=g1\n")
    with pytest.raises(InputError, match="no LTR retrotransposon"):
        read_elements(str(p))


def test_reverse_complement_knows_ambiguity_codes():
    from ltr_solo.io import revcomp
    assert revcomp("AARYKMG") == "CKMRYTT" and revcomp("acgtN") == "Nacgt"


def test_a_row_that_cannot_be_read_is_skipped_not_fatal(tmp_path):
    p = tmp_path / "x_depth0_clean_ltr.tsv"
    p.write_text("#seq_id\tltr5_len\tltr3_len\nchr1:101-5100#LTR/Gypsy/Tekay\t400\t410\nchr1:9001-9900\tNA\t410\nchr1:20001-29000\n")
    assert [e.start for e in read_peel(str(tmp_path / "x"))] == [100]
    p.write_text("#seq_id\tltr5_len\tltr3_len\nchr1:9001-9900\tNA\t410\n")
    with pytest.raises(InputError, match="could be read"):
        read_peel(str(tmp_path / "x"))


def test_the_order_of_the_rows_does_not_matter(tmp_path):
    rows = ["chr2:101-5100#LTR/Gypsy/Tekay\t400\t410", "chr1:9001-19000#LTR/Copia/Ale\t300\t300", "chr1:101-5100#LTR/Gypsy/Tekay\t400\t410"]
    out = []
    for order in (rows, rows[::-1]):
        (tmp_path / "x_depth0_clean_ltr.tsv").write_text("#seq_id\tltr5_len\tltr3_len\n" + "\n".join(order) + "\n")
        out.append(read_elements(str(tmp_path / "x")))
    assert out[0] == out[1] and [(e.chrom, e.start) for e in out[0]] == [("chr1", 100), ("chr1", 9000), ("chr2", 100)]
