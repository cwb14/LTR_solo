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
