"""Output files. Coordinates on file are 1-based closed (TSV, GFF3, FASTA names); inside the program 0-based half-open."""
from __future__ import annotations

import os
import statistics
from collections import Counter, defaultdict
from dataclasses import dataclass

from . import __version__
from .date import Age, error_range
from .evidence import Locus
from .io import open_fasta, revcomp, superfamily
from .model import HIGH, LEVEL, MEDIUM
from .pipeline import Result, fam

KEPT = ("high", "medium")


@dataclass(slots=True)
class Row:
    x: Locus
    prob: float
    label: str          # high, medium, low or copy
    event: int
    copies: int
    age: Age | None
    of: str = "."       # a copy: the confidence of the candidate it is a copy of


def rows(r: Result) -> list[Row]:
    """Calls sorted by sequence name and position. An insertion copied along with the DNA around it is counted once, at its
    first copy. Not at the copy with the best evidence: of many copies one shows a TSD by chance."""
    n, first, out = Counter(r.event), {}, []
    for x, q, ev, t in sorted(zip(r.calls, r.prob, r.event, r.tier), key=lambda t: (t[0].chrom, t[0].start)):
        out.append(Row(x, q, "copy" if ev in first else t, ev, n[ev], None, first.get(ev, ".")))
        first.setdefault(ev, t)
    return out


def _f(v, nd=4) -> str:
    if v is None or v != v:
        return "NA"
    s = f"{v:.{nd}f}"
    return s[1:] if s[0] == "-" and not float(s) else s         # zero has no sign


def _ids(n: int) -> list[str]:
    """One name per row of solo.tsv, all of one width, so that they sort in row order."""
    return [f"soloLTR{i + 1:0{max(6, len(str(n)))}d}" for i in range(n)]


def _median_length(v: list[tuple[int, int]]) -> int | None:
    """v: (LTR length, intact elements it stands for). The length that the median element has."""
    half, run = sum(n for _, n in v) / 2, 0
    for length, n in sorted(v):
        run += n
        if run >= half:
            return length
    return None


def reason(x: Locus) -> str:
    if not x.complete:
        return "partial_LTR"
    if "t" in x.inner:
        return "tandem_array"
    return {"5": "internal_sequence_after", "3": "internal_sequence_before", "53": "internal_sequence_both_sides"}[x.inner.replace("t", "")]


def write(out: str, genome: str, r: Result, rs: list[Row], check: list[tuple[float, Age]]) -> dict:
    """Write every file; return the numbers of the summary."""
    rng = error_range(check)
    lo, mid, hi = rng or (None, None, None)
    host = lambda x: r.elements[x.host].name if x.host >= 0 else "."
    ids = _ids(len(rs))                             # the same name in every file

    def span(a: Age | None) -> tuple[str, str, str, str, str]:
        if a is None:
            return ("NA",) * 5
        # a low end of 0 (a tenth of the test elements were dated 0) gives no upper limit
        return (_f(a.age), _f(a.age / hi if rng else None), _f(a.age / lo if rng and lo > 0 else None), _f(a.nearest),
                str(a.neighbors))

    with open(os.path.join(out, "solo.tsv"), "w") as fo:
        fo.write("chrom\tstart\tend\tstrand\tfamily\tclass\tconfidence\tprobability\tidentity\ttsd\ttsd_mismatches\tends\t"
                 "inside_element\tage\tage_low\tage_high\tnearest_relative\trelatives\tevent\tcopies\tlength\tcopy_of\tid\n")
        for w, name in zip(rs, ids):
            x, rep = w.x, r.reps[w.x.rep]
            fo.write("\t".join((x.chrom, str(x.start + 1), str(x.end), x.strand, fam(rep), rep.cls, w.label, f"{w.prob:.3f}",
                                f"{x.ident:.3f}", x.tsd, str(x.tsd_mm) if x.tsd_mm < 9 else "NA", x.motif, host(x), *span(w.age),
                                str(w.event), str(w.copies), str(x.end - x.start), w.of, name)) + "\n")
    fa = open_fasta(genome)
    with open(os.path.join(out, "solo.gff3"), "w") as g, open(os.path.join(out, "solo.fa"), "w") as f:
        g.write(f"##gff-version 3\n# ltr_solo {__version__}; solo-LTRs of high and medium confidence and their copies\n")
        sure = {w.event for w in rs if w.label in KEPT}         # copies of a low-confidence candidate stay out with it
        for w, name in zip(rs, ids):
            if w.event not in sure:
                continue
            x, rep = w.x, r.reps[w.x.rep]
            att = [f"ID={name}", f"Name={fam(rep)}", f"classification={rep.cls}", f"confidence={w.label}",
                   f"probability={w.prob:.3f}", f"identity={x.ident:.3f}", f"event={w.event}"]
            if w.label == "copy":
                att.append(f"copy_of={w.of}")
            if x.tsd != ".":
                att.append(f"tsd={x.tsd}")
            if w.age:
                att.append(f"age={w.age.age:.4f}")
            if x.host >= 0:
                att.append(f"inside_element={host(x)}")
            g.write(f"{x.chrom}\tltr_solo\tsolo_LTR\t{x.start + 1}\t{x.end}\t{w.prob:.3f}\t{x.strand}\t.\t{';'.join(att)}\n")
            s = fa.fetch(x.chrom, x.start, x.end)
            f.write(f">{x.chrom}:{x.start + 1}-{x.end}({x.strand}) {fam(rep)} {rep.cls} {w.label} {name}\n"
                    f"{revcomp(s) if x.strand == '-' else s}\n")
    with open(os.path.join(out, "rejected.tsv"), "w") as fo:
        fo.write("chrom\tstart\tend\tstrand\tfamily\tclass\tidentity\treason\n")
        for x in sorted((x for x in r.loci if not (x.complete and x.inner == ".")), key=lambda x: (x.chrom, x.start)):
            rep = r.reps[x.rep]
            fo.write(f"{x.chrom}\t{x.start + 1}\t{x.end}\t{x.strand}\t{fam(rep)}\t{rep.cls}\t{x.ident:.3f}\t{reason(x)}\n")

    # A family is credited with the intact elements whose LTRs its library LTRs stand for, the same way its solo-LTRs
    # are. A family named in the annotation whose LTRs all went to another family's library LTR is listed with a note.
    intact, moved, cls, by = Counter(), defaultdict(Counter), {}, defaultdict(list)
    for rep in r.reps.values():
        cls[fam(rep)] = rep.cls
        intact[fam(rep)] += rep.n
        for f, k in (rep.members or {}).items():
            if f not in (".", "", fam(rep)):
                moved[f][fam(rep)] += k
    notes = {f: f"counted with {max(sorted(v), key=v.get)}: their LTRs are alike" for f, v in moved.items() if f not in cls}
    for f in {e.family for e in r.elements} - set(cls) - set(notes) - {".", ""}:
        notes[f] = "no LTR of this family could be used (too short, mostly N, or a tandem array)"
    named = defaultdict(Counter)
    for e in r.elements:
        if e.family in notes:
            named[e.family][e.cls] += 1
    cls.update({f: max(sorted(v), key=v.get) for f, v in named.items()})
    for w in rs:
        by[fam(r.reps[w.x.rep])].append(w)
    lengths = defaultdict(list)                     # of the consensus LTRs as the run left them, ends moved to the TSDs included
    for rep in r.reps.values():
        lengths[fam(rep)].append((len(rep.seq) + sum(r.moved.get(rep.id, (0, 0))), rep.n))
    # per classification: families, intact, labels, expected, ages. Families left out of the search are not counted.
    groups = defaultdict(lambda: [0, 0, Counter(), 0.0, []])
    with open(os.path.join(out, "families.tsv"), "w") as fo:
        fo.write("family\tclass\tintact\tsolo_high\tsolo_medium\tlow\tcopies\tsolo_expected\tsolo_to_intact\tfamily_real_share\t"
                 "median_age\tltr_length\tnote\n")
        fams = set(cls) | set(r.dropped) | set(notes)
        for f in sorted(fams, key=lambda f: (-sum(w.label in KEPT for w in by.get(f, ())), f)):
            v = by.get(f, [])
            n = Counter(w.label for w in v)
            exp = sum(w.prob for w in v if w.label != "copy")
            ages = [w.age.age for w in v if w.label in KEPT and w.age]
            k = intact.get(f, 0)
            note = "left out: its sampled candidates behaved like no insertion" if f in r.dropped else notes.get(f, "")
            length = _median_length(lengths[f]) if f in lengths else None
            fo.write(f"{f}\t{cls.get(f, '.')}\t{k}\t{n['high']}\t{n['medium']}\t{n['low']}\t{n['copy']}\t{exp:.1f}\t"
                     f"{_f(exp / k if k else None, 2)}\t{_f(r.families.get(f, (0, None))[1], 2)}\t"
                     f"{_f(statistics.median(ages) if ages else None)}\t{'NA' if length is None else length}\t{note}\n")
            if f in r.dropped:
                continue
            g = groups[cls.get(f, ".")]
            g[0] += 1
            g[1] += k
            g[2].update(n)
            g[3] += exp
            g[4] += ages
    with open(os.path.join(out, "classes.tsv"), "w") as fo:
        fo.write("class\tfamilies\tintact\tsolo_high\tsolo_medium\tlow\tcopies\tsolo_expected\tsolo_to_intact\tmedian_age\n")
        for c, (nf, k, n, exp, ages) in sorted(groups.items(), key=lambda t: (-t[1][2]["high"] - t[1][2]["medium"], t[0])):
            fo.write(f"{c}\t{nf}\t{k}\t{n['high']}\t{n['medium']}\t{n['low']}\t{n['copy']}\t{exp:.1f}\t"
                     f"{_f(exp / k if k else None, 2)}\t{_f(statistics.median(ages) if ages else None)}\n")
    supers = {}                                     # superfamily: intact elements, solo-LTRs called, expected solo-LTRs
    for c, (nf, k, n, exp, ages) in groups.items():
        g = supers.setdefault(superfamily(c), [0, 0, 0.0])
        g[0] += k
        g[1] += n["high"] + n["medium"]
        g[2] += exp
    with open(os.path.join(out, "library.fa"), "w") as fo:
        for rep in r.reps.values():
            m5, m3 = r.moved.get(rep.id, (0, 0))
            fo.write(f">{rep.id} family={fam(rep)} class={rep.cls} elements={rep.n} ends={rep.ends}"
                     + (f" moved={m5},{m3}" if (m5, m3) != (0, 0) else "") + (" left_out" if fam(rep) in r.dropped else "")
                     + f"\n{rep.seq}\n")
    with open(os.path.join(out, "dating_check.tsv"), "w") as fo:
        fo.write("own_ltr_pair_k2p\testimate\tnearest_relative\trelatives\n")
        for own, a in check:
            fo.write(f"{own:.5f}\t{a.age:.5f}\t{a.nearest:.5f}\t{a.neighbors}\n")

    n = Counter(w.label for w in rs)
    p = {t: [w.prob for w in rs if w.label == t] for t in ("high", "medium", "low")}
    of_called = Counter(w.event for w in rs if w.label == "copy" and w.of in KEPT)
    s = {"n": n, "expected": {t: sum(v) / len(v) if v else None for t, v in p.items()}, "range": rng, "checked": len(check),
         "copies": (sum(of_called.values()), len(of_called), max(of_called.values(), default=0)), "superfamilies": supers,
         "dated": sum(w.age is not None for w in rs if w.label in KEPT),
         "within2": sum(0.5 <= a.age / own <= 2 for own, a in check) / len(check) if check else None}
    with open(os.path.join(out, "summary.txt"), "w") as fo:
        fo.write(text(s, r))
    return s


def text(s: dict, r: Result) -> str:
    n, e = s["n"], s["expected"]
    a, k, most = s["copies"]
    pc = lambda v: "NA" if v is None else f"{100 * v:.0f}%"
    L = [f"ltr_solo {__version__}",
         f"{n['high'] + n['medium']} solo-LTRs: {n['high']} high confidence (probability >= {HIGH} in {LEVEL:.0%} of resamples; "
         f"about {pc(e['high'])} expected real), {n['medium']} medium (>= {MEDIUM}; about {pc(e['medium'])})",
         f"{n['low']} low-confidence candidates (about {pc(e['low'])} expected real): listed in solo.tsv, not in solo.gff3 or solo.fa",
         f"{n['copy']} copies, the same LTR again with the same DNA on both sides: "
         + (f"{a} of {k} solo-LTRs (at most {most} of one)" if k > 1 else f"{a} of 1 solo-LTR" if k else "0 of the solo-LTRs")
         + f", {n['copy'] - a} of low-confidence candidates",
         f"{sum(not (x.complete and x.inner == '.') for x in r.loci)} other LTR pieces in rejected.tsv (truncated elements, partial LTRs)",
         f"library: {len(r.reps)} consensus LTRs from {len(r.elements)} intact elements; "
         f"{len(r.dropped)} families left out after the sample search; "
         f"ends of {len(r.moved)} consensus LTRs set by the TSDs of their insertions"]
    by = [f"{name} {x:.1f} / {i} = {_f(x / i if i else None, 2)}"
          for g, name in (("Copia", "Copia"), ("Gypsy", "Gypsy"), ("other", "other or unknown"))
          for i, c, x in [s["superfamilies"].get(g, (0, 0, 0.0))] if i or c]
    if by:
        L.append("solo-LTRs per intact element, every candidate counted by its probability (expected solo-LTRs / intact elements): "
                 + "; ".join(by))
    if s["range"]:
        lo, mid, hi = s["range"]
        L.append(f"ages: {s['dated']} dated. Check on {s['checked']} intact elements with one LTR hidden: estimate / own LTR pair "
                 f"median {mid:.2f}, 80% between {lo:.2f} and {hi:.2f}, {pc(s['within2'])} within 2-fold")
    else:
        L.append(f"ages: {s['dated']} dated; too few intact elements ({s['checked']}) to measure the error, so no range is given")
    L.append("ages are LTR-pair divergence (K2P) at insertion scale: time = age / (2 x substitution rate)")
    return "\n".join(L) + "\n"
