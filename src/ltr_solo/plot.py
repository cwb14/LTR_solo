"""Overview figure of one run: figure.pdf (the figure, then its legend page), figure.png and figure_numbers.tsv.

Numbers come from the run's tables; drawings come from the genome and the intact elements. Tables are 1-based
closed; everything here is 0-based half-open, as pysam fetches it.
"""
from __future__ import annotations

import csv
import datetime
import logging
import math
import os
import re
import socket
from collections import Counter

import edlib
import numpy as np
from matplotlib import rc_context
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.collections import LineCollection
from matplotlib.figure import Figure
from matplotlib.lines import Line2D
from matplotlib.patches import Circle, FancyArrowPatch, Polygon, Rectangle

from . import __version__
from .evidence import TSD, find_tsd
from .io import InputError, open_fasta, read_elements, revcomp, superfamily

MM = 1 / 25.4
WIDTH = 180
FLANK = 8               # flanking bases read on each side of an LTR for the TSD test
SHIFT = 100             # the control: the right flank taken this many bp further on
KEPT = ("high", "medium")
MAX_SEQS = 12           # sequences drawn in the genome overview
HUE = {"Copia": "#0072B2", "Gypsy": "#D55E00", "other": "#009E73"}
LIGHT = {"Copia": "#A9CDE6", "Gypsy": "#F2BE9C", "other": "#A6D9C7"}
TSD_C = "#E69F00"
FONT = ["Liberation Sans", "Arial", "DejaVu Sans"]
MONO = ["Liberation Mono", "DejaVu Sans Mono"]
STYLE = {"font.family": "sans-serif", "font.sans-serif": FONT, "font.size": 7, "axes.linewidth": 0.6,
         "xtick.major.width": 0.6, "ytick.major.width": 0.6, "xtick.major.size": 2.5, "ytick.major.size": 2.5,
         "xtick.labelsize": 6.5, "ytick.labelsize": 6.5, "axes.labelsize": 7, "pdf.fonttype": 42, "ps.fonttype": 42,
         "svg.fonttype": "none", "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False}


# ----------------------------------------------------------------------------------------------------------- data

def _table(path: str) -> list[dict]:
    if not os.path.exists(path):
        return []
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _num(x) -> float | None:
    try:
        v = float(x)
    except (TypeError, ValueError):
        return None
    return v if v == v else None


sup = superfamily


def _get(fa, lens: dict, chrom: str, a: int, b: int) -> str:
    """genome[a:b] of one sequence, upper case, padded with N beyond its ends."""
    n = lens.get(chrom, 0)
    lo, hi = max(0, a), min(n, b)
    s = fa.fetch(chrom, lo, hi).upper() if hi > lo else ""
    return "N" * (lo - a) + s + "N" * (b - hi) if b > a else ""


def tsd_found(fa, lens: dict, sites: list[tuple[str, int, int]]):
    """For each (chrom, start, end): whether the run's TSD rule finds a duplication at the ends, and whether it
    still finds one with the right flank taken SHIFT bp further on (chance)."""
    n = len(sites)
    has, has_ctl = np.zeros(n, bool), np.zeros(n, bool)
    for i, (c, s, e) in enumerate(sites):
        seq = _get(fa, lens, c, s - FLANK + 1, s + 2) + _get(fa, lens, c, e - 2, e + SHIFT + FLANK)
        a, b = FLANK - 1, FLANK + 1 + 2
        has[i] = find_tsd(seq, a, b, 1)[0] <= 1
        has_ctl[i] = find_tsd(seq, a, b, 1, SHIFT)[0] <= 1
    return has, has_ctl


def _ci(k: int, n: int) -> tuple[float, float]:
    """Wilson 95% interval of a share."""
    if not n:
        return (float("nan"), float("nan"))
    p, z = k / n, 1.96
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return max(0.0, c - h), min(1.0, c + h)


def _ecdf_rank(v: np.ndarray, x: float) -> float:
    return float(np.searchsorted(np.sort(v), x, side="right")) / len(v) if len(v) else 0.5


def _ident(a: str, b: str) -> float:
    if not a or not b:
        return 0.0
    return 1 - edlib.align(a, b, mode="NW", task="distance")["editDistance"] / max(len(a), len(b))


def pick_example(fa, lens, calls, fams, els):
    """The typical solo-LTR (rule in the module docstring of `figure`) and its nearest intact relative."""
    if not calls:
        return None
    L = np.array([c["len"] for c in calls], float)
    A = np.array([c["age"] for c in calls if c["age"] is not None], float)
    intact = {f["family"]: int(f["intact"] or 0) for f in fams}
    by_fam: dict[str, list] = {}
    for e in els:
        by_fam.setdefault(e.family, []).append(e)

    def dist(c):
        d = abs(_ecdf_rank(L, c["len"]) - 0.5)
        return d + (abs(_ecdf_rank(A, c["age"]) - 0.5) if c["age"] is not None and len(A) else 0.5)

    tiers = [("high confidence, exact TSD, TG..CA ends, outside other elements, one copy, family of 3 or more intact "
              "elements, relative classified, with protein domains and an LTR at least 80% identical", True, 3, True),
             ("as above without the TG..CA rule", False, 3, True),
             ("as above without the family-size rule", False, 0, True),
             ("as above with any intact relative", False, 0, False)]
    for label, tgca, k, strict in tiers:
        cand = [c for c in calls if c["confidence"] == "high" and c["tsd"] != "." and c["tsd_mm"] == 0
                and (not tgca or c["ends"].lower() == "tg..ca") and c["inside"] == "." and c["copies"] == 1
                and intact.get(c["family"], 0) >= k]
        for c in sorted(cand, key=dist)[:60]:
            s, e = c["start"], c["end"]
            if _get(fa, lens, c["chrom"], s - TSD, s) != _get(fa, lens, c["chrom"], e, e + TSD):
                continue                                            # the TSD must be identical in the genome
            members = by_fam.get(c["family"]) or els
            if strict:
                members = [m for m in members if m.classified and m.domains]
                if not members:
                    continue
            rel = _relative(fa, lens, c, members)
            if rel and strict and rel["ident"] < 0.8:
                continue                                            # a relative of another subfamily explains little
            if rel:
                return {"call": c, "rule": label, "dist": dist(c), **rel}
    return None


def _relative(fa, lens, c, members):
    """The family member whose LTR is most similar to the solo-LTR; both its LTRs must be there."""
    seq = _get(fa, lens, c["chrom"], c["start"], c["end"])
    if not seq or set(seq) == {"N"}:
        return None
    ok = [e for e in members if e.l5 > 0 and e.l3 > 0 and e.l5 + e.l3 < e.end - e.start and e.chrom in lens]
    ok.sort(key=lambda e: abs((e.l5 + e.l3) / 2 - len(seq)))
    best = None
    for e in ok[:150]:
        for ltr, which in ((_get(fa, lens, e.chrom, e.start, e.start + e.l5), 5),
                           (_get(fa, lens, e.chrom, e.end - e.l3, e.end), 3)):
            for same in (True, False):
                v = _ident(seq if same else revcomp(seq), ltr)
                if best is None or v > best[0]:
                    best = (v, e, same)
    if best is None:
        return None
    v, e, same = best
    # the relative is drawn in the solo-LTR's orientation
    rstrand = c["strand"] if same else ("-" if c["strand"] == "+" else "+")
    return {"rel": e, "rel_strand": rstrand, "ident": v}


def load(out: str, genome: str, ltr: str) -> dict:
    solo = _table(os.path.join(out, "solo.tsv"))
    calls = []
    for r in solo:
        if r.get("confidence") not in KEPT:
            continue
        s, e = int(r["start"]) - 1, int(r["end"])                   # 1-based closed on file
        calls.append({"chrom": r["chrom"], "start": s, "end": e, "len": e - s, "strand": r["strand"],
                      "family": r["family"], "cls": r["class"], "sup": sup(r["class"]), "confidence": r["confidence"],
                      "tsd": r["tsd"], "tsd_mm": int(r["tsd_mismatches"]) if r["tsd_mismatches"].isdigit() else 9,
                      "ends": r["ends"], "inside": r["inside_element"], "age": _num(r["age"]),
                      "copies": int(r["copies"]) if r["copies"].isdigit() else 1, "identity": _num(r["identity"])})
    try:
        els = read_elements(ltr)
    except (InputError, OSError):
        els = []
    first = {}                                      # event: confidence of its first row, the one that is not a copy
    for r in solo:
        first.setdefault(r.get("event"), r.get("confidence"))
    return {"calls": calls, "fams": _table(os.path.join(out, "families.tsv")), "els": els,
            "labels": Counter(r.get("confidence") for r in solo),
            "copies_called": sum(r.get("confidence") == "copy" and first[r.get("event")] in KEPT for r in solo)}


# ----------------------------------------------------------------------------------------------------- drawing

class Page:
    """Axes placed in mm from the top-left corner of the figure."""

    def __init__(self, height: float):
        self.h = height
        self.fig = Figure(figsize=(WIDTH * MM, height * MM))
        self.letters: list = []

    def ax(self, x, y, w, h, **kw):
        return self.fig.add_axes((x / WIDTH, 1 - (y + h) / self.h, w / WIDTH, h / self.h), **kw)

    def letter(self, ch, x, y):
        self.fig.text(x / WIDTH, 1 - y / self.h, ch, fontsize=9, fontweight="bold", va="top", ha="left")

    def to_fig(self, ax, x, y):
        return self.fig.transFigure.inverted().transform(ax.transData.transform((x, y)))

    def connect(self, a, pa, b, pb, **kw):
        p, q = self.to_fig(a, *pa), self.to_fig(b, *pb)
        self.fig.add_artist(Line2D([p[0], q[0]], [p[1], q[1]], transform=self.fig.transFigure,
                                   color=kw.get("color", "#9A9A9A"), lw=kw.get("lw", 0.5), zorder=0))


def _bare(ax):
    ax.set_xticks([])
    ax.set_yticks([])
    for s in ax.spines.values():
        s.set_visible(False)


def draw_schematic(ax, hue, light):
    """Flat cartoon: an intact element, its two LTRs recombining, the solo-LTR left behind."""
    _bare(ax)
    ax.set_xlim(0, 40)
    ax.set_ylim(0, 52)
    ax.add_patch(Rectangle((0, 0), 40, 52, color="#F0F0F0", lw=0, zorder=0))
    kw = dict(lw=0, zorder=2)

    def tsd(x, y):
        ax.add_patch(Rectangle((x, y - 1.1), 1.6, 2.2, facecolor="white", edgecolor=TSD_C, lw=0.9, zorder=3))

    y = 44
    ax.plot([2, 38], [y, y], color="#333333", lw=0.7, zorder=1)
    tsd(4.2, y)
    ax.add_patch(Rectangle((5.8, y - 1.6), 6, 3.2, color=hue, **kw))
    ax.add_patch(Rectangle((11.8, y - 1.1), 16.4, 2.2, color=light, **kw))
    ax.add_patch(Rectangle((28.2, y - 1.6), 6, 3.2, color=hue, **kw))
    tsd(34.2, y)
    ax.text(20, y + 3.2, "intact element", ha="center", va="bottom", fontsize=6.5)
    ax.text(8.8, y - 2.3, "LTR", ha="center", va="top", fontsize=5.5, color="#333333")
    ax.text(31.2, y - 2.3, "LTR", ha="center", va="top", fontsize=5.5, color="#333333")
    ax.text(5, y - 2.3, "TSD", ha="right", va="top", fontsize=5.5, color="#B07800")
    ax.add_patch(FancyArrowPatch((20, 38.2), (20, 34.6), arrowstyle="-|>", mutation_scale=6, color="#555555", lw=0.6))
    # the two LTRs side by side, the internal region looping away
    y1, y2 = 30.5, 26.5
    ax.add_patch(Rectangle((14, y1 - 1.3), 12, 2.6, color=hue, **kw))
    ax.add_patch(Rectangle((14, y2 - 1.3), 12, 2.6, color=hue, **kw))
    t = np.linspace(-0.5 * np.pi, 0.5 * np.pi, 60)
    ax.plot(26 + 6 * np.cos(t), (y1 + y2) / 2 + 2 * np.sin(t) * 1.0 + 0, color=light, lw=2.2, zorder=1,
            solid_capstyle="butt")
    ax.plot([2, 14], [y1, y1], color="#333333", lw=0.7)
    ax.plot([2, 14], [y2, y2], color="#333333", lw=0.7, alpha=0)
    ax.plot([26, 38], [y2, y2], color="#333333", lw=0.7)
    ax.plot([19, 21], [y1 - 1.6, y2 + 1.6], color="black", lw=0.8, zorder=4)
    ax.plot([19, 21], [y2 + 1.6, y1 - 1.6], color="black", lw=0.8, zorder=4)
    ax.text(20, y1 + 2, "LTRs recombine", ha="center", va="bottom", fontsize=6.5)
    ax.add_patch(FancyArrowPatch((20, 22.6), (20, 19), arrowstyle="-|>", mutation_scale=6, color="#555555", lw=0.6))
    y = 12
    ax.plot([2, 30], [y, y], color="#333333", lw=0.7, zorder=1)
    tsd(9.2, y)
    ax.add_patch(Rectangle((10.8, y - 1.6), 6, 3.2, color=hue, **kw))
    tsd(16.8, y)
    ax.text(13.8, y + 3.2, "solo-LTR", ha="center", va="bottom", fontsize=6.5)
    ax.add_patch(Circle((33.5, y), 2.6, fill=False, edgecolor=light, lw=2))
    ax.text(33.5, y - 4, "circle, lost", ha="center", va="top", fontsize=5.5, color="#333333")


def _nice(x: float) -> float:
    if x <= 0:
        return 1
    p = 10 ** math.floor(math.log10(x))
    return max(m * p for m in (1, 2, 5) if m * p <= x) if x >= p else p


def _bp(v: float) -> str:
    return f"{v / 1e6:g} Mb" if v >= 1e6 else f"{v / 1e3:g} kb" if v >= 1e3 else f"{v:g} bp"


def _mid(name: str, k: int) -> str:
    """A name shortened in the middle to at most k characters."""
    if len(name) <= k:
        return name
    h = (k - 1) // 2
    return name[:k - 1 - h] + "…" + name[len(name) - h:]


def draw_genome(ax, lens, calls, els, ex, nums):
    """Every drawn sequence to scale: solo-LTRs as ticks above, intact elements below, hue by superfamily."""
    seqs = sorted(lens, key=lambda c: -lens[c])
    drawn = seqs[:MAX_SEQS]
    ex_chrom = ex["call"]["chrom"] if ex else None
    if ex_chrom and ex_chrom not in drawn:
        drawn = drawn[:-1] + [ex_chrom]
    rest = [c for c in seqs if c not in drawn]
    drawn.sort(key=lambda c: [int(t) if t.isdigit() else t for t in re.split(r"(\d+)", c)])
    nums["sequences in the genome"] = (len(seqs), "genome .fai")
    nums["sequences drawn in the genome overview"] = (len(drawn), "genome .fai")
    nums["solo-LTRs on sequences not drawn"] = (sum(c["chrom"] in rest for c in calls), "solo.tsv")
    top = max((lens[c] for c in drawn), default=1)
    n = max(len(drawn), 1)
    span = max(n, 2)                    # one or two sequences still get rows of a sensible height
    bottom = span - 0.4 + 0.8           # a strip below the last row for the scale bar
    ax.set_xlim(-0.01 * top, top * 1.01)
    ax.set_ylim(bottom, -0.75)
    _bare(ax)
    row = {c: i for i, c in enumerate(drawn)}
    th = 0.32
    for c in drawn:
        i = row[c]
        ax.add_patch(Rectangle((0, i - 0.045), lens[c], 0.09, color="#BDBDBD", lw=0, zorder=1))
        ax.text(-0.015 * top, i, _mid(c, 14), ha="right", va="center", fontsize=6)
    for which, items, sgn in (("solo", calls, -1), ("intact", els, 1)):
        for s in ("other", "Gypsy", "Copia"):
            segs = []
            for x in items:
                ch = x["chrom"] if which == "solo" else x.chrom
                if ch not in row:
                    continue
                if (x["sup"] if which == "solo" else sup(x.cls)) != s:
                    continue
                pos = (x["start"] + x["end"]) / 2 if which == "solo" else (x.start + x.end) / 2
                y0 = row[ch] + sgn * 0.07
                segs.append(((pos, y0), (pos, y0 + sgn * th)))
            if segs:
                ax.add_collection(LineCollection(segs, colors=HUE[s], linewidths=0.25, alpha=0.8, zorder=2))
    if not calls:
        ax.text(top / 2, -0.6, "no solo-LTR found", ha="center", va="bottom", fontsize=6.5, color="#555555")
    # the scale bar in its own strip below the last row, where no tick can be
    sb = _nice(top / 6)
    yb = n - 1 + 0.07 + th + 0.5
    ax.plot([0, sb], [yb, yb], color="black", lw=0.8, clip_on=False)
    ax.annotate(_bp(sb), xy=(sb, yb), xytext=(3, 0), textcoords="offset points", ha="left", va="center",
                fontsize=6, annotation_clip=False)
    if rest:
        ax.text(top, yb, f"+{len(rest):,} smaller sequences not drawn", ha="right", va="center", fontsize=6,
                color="#555555")
    # direct labels beside the first row, at the middle of its two tick rows, then the superfamily hues
    fig = ax.figure
    row_pt = ax.get_position().height * fig.get_figheight() * 72 / (bottom + 0.75)
    off = max(3.6, (0.07 + th / 2) * row_pt)
    for dy, lab in ((off, "solo-LTRs"), (-off, "intact")):
        ax.annotate(lab, xy=(top * 1.012, 0), xytext=(0, dy), textcoords="offset points", ha="left", va="center",
                    fontsize=6, annotation_clip=False)
    for i, (s, lab) in enumerate((("Copia", "Copia"), ("Gypsy", "Gypsy"), ("other", "other or unknown"))):
        ax.annotate(lab, xy=(top * 1.012, 0), xytext=(0, -off - 11 - 8 * i), textcoords="offset points",
                    color=HUE[s], fontsize=6.5, ha="left", va="center", fontweight="bold", annotation_clip=False)
    if ex:
        c = ex["call"]
        pos = (c["start"] + c["end"]) / 2
        r = row[c["chrom"]]
        ax.plot([pos], [r - 0.47], marker="v", color="black", ms=3.5, zorder=5, clip_on=False)
        ax.plot([pos, pos], [r + 0.45, bottom], color="#9A9A9A", lw=0.5, ls=":", zorder=0)
        return bottom, pos
    return None


def _glyph(ax, y, a, b, l5, l3, hue, light, flip, center, h=0.34, ltr_only=False):
    """An element drawn in its own orientation: x = (pos - center) * (-1 if flip else 1)."""
    X = (lambda p: (center - p)) if flip else (lambda p: (p - center))
    x0, x1 = sorted((X(a), X(b)))
    if ltr_only:
        ax.add_patch(Rectangle((x0, y - h / 2), x1 - x0, h, color=hue, lw=0, zorder=3))
        return [(x0, x1)]
    p, q = sorted((X(a + l5), X(a)))
    r, s = sorted((X(b - l3), X(b)))
    ax.add_patch(Rectangle((x0, y - h * 0.32), x1 - x0, h * 0.64, color=light, lw=0, zorder=2))
    ax.add_patch(Rectangle((p, y - h / 2), q - p, h, color=hue, lw=0, zorder=3))
    ax.add_patch(Rectangle((r, y - h / 2), s - r, h, color=hue, lw=0, zorder=3))
    return sorted([(p, q), (r, s)])


def draw_example(ax, fa, lens, ex, calls, els, nums):
    """The typical solo-LTR under its nearest intact relative, one bp scale, each in its own orientation."""
    c, e = ex["call"], ex["rel"]
    s_ = ex["call"]["sup"]
    hue, light = HUE[s_], LIGHT[s_]
    elen = e.end - e.start
    fl = max(400, int(0.12 * elen))
    half = elen / 2 + fl
    ax.set_xlim(-half, half)
    ax.set_ylim(1.75, -0.55)
    _bare(ax)
    rc, sc = (e.start + e.end) / 2, (c["start"] + c["end"]) / 2
    rflip, sflip = ex["rel_strand"] == "-", c["strand"] == "-"
    ytop, ybot = 0, 1.2

    def context(y, chrom, center, flip, skip):
        lo, hi, k = center - half, center + half, 0
        X = (lambda p: (center - p)) if flip else (lambda p: (p - center))
        for o in els:
            if o.chrom == chrom and o.end > lo and o.start < hi and o is not skip:
                a, b = sorted((X(max(o.start, lo)), X(min(o.end, hi))))
                ax.add_patch(Rectangle((a, y - 0.11), b - a, 0.22, color="#C8C8C8", lw=0, zorder=1))
                k += 1
        for o in calls:
            if o["chrom"] == chrom and o["end"] > lo and o["start"] < hi and o is not skip:
                a, b = sorted((X(max(o["start"], lo)), X(min(o["end"], hi))))
                ax.add_patch(Rectangle((a, y - 0.15), b - a, 0.3, color="#A0A0A0", lw=0, zorder=1))
                k += 1
        a, b = sorted((X(max(0, lo)), X(min(lens[chrom], hi))))
        ax.plot([a, b], [y, y], color="#333333", lw=0.7, zorder=0)
        return k

    ex["context"] = context(ytop, e.chrom, rc, rflip, e) + context(ybot, c["chrom"], sc, sflip, c)
    rl = _glyph(ax, ytop, e.start, e.end, e.l5, e.l3, hue, light, rflip, rc)
    sl = _glyph(ax, ybot, c["start"], c["end"], 0, 0, hue, light, sflip, sc, ltr_only=True)[0]
    for (p, q) in rl:
        ax.add_patch(Polygon([(p, ytop + 0.18), (q, ytop + 0.18), (sl[1], ybot - 0.18), (sl[0], ybot - 0.18)],
                             closed=True, color=light, alpha=0.55, lw=0, zorder=0))
    strand = lambda st: "+" if st == "+" else "−"
    for y, name, ch, a, b, st in ((ytop, "intact relative", e.chrom, e.start, e.end, ex["rel_strand"]),
                                  (ybot, "solo-LTR", c["chrom"], c["start"], c["end"], c["strand"])):
        ax.annotate(name, xy=(0, y), xycoords=("axes fraction", "data"), xytext=(-4, 3), textcoords="offset points",
                    ha="right", va="bottom", fontsize=6.5)
        ax.annotate(f"{_mid(ch, 24)} ({strand(st)})\n{a + 1:,}-{b:,}", xy=(0, y), xycoords=("axes fraction", "data"),
                    xytext=(-4, -1), textcoords="offset points", ha="right", va="top", fontsize=5.5, color="#555555",
                    linespacing=1.1)
    sb = _nice(half / 3)
    ax.plot([half - sb, half], [1.68, 1.68], color="black", lw=0.8, clip_on=False)
    ax.text(half - sb / 2, 1.62, _bp(sb), ha="center", va="bottom", fontsize=6)
    return sl, ybot


def _ends(fa, lens, chrom, a, b, strand, fl=12, k=15):
    """(left flank + first k LTR bases, last k LTR bases + right flank) in the element's orientation."""
    L = _get(fa, lens, chrom, a - fl, a + k)
    R = _get(fa, lens, chrom, b - k, b + fl)
    return (L, R) if strand != "-" else (revcomp(R), revcomp(L))


def draw_bases(ax, fa, lens, ex):
    """The solo-LTR's two ends at base-pair scale under the same bases of its relative's two LTRs."""
    c, e = ex["call"], ex["rel"]
    fl, k = 12, 15
    hue = HUE[c["sup"]]
    rows = [("intact relative", *_ends(fa, lens, e.chrom, e.start, e.end, ex["rel_strand"]), e.end - e.start - 2 * k),
            ("solo-LTR", *_ends(fa, lens, c["chrom"], c["start"], c["end"], c["strand"]), c["end"] - c["start"] - 2 * k)]
    gap = 9
    n = 2 * (fl + k) + gap
    ax.set_xlim(-0.5, n - 0.5)
    ax.set_ylim(2.2, -0.9)
    _bare(ax)
    ys = [0, 1.25]
    for (name, L, R, mid), y in zip(rows, ys):
        ax.annotate(name, xy=(0, y), xycoords=("axes fraction", "data"), xytext=(-4, 0), textcoords="offset points",
                    ha="right", va="center", fontsize=6.5)
        seq = L + " " * gap + R
        for i, ch in enumerate(seq):
            if ch == " ":
                continue
            ltr = fl <= i < fl + k or fl + k + gap <= i < fl + 2 * k + gap
            if ltr:
                ax.add_patch(Rectangle((i - 0.5, y - 0.36), 1, 0.72, color=hue, lw=0, zorder=1))
            ax.text(i, y, ch, ha="center", va="center", fontsize=6.2, family=MONO, color="white" if ltr else "#222222",
                    zorder=2)
        for x0 in (fl - TSD, fl + 2 * k + gap):
            ax.add_patch(Rectangle((x0 - 0.5, y - 0.4), TSD, 0.8, facecolor=TSD_C, alpha=0.3, edgecolor="none", zorder=0))
            ax.add_patch(Rectangle((x0 - 0.5, y - 0.4), TSD, 0.8, fill=False, edgecolor=TSD_C, lw=0.8, zorder=3))
        ax.text(fl + k + gap / 2 - 0.5, y, f"… {mid:,} bp …", ha="center", va="center", fontsize=6, color="#555555")
    a, b = rows[0][1] + " " * gap + rows[0][2], rows[1][1] + " " * gap + rows[1][2]
    for i, (x, y) in enumerate(zip(a, b)):
        ltr = fl <= i < fl + k or fl + k + gap <= i < fl + 2 * k + gap
        if ltr and x == y and x != "N":
            ax.plot([i, i], [ys[0] + 0.45, ys[1] - 0.45], color="#9A9A9A", lw=0.5)
    for x0 in (fl - TSD, fl + 2 * k + gap):
        ax.text(x0 + TSD / 2 - 0.5, -0.5, "TSD", ha="center", va="bottom", fontsize=6, color="#B07800")
    ax.text(fl + k / 2 - 0.5, -0.5, "LTR start", ha="center", va="bottom", fontsize=6)
    ax.text(fl + k + gap + k / 2 - 0.5, -0.5, "LTR end", ha="center", va="bottom", fontsize=6)
    return fl, k, gap


def _prefix(names: list[str]) -> str:
    """The run's own prefix of family names (up to an underscore), when at least 90% of them carry it."""
    if not names:
        return ""
    first = Counter(n[:n.rfind("_") + 1] for n in names if "_" in n).most_common(1)
    if not first or first[0][1] < 0.9 * len(names):
        return ""
    return first[0][0]


def _short(name: str, pre: str) -> str:
    return name[len(pre):] if pre and name.startswith(pre) and len(name) > len(pre) else name


# ------------------------------------------------------------------------------------------------------ legend

def legend_text(N: dict, ex, prefix) -> tuple[str, list[tuple[str, str]], str]:
    """The legend, written from the run's own numbers."""
    g = lambda k: N[k][0]
    n = g("solo-LTRs called (high and medium confidence)")
    head = (f"Recombination between the two LTRs of a retrotransposon removes its internal region and leaves a single "
            f"LTR behind. This genome holds {n:,} such solo-LTRs")
    if n and "intact elements with a TSD (%)" in N:
        head += (f", and {g('solo-LTRs with a TSD (%)'):.0f}% of them lie inside a target-site duplication (TSD), the "
                 f"footprint of the original insertion, against {g('shifted control with a TSD (%)'):.0f}% expected by "
                 f"chance and {g('intact elements with a TSD (%)'):.0f}% for intact elements.")
    else:
        head += ", so the panels that show solo-LTRs are empty."
    P = [("A", "An intact element has one LTR at each end, inside a TSD. When its two LTRs recombine, the internal "
               "region is lost as a circle and a single LTR stays behind, still inside the TSD.")]
    d, t = g("sequences drawn in the genome overview"), g("sequences in the genome")
    s = (f"Solo-LTRs (ticks above each sequence) and {g('intact elements'):,} intact elements (below), colored by "
         f"superfamily, along the {'' if d == t else f'{d} largest '}sequences to scale.")
    if d < t:
        s += (f" {t - d:,} smaller sequences, holding {g('solo-LTRs on sequences not drawn'):,} solo-LTRs, are "
              f"not drawn.")
    if ex:
        s += " The triangle marks the solo-LTR shown in C and D."
    P.append(("B", s))
    if ex:
        c = ex["call"]
        P.append(("C", f"A typical solo-LTR ({c['len']:,} bp, family {_short(c['family'], prefix)}) below the intact "
                       f"element of its family whose LTRs it matches best ({100 * ex['ident']:.0f}% identical), both "
                       f"drawn 5′ to 3′ at one scale. Shaded links join the solo-LTR to both LTRs."
                       + (" Gray boxes are other elements nearby." if ex.get("context") else "")))
        P.append(("D", "Both ends of that solo-LTR, base by base, under the two outer ends of its relative. Each copy "
                       "sits inside its own TSD (orange), and the flanks differ because the two inserted at different "
                       "places. Gray bars join identical LTR bases."))
    note = (f"Drawn are the solo-LTRs called with high or medium confidence. {g('low-confidence candidates (not drawn)'):,} "
            f"weaker candidates are left out, and {g('copies of the solo-LTRs called (not drawn again)'):,} copies of the "
            f"solo-LTRs called, the same LTR again with the same DNA on both sides, are not drawn again.")
    if n and not ex:
        note += " No solo-LTR passed the checks for a worked example, so none is shown."
    return head, P, note


def _wrap(fig, text, width_in, size, renderer, **kw):
    words, lines, cur = text.split(), [], ""
    t = fig.text(0, 0, "", fontsize=size, **kw)
    for w in words:
        trial = (cur + " " + w).strip()
        t.set_text(trial)
        if t.get_window_extent(renderer).width / fig.dpi > width_in and cur:
            lines.append(cur)
            cur = w
        else:
            cur = trial
    if cur:
        lines.append(cur)
    t.remove()
    return lines


def legend_page(head, paras, note, prov):
    """One page as wide as the figure, its height fitted to the text."""
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    size, lh, small = 10, 10 * 1.32 / 72, 7.5 * 1.32 / 72      # inches per line
    fig = Figure(figsize=(WIDTH * MM, 2))
    FigureCanvasAgg(fig)
    r = fig.canvas.get_renderer()
    pad, ind = 0.08, 0.2
    W = WIDTH * MM - 2 * pad
    blocks = [("", _wrap(fig, head, W, size, r), lh)] + [(k, _wrap(fig, t, W - ind, size, r), lh) for k, t in paras]
    blocks += [("", _wrap(fig, note, W, size, r), lh), ("", _wrap(fig, prov, W, 7.5, r), small)]
    gap = lh * 0.4
    H = 2 * pad + sum(len(b[1]) * b[2] for b in blocks) + gap * (len(blocks) - 1)
    fig.set_size_inches(WIDTH * MM, H)
    y = H - pad
    for i, (k, lines, h) in enumerate(blocks):
        last = i == len(blocks) - 1
        if k:
            fig.text(pad / (WIDTH * MM), y / H, k, fontsize=size, fontweight="bold", va="top", ha="left")
        for ln in lines:
            fig.text((pad + (ind if k else 0)) / (WIDTH * MM), y / H, ln, fontsize=7.5 if last else size, va="top",
                     ha="left", color="#444444" if last else "black")
            y -= h
        y -= gap
    return fig


# --------------------------------------------------------------------------------------------------------- main

def _fonts() -> None:
    """Arial or Liberation fonts installed on the system but missing from matplotlib's cache are added for this run."""
    from matplotlib import font_manager as fm
    have = {f.name for f in fm.fontManager.ttflist}
    if {"Liberation Sans", "Arial"} & have and {"Liberation Mono", "Courier New"} & have:
        return
    for p in fm.findSystemFonts():
        b = os.path.basename(p).lower()
        if b.startswith(("liberationsans-", "liberationmono-", "arial")):
            try:
                fm.fontManager.addfont(p)
            except (OSError, RuntimeError, ValueError):
                pass


def figure(out: str, genome: str, ltr: str) -> None:
    """Write figure.pdf, figure.png and figure_numbers.tsv into `out` from the tables already there.

    The worked example is the solo-LTR whose length and age sit nearest the medians of all calls (distance in
    percentiles), among high-confidence calls with an exact TSD, TG..CA ends, outside other elements, with one copy,
    of a family with at least 3 intact elements; it must have an identical TSD in the genome and a relative with both
    LTRs. When none passes, the TG..CA rule and then the family-size rule are dropped; when still none passes, the
    example panels are left out."""
    _fonts()
    quiet = logging.getLogger("matplotlib.font_manager")
    level = quiet.level
    quiet.setLevel(logging.ERROR)
    try:
        with rc_context(STYLE):
            _figure(out, genome, ltr)
    finally:
        quiet.setLevel(level)


def _figure(out: str, genome: str, ltr: str) -> None:
    D = load(out, genome, ltr)
    calls, els, fams = D["calls"], D["els"], D["fams"]
    fa = open_fasta(genome)
    lens = dict(zip(fa.references, fa.lengths))
    calls.sort(key=lambda c: (c["age"] is None, c["age"] if c["age"] is not None else 0, c["chrom"], c["start"]))
    N: dict[str, tuple] = {}
    n = len(calls)
    N["solo-LTRs called (high and medium confidence)"] = (n, "solo.tsv")
    N["high confidence"] = (D["labels"].get("high", 0), "solo.tsv")
    N["medium confidence"] = (D["labels"].get("medium", 0), "solo.tsv")
    N["low-confidence candidates (not drawn)"] = (D["labels"].get("low", 0), "solo.tsv")
    N["copies of the solo-LTRs called (not drawn again)"] = (D["copies_called"], "solo.tsv")
    N["intact elements"] = (len(els), "--ltr elements")
    # TSD evidence
    has, has_ctl = tsd_found(fa, lens, [(c["chrom"], c["start"], c["end"]) for c in calls])
    el_sites = [(e.chrom, e.start, e.end) for e in els if e.chrom in lens]
    el_has, _ = tsd_found(fa, lens, el_sites)
    k = sum(c["tsd"] != "." for c in calls)
    if n:
        lo, hi = _ci(k, n)
        N["solo-LTRs with a TSD"] = (k, "solo.tsv tsd column")
        N["solo-LTRs with a TSD (%)"] = (100 * k / n, "solo.tsv tsd column")
        N["solo-LTRs with a TSD, 95% interval low (%)"] = (100 * lo, "solo.tsv; Wilson interval")
        N["solo-LTRs with a TSD, 95% interval high (%)"] = (100 * hi, "solo.tsv; Wilson interval")
        N["solo-LTRs with a TSD, recomputed from the genome (%)"] = (100 * has.mean(), "genome at solo.tsv ends")
        kc = int(has_ctl.sum())
        lo, hi = _ci(kc, n)
        N["shifted control with a TSD (%)"] = (100 * kc / n, f"genome at solo.tsv ends, right flank +{SHIFT} bp")
        N["shifted control with a TSD, 95% interval (%)"] = (f"{100 * lo:.1f}-{100 * hi:.1f}", "same")
        if kc:
            N["TSD share, solo-LTRs over shifted control (fold)"] = ((k / n) / (kc / n), "solo.tsv; genome")
    if len(el_sites):
        ki = int(el_has.sum())
        lo, hi = _ci(ki, len(el_sites))
        N["intact elements with a TSD (%)"] = (100 * ki / len(el_sites), "genome at --ltr element ends")
        N["intact elements with a TSD, 95% interval (%)"] = (f"{100 * lo:.1f}-{100 * hi:.1f}", "same")
    else:
        N["intact elements with a TSD (%)"] = (float("nan"), "no intact elements")
    ex = pick_example(fa, lens, calls, fams, els) if n else None
    if ex:
        c, e = ex["call"], ex["rel"]
        N["example solo-LTR"] = (f"{c['chrom']}:{c['start'] + 1}-{c['end']}({c['strand']})", "solo.tsv")
        N["example family"] = (c["family"], "solo.tsv")
        N["example length (bp)"] = (c["len"], "solo.tsv")
        N["example age"] = (c["age"], "solo.tsv")
        N["example TSD"] = (c["tsd"], "solo.tsv")
        N["example selection rule"] = (ex["rule"], "plot.py")
        N["example relative"] = (f"{e.chrom}:{e.start + 1}-{e.end}", "--ltr elements")
        N["example identity to relative's LTR (%)"] = (round(100 * ex["ident"], 1), "genome, edlib global alignment")
        N["median length of all solo-LTRs (bp)"] = (float(np.median([x["len"] for x in calls])), "solo.tsv")
    hue_sup = ex["call"]["sup"] if ex else "other"

    # ------------------------------------------------------------------ layout (mm from the top left)
    top_h, ex_h, bp_h = 51, 21, 14
    H = 2 + top_h + (6 + ex_h + 6 + bp_h if ex else 0) + 2
    pg = Page(H)
    letters = iter("ABCD")
    y = 2
    aA = pg.ax(4, y + 4, 36, top_h - 4)
    draw_schematic(aA, HUE[hue_sup], LIGHT[hue_sup])
    pg.letter(next(letters), 0, y)
    aB = pg.ax(58, y + 4, 94, top_h - 4)
    mark = draw_genome(aB, lens, calls, els, ex, N)
    pg.letter(next(letters), 46, y)
    if ex:
        y += top_h + 6
        aC = pg.ax(38, y, 140, ex_h)
        sl, ybot = draw_example(aC, fa, lens, ex, calls, els, N)
        pg.letter(next(letters), 0, y - 2)
        if mark:
            r, pos = mark
            xl, xr = aC.get_xlim()
            pg.connect(aB, (pos, r), aC, (xl, -0.55))
            pg.connect(aB, (pos, r), aC, (xr, -0.55))
        y += ex_h + 6
        aD = pg.ax(38, y, 140, bp_h)
        fl, k_, gap = draw_bases(aD, fa, lens, ex)
        pg.letter(next(letters), 0, y - 3)
        pg.connect(aC, (sl[0], ybot + 0.17), aD, (fl - TSD - 0.5, -0.9))
        pg.connect(aC, (sl[1], ybot + 0.17), aD, (fl + 2 * k_ + gap + TSD - 0.5, -0.9))

    # ---------------------------------------------------------------------------------- legend, files
    head, paras, note = legend_text(N, ex, _prefix([f["family"] for f in fams]))
    prov = (f"Analysis: {socket.gethostname()}:{os.path.abspath(out)} · Script: ltr_solo {__version__} "
            f"(ltr_solo/plot.py) · {datetime.date.today().isoformat()}")
    leg = legend_page(head, paras, note, prov)
    with PdfPages(os.path.join(out, "figure.pdf")) as pdf:
        pdf.savefig(pg.fig)
        pdf.savefig(leg)
    pg.fig.savefig(os.path.join(out, "figure.png"), dpi=300)
    with open(os.path.join(out, "figure_numbers.tsv"), "w") as fo:
        fo.write("number\tvalue\tsource\n")
        for k_, (v, src) in N.items():
            if isinstance(v, float):
                v = "NA" if v != v else f"{v:.4g}"
            fo.write(f"{k_}\t{v}\t{src}\n")
