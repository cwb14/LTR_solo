"""Readers and writers. Inside the program every interval is 0-based half-open; conversion happens only here."""
from __future__ import annotations

import glob
import gzip
import logging
import os
import re
from dataclasses import dataclass

import pysam

_COMP = str.maketrans("ACGTNRYKMBVDHacgtnrykmbvdh", "TGCANYRMKVBHDtgcanyrmkvbhd")
log = logging.getLogger("ltr_solo")
_ID = re.compile(r"^(.+):(\d+)-(\d+)(?:#(.*))?$")


class InputError(Exception):
    """A problem with the user's files; shown as one line."""


def revcomp(s: str) -> str:
    return s.translate(_COMP)[::-1]


@dataclass(slots=True)
class Element:
    chrom: str
    start: int          # 0-based half-open
    end: int
    l5: int             # length of the left LTR in genome order (equal to the right one when only one is known)
    l3: int
    strand: str = "."
    family: str = "."
    cls: str = "LTR/unknown/unknown"
    k2p: float | None = None
    domains: bool = False
    nested: bool = False    # holds another element or sits in one

    @property
    def name(self) -> str:
        return f"{self.chrom}:{self.start + 1}-{self.end}"

    @property
    def classified(self) -> bool:
        p = self.cls.split("/")
        return len(p) > 1 and p[1].lower() not in ("unknown", "", ".", "na")


def open_fasta(path: str) -> pysam.FastaFile:
    if not os.path.exists(path):
        raise InputError(f"genome not found: {path}")
    if not os.path.exists(path + ".fai") and not os.access(os.path.dirname(os.path.abspath(path)), os.W_OK):
        raise InputError(f"{path} has no index (.fai) and its folder cannot be written; run `samtools faidx` on it, or copy "
                         "the genome to a folder you can write")
    try:
        return pysam.FastaFile(path)
    except (OSError, ValueError) as ex:
        raise InputError(f"cannot read {path} as FASTA; a .gz genome must be bgzip-compressed ({ex})") from ex


def peel_tables(prefix: str) -> list[str]:
    return sorted(glob.glob(glob.escape(prefix) + "_depth[0-9]*_clean_ltr.tsv"))


def read_peel(prefix: str) -> list[Element]:
    """LTR_peel tables <prefix>_depth<N>_clean_ltr.tsv (1-based closed ids)."""
    files = peel_tables(prefix)
    if not files:
        raise InputError(f"no LTR_peel tables {prefix}_depth*_clean_ltr.tsv")
    out, seen, bad = [], set(), 0
    for f in files:
        with open(f) as fh:
            head = fh.readline().lstrip("#").rstrip("\n").split("\t")
            need = {"seq_id", "ltr5_len", "ltr3_len"}
            if not need <= set(head):
                raise InputError(f"{f}: columns {', '.join(sorted(need - set(head)))} missing; made by an old LTR_peel?")
            for line in fh:
                d = dict(zip(head, line.rstrip("\n").split("\t")))
                m = _ID.match(d["seq_id"])
                if not m or d["seq_id"] in seen:
                    continue
                seen.add(d["seq_id"])
                try:
                    out.append(Element(m[1], int(m[2]) - 1, int(m[3]), int(d["ltr5_len"]), int(d["ltr3_len"]),
                                       d.get("strand", "."), d.get("family", "."), m[4] or "LTR/unknown/unknown",
                                       _num(d.get("k2p")), d.get("domains", ".") not in (".", "", "NA"),
                                       d.get("nest_status", ".") not in (".", "")))
                except (KeyError, ValueError):
                    bad += 1
    if bad:
        log.warning("%d rows of the LTR_peel tables could not be read and are skipped", bad)
    if bad and not out:
        raise InputError(f"no row of the LTR_peel tables {prefix}_depth*_clean_ltr.tsv could be read")
    return out


_SUPER = {"copia": "Copia", "ty1": "Copia", "ty1/copia": "Copia", "ty1_copia": "Copia", "gypsy": "Gypsy", "ty3": "Gypsy",
          "ty3/gypsy": "Gypsy", "ty3_gypsy": "Gypsy"}


def superfamily(cls: str) -> str:
    """'Copia', 'Gypsy' or 'other' from a classification such as LTR/Gypsy/Tekay."""
    p = (cls or "").split("/")
    s = _SUPER.get(p[1].lower(), "") if len(p) > 1 else ""
    return s if s in ("Copia", "Gypsy") else "other"


def _class(raw: str) -> str:
    """LTR/<superfamily>/<clade> from 'LTR/Gypsy' (EDTA, LTR_retriever) or 'Class_I|LTR|Ty3/gypsy|chromovirus|Tekay'
    (DANTE_LTR); 'unknown' for what is not given."""
    f = [x for x in re.split(r"[|]", raw) if x] if "|" in raw else raw.split("/")
    f = [x for x in f if x.lower() not in ("class_i", "ltr")]
    sup = _SUPER.get(f[0].lower(), f[0]) if f else "unknown"
    clade = f[-1] if len(f) > 1 else "unknown"
    return f"LTR/{sup}/{clade}"


def read_gff3(path: str) -> list[Element]:
    """Intact LTR retrotransposons from a GFF3 (1-based closed) of EDTA, LTR_retriever, DANTE_LTR or LTRharvest: every
    feature with exactly two long_terminal_repeat children is one element."""
    feats: dict[str, dict] = {}
    ltrs: dict[str, list[tuple[str, int, int]]] = {}
    kids: dict[str, set[str]] = {}
    bad = 0
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt") as fh:
        for line in fh:
            if line.startswith("##FASTA"):
                break
            if line.startswith("#") or not line.strip():
                continue
            c = line.rstrip("\n").split("\t")
            if len(c) < 9:
                raise InputError(f"{path}: not GFF3 (a line has {len(c)} columns)")
            att = dict(x.split("=", 1) for x in c[8].split(";") if "=" in x)
            if "ID" in att:
                feats[att["ID"]] = {"strand": c[6], "type": c[2], **att}
            for par in att.get("Parent", "").split(","):
                if not par:
                    continue
                kids.setdefault(par, set()).add(c[2])
                if c[2] == "long_terminal_repeat":
                    try:
                        ltrs.setdefault(par, []).append((c[0], int(c[3]) - 1, int(c[4])))
                    except ValueError:
                        bad += 1
    if bad:
        log.warning("%d lines of %s have coordinates that are not numbers and are skipped", bad, path)
    out = []
    for par, v in ltrs.items():
        v.sort()
        if len(v) != 2 or v[0][0] != v[1][0] or v[0][2] > v[1][1]:
            continue
        a = feats.get(par, {})
        if "Parent" in a:                               # LTR_retriever: the element's own parent holds nothing more
            a = {**feats.get(a["Parent"], {}), **a}
        cl = a.get("Classification") or a.get("classification") or a.get("Final_Classification") or "LTR/unknown"
        if "LTR" not in cl.upper():
            continue
        ident = _num(a.get("ltr_identity") or a.get("LTR_Identity"))
        if ident is not None and ident > 1:
            ident /= 100                                # DANTE_LTR gives percent
        name = a.get("Name", ".")
        out.append(Element(v[0][0], v[0][1], v[1][2], v[0][2] - v[0][1], v[1][2] - v[1][1],
                           a.get("strand", ".") if a.get("strand") in ("+", "-") else ".",
                           name if name and "|" not in name and "/" not in name else ".", _class(cl),
                           None if ident is None else max(0.0, 1 - ident), "protein_domain" in kids.get(par, ()), False))
    return out


def read_elements(arg: str) -> list[Element]:
    """Intact elements from --ltr: a GFF3 file, or an LTR_peel output prefix. Sorted by position, so that the order of
    the rows in the annotation cannot change the result."""
    gff = re.search(r"\.gff3?(\.gz)?$", arg, re.I)
    if gff and not os.path.isfile(arg) and not peel_tables(arg):
        raise InputError(f"annotation not found: {arg}")
    if os.path.isfile(arg) and gff:
        els = read_gff3(arg)
        if not els:
            raise InputError(f"{arg}: no LTR retrotransposon with two long_terminal_repeat features")
    else:
        els = read_peel(arg)
    return sorted(els, key=lambda e: (e.chrom, e.start, e.end, e.l5, e.l3, e.strand, e.family, e.cls))


def _num(x: str | None) -> float | None:
    try:
        return float(x)  # type: ignore[arg-type]
    except (TypeError, ValueError):
        return None
