# Benchmarks

All runs used the defaults and 32 threads on a shared 256-core server, unless a table says otherwise. The scorers are in `benchmarks/`.

## 1. Simulated genomes (PrinTE)

Six genomes of 360 to 380 Mb simulated with [PrinTE](https://github.com/cwb14/PrinTE), each with about 20,000 intact elements annotated by LTR_peel. Every insertion, deletion and solo-LTR is recorded. Two genomes (`k0`, `k2`) were used while building the tool. The other four were scored once, on the final code.

A call is right when it overlaps a true solo-LTR by at least 90% in both directions. One row per insertion: copies of a solo-LTR in duplicated DNA are not counted again. "Stated" is the share of real calls the tool itself reported for that level.

| Genome | Used in development | Level | Calls | Precision | Stated | Recall |
|---|---|---|---|---|---|---|
| k0 | yes | high | 7,756 | 0.981 | 0.988 | 0.709 |
| | | high + medium | 10,134 | 0.932 | 0.938 | 0.879 |
| k2 | yes | high | 11,415 | 0.983 | 0.990 | 0.738 |
| | | high + medium | 14,667 | 0.920 | 0.936 | 0.887 |
| k0b | no | high | 8,194 | 0.976 | 0.987 | 0.744 |
| | | high + medium | 10,781 | 0.911 | 0.934 | 0.914 |
| k0c | no | high | 8,746 | 0.963 | 0.985 | 0.787 |
| | | high + medium | 10,749 | 0.905 | 0.946 | 0.909 |
| s50 | no | high | 3,575 | 0.978 | 0.988 | 0.660 |
| | | high + medium | 5,209 | 0.888 | 0.899 | 0.873 |
| L1 | no | high | 3,070 | 0.983 | 0.994 | 0.496 |
| | | high + medium | 5,590 | 0.877 | 0.852 | 0.805 |

In `s50` only half of the removed elements leave a solo-LTR, and in `L1` long LTRs recombine more often. One chromosome of each (chr6, chr2) is left out because the simulator's records and sequence disagree there.

The medium level alone is 0.65 to 0.75 precise in the held-out genomes (stated 0.68 to 0.77). The low level is 0.29 to 0.61 precise (stated 0.21 to 0.25), so the tool understates it.

What the wrong high + medium calls are (k0b): 556 complete LTRs inside element fragments left by deletions, 250 LTRs of intact elements, 152 solo-LTRs called with ends more than 10% off, 2 elsewhere.

```bash
python benchmarks/score_printe.py <out>/solo.tsv <simulation>/truth/elements.tsv [--exclude chr6]
```

soloLTRseeker (default settings) on the two development genomes, scored the same way:

| Genome | Tool | Calls | Precision | Recall |
|---|---|---|---|---|
| k0 | soloLTRseeker | 5,463 | 0.974 | 0.496 |
| k0 | LTR_solo, high | 7,756 | 0.981 | 0.709 |
| k2 | soloLTRseeker | 8,281 | 0.985 | 0.537 |
| k2 | LTR_solo, high | 11,415 | 0.983 | 0.738 |

## 2. Rice with planted solo-LTRs

802 intact elements of rice (Nipponbare) that carry protein domains were rewritten in place as solo-LTRs, with the crossover at a random point of their own two LTRs, and removed from the annotation. Another 405 were turned into truncated elements (one LTR and part of the internal region) and 204 into partial LTRs (50 to 90% of one LTR). The rest of the genome is untouched, so precision cannot be scored here, only recall and the decoys.

| | Calls | Recall, all 802 | Recall, well-bounded source LTRs (475) | Truncated decoys called | Partial decoys called |
|---|---|---|---|---|---|
| soloLTRseeker | 4,176 | 0.416 | 0.592 | 8 / 405 | 0 / 204 |
| LTR_solo, high | 8,185 | 0.582 | 0.783 | 33 / 405 | 29 / 204 |
| LTR_solo, high + medium | 13,021 | 0.623 | 0.846 | 41 / 405 | 34 / 204 |

"Well-bounded" are planted solo-LTRs whose source element had LTR ends that agree with its family. Recall falls with age: 0.88 for LTR-pair divergence below 0.02, 0.83 for 0.02 to 0.05, 0.76 for 0.05 to 0.1 (high + medium). Of the 41 truncated decoys with a call, 27 have only LTRs of another family called inside the planted element, which may be real nested solo-LTRs. Of the 802 planted solo-LTRs, 61 are rejected for internal sequence beside them. In 52 of these the LTR as placed is at least 30 bp shorter than the planted piece: the source element's annotated LTR is longer than its family's library LTR, so the planted piece carries sequence the library counts as internal.

```bash
python benchmarks/plant.py --help
python benchmarks/score.py <out>/solo.tsv truth.tsv --source <LTR_peel prefix> --after <planted prefix>
```

## 3. Sister species

*Oryza longiglumis* and *O. ridleyi* are sister tetraploids. Where *O. ridleyi* has an intact element and *O. longiglumis* has a single LTR at the same site, that LTR is a solo-LTR proven by descent. The sites come from whole-genome alignment of the two assemblies and were not used to build the tool, except that its scores led to two changes in how internal sequence beside an LTR is recognized (it must come from the same kind of element, and it is placed by the ends of its own library entry); the numbers below are after those changes.

| Site in *O. longiglumis* | Sites | Called (high or medium, or a copy of one) |
|---|---|---|
| Solo-LTR with a TSD | 581 | 55% (another 9% called with ends that differ) |
| Solo-LTR without a TSD | 248 | 20% (another 21% called with ends that differ) |
| Intact element, an end LTR called | 16,875 | 2.5% |
| of these, in the input annotation | 12,736 | 0.8% |
| of these, missed by the annotation | 1,999 | 7.5% |

Misses among the 581: 12% were less than 90% complete, 15% had internal sequence next to them, 8% were not found by the search.

## 4. Ages

Every run tests its own ages: one LTR of an intact element is dated with its partner hidden and compared with the divergence of the element's own LTR pair.

| Genome | Elements tested | Median estimate / true | 80% of estimates between | Within 2-fold |
|---|---|---|---|---|
| Simulated (six genomes) | about 2,000 each | 0.93 to 0.99 | 0.5 and 1.4 | 87 to 91% |
| Rice | 1,762 | 1.15 | 0.40 and 2.92 | 67% |
| *Arabidopsis thaliana* | 315 | 1.18 | 0.57 and 3.46 | 70% |
| *Oryza longiglumis* | 1,835 | 0.69 | 0.32 and 1.27 | 73% |
| Zebra finch | 1,222 | 0.62 | 0.02 and 2.00 | 45% |

Young elements tend to be read too old and old ones too young. Real genomes are harder than simulated ones because the same sites mutate again and again.

## 5. Run time

| Genome | Size | Intact elements | Solo-LTRs (high + medium) | Wall time | Peak memory |
|---|---|---|---|---|---|
| *Arabidopsis thaliana* | 120 Mb | 1,082 | 1,140 | 48 s | 0.21 GB |
| Rice | 386 Mb | 6,379 | 14,071 | 5 min 25 s (7 min 55 s on 16 threads) | 0.42 GB |
| Zebra finch | 1.14 Gb | 5,370 | 27,073 | 7 min 46 s | 0.62 GB |
| *Oryza longiglumis* | 1.15 Gb | 28,930 | 41,297 | 53 min on 48 threads | 3.7 GB |
| soloLTRseeker on simulated k0 (8 threads) | 374 Mb | 19,695 | 5,463 | 22 min | 1.8 GB |
| LTR_solo on simulated k0 | 374 Mb | 19,695 | 10,134 | 5 min 14 s | 0.27 GB |

Run time grows with genome size times library size. Maize was not completed: chromosome 1 (308 Mb, library of 23,321 LTRs) was 40% searched after 24 minutes on 80 threads.

Rice run on 32 and on 16 threads gave identical tables.
