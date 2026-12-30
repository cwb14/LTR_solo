# Benchmarks

All runs used the defaults on a shared 256-core server, with 16 or 32 threads (the result does not depend on the number). The scorers are in `benchmarks/`.

## 1. Simulated genomes (PrinTE)

Six genomes of 360 to 380 Mb simulated with [PrinTE](https://github.com/cwb14/PrinTE), each with about 20,000 intact elements annotated by LTR_peel. Every insertion, deletion and solo-LTR is recorded. Two genomes (`k0`, `k2`) were used while building the tool. No rule was chosen on the other four.

A call is right when it overlaps a true solo-LTR by at least 90% in both directions. One row per insertion: copies of a solo-LTR (the same LTR again with the same DNA on both sides) are not counted again. "Stated" is the share of real calls the tool itself reported for that level.

| Genome | Used in development | Level | Calls | Precision | Stated | Recall |
|---|---|---|---|---|---|---|
| k0 | yes | high | 8,021 | 0.986 | 0.995 | 0.737 |
| | | high + medium | 10,776 | 0.931 | 0.962 | 0.935 |
| k2 | yes | high | 11,561 | 0.991 | 0.996 | 0.753 |
| | | high + medium | 14,956 | 0.933 | 0.961 | 0.917 |
| k0b | no | high | 7,588 | 0.988 | 0.995 | 0.698 |
| | | high + medium | 10,696 | 0.920 | 0.957 | 0.916 |
| k0c | no | high | 8,177 | 0.976 | 0.995 | 0.745 |
| | | high + medium | 10,778 | 0.919 | 0.968 | 0.924 |
| s50 | no | high | 3,389 | 0.985 | 0.994 | 0.630 |
| | | high + medium | 4,868 | 0.914 | 0.937 | 0.840 |
| L1 | no | high | 3,013 | 0.988 | 0.996 | 0.489 |
| | | high + medium | 4,721 | 0.916 | 0.909 | 0.710 |

In `s50` only half of the removed elements leave a solo-LTR, and in `L1` long LTRs recombine more often. One chromosome of each (chr6, chr2) is left out because the simulator's records and sequence disagree there.

The medium level alone is 0.74 to 0.79 precise in the four genomes not used in development (stated 0.76 to 0.88), so the tool overstates it in three of them. The low level is 0.28 to 0.42 precise (stated 0.33 to 0.44).

What the wrong high + medium calls are (k0b): 502 complete LTRs inside element fragments left by deletions, 217 LTRs of intact elements, 135 solo-LTRs called with ends more than 10% off.

```bash
python benchmarks/score_printe.py <out>/solo.tsv <simulation>/truth/elements.tsv [--exclude chr6]
```

## 2. Rice with planted solo-LTRs

802 intact elements of rice (Nipponbare) that carry protein domains were rewritten in place as solo-LTRs, with the crossover at a random point of their own two LTRs, and removed from the annotation. Another 405 were turned into truncated elements (one LTR and part of the internal region) and 204 into partial LTRs (50 to 90% of one LTR). The rest of the genome is untouched, so precision cannot be scored here, only recall and the decoys.

| | Calls | Recall, all 802 | Recall, well-bounded source LTRs (475) | Truncated decoys called | Partial decoys called |
|---|---|---|---|---|---|
| LTR_solo, high | 7,403 | 0.591 | 0.817 | 25 / 405 | 18 / 204 |
| LTR_solo, high + medium | 10,358 | 0.632 | 0.857 | 38 / 405 | 27 / 204 |

"Well-bounded" are planted solo-LTRs whose source element had LTR ends that agree with its family. Recall falls with age: 0.89 for LTR-pair divergence below 0.02, 0.84 for 0.02 to 0.05, 0.81 for 0.05 to 0.1 (high + medium). Of the 38 truncated decoys with a call, 27 have only LTRs of another family called inside the planted element, which may be real nested solo-LTRs. Of the planted solo-LTRs that were missed, 55 are best matched by an LTR rejected for internal sequence beside it. In 41 of these the LTR as placed is at least 30 bp shorter than the planted piece: the source element's annotated LTR is longer than its family's library LTR, so the planted piece carries sequence the library counts as internal.

```bash
python benchmarks/plant.py --help
python benchmarks/score.py <out>/solo.tsv truth.tsv --source <LTR_peel prefix> --after <planted prefix>
```

## 3. Sister species

Where one species has an intact element and its sister species has a single LTR at the same site, that LTR is a solo-LTR proven by descent. The sites come from whole-genome alignments of five pairs of assemblies. The two wild rices *Oryza longiglumis* and *O. ridleyi* (sisters of each other) were used while building the tool. *O. minuta* (sister *O. malampuzhaensis*), quinoa (*Chenopodium quinoa*, sister *C. berlandieri*) and cotton (*Gossypium hirsutum*, sister *G. barbadense*) were not: they were run only on finished code.

| Genome | Used in development | Proven solo-LTRs with a TSD, called | Without a TSD, called | Intact in both species, an end LTR called | Truncated copies, an end LTR called |
|---|---|---|---|---|---|
| *O. longiglumis* | yes | 327 / 581 (56%) | 50 / 248 (20%) | 367 / 16,875 (2.2%) | 293 / 4,045 (7.2%) |
| *O. ridleyi* | yes | 320 / 580 (55%) | 50 / 238 (21%) | 507 / 17,581 (2.9%) | 328 / 3,812 (8.6%) |
| *O. minuta* | no | 391 / 684 (57%) | 37 / 186 (20%) | 352 / 11,845 (3.0%) | 206 / 2,442 (8.4%) |
| Quinoa | no | 378 / 683 (55%) | 25 / 224 (11%) | 740 / 21,010 (3.5%) | 215 / 2,961 (7.3%) |
| Cotton | no | 635 / 1,278 (50%) | 26 / 286 (9%) | 2,817 / 62,725 (4.5%) | 334 / 4,849 (6.9%) |

"Called" is high or medium confidence, or a copy of such a call, with ends that overlap the proven solo-LTR by at least 80%. The cotton run (24 hours) was made just before two late bug fixes, which change one candidate in that genome.

Misses among the 581 of *O. longiglumis*: 26% matched an LTR or LTR piece with other ends, 7% were not found by the search, 5% had internal sequence next to them, 4% were judged less than 90% complete. Of the 16,875 intact elements, the input annotation held 12,736 (0.7% had an LTR called) and missed 1,999 (6.4%).

## 4. Stability

A random 2% of the intact elements were left out of the annotation (rows shuffled) and the tool was run again, five times with other random draws. A call counts as changed when it is called (high or medium) in one run and missing in the other, or `low` there with a probability that differs by 0.05 or more, or when it moves between `high` and `medium` with a probability that differs by more than 0.2. Calls inside the left-out elements are ignored.

| Genome | Calls changed, mean of five (range) | Version 1.0.0 with only the row-order fix |
|---|---|---|
| Rice with planted solo-LTRs | 5.1% (3.4 to 6.8) | 13.8% (8.2 to 21.9) |
| Simulated k0 | 0.7% (0.5 to 0.9) | 3.2% (1.8 to 5.5) |
| *O. longiglumis* | 8.2% (6.2 to 12.1) | 19.7% (9.7 to 30.5) |

In version 1.0.0 the order of the rows alone changed the result (8% of the rice calls were lost or gained); it no longer does.

```bash
python benchmarks/stability.py leave-out <LTR_peel prefix or GFF3> <out> --seed 1
python benchmarks/stability.py compare <full run> <reduced run> --left-out <out>.left_out.tsv
```

## 5. Ages

Every run tests its own ages: one LTR of an intact element is dated with its partner hidden and compared with the divergence of the element's own LTR pair.

| Genome | Elements tested | Median estimate / true | 80% of estimates between | Within 2-fold |
|---|---|---|---|---|
| Simulated (six genomes) | about 2,000 each | 0.93 to 0.99 | 0.5 and 1.4 | 87 to 91% |
| Rice | 1,757 | 1.12 | 0.42 and 2.88 | 68% |
| *Arabidopsis thaliana* | 315 | 1.18 | 0.57 and 3.46 | 70% |
| *Oryza longiglumis* | 1,795 | 0.69 | 0.32 and 1.23 | 72% |
| Zebra finch | 1,219 | 0.62 | 0.02 and 2.00 | 45% |

Young elements tend to be read too old and old ones too young. Real genomes are harder than simulated ones because the same sites mutate again and again.

The test above uses intact elements. The simulations also record the true age of every solo-LTR that inserted during the simulated time (ages up to 0.075), so the ages of these solo-LTRs can be scored directly (right calls of high and medium confidence). Solo-LTRs that were in the genome before the simulation began have no true age and are not scored.

| Genome | Used in development | Solo-LTRs scored | Not scored (no true age) | Median estimate / true | Within 2-fold | True age inside the reported range | Same, estimates below 0.01 |
|---|---|---|---|---|---|---|---|
| k0 | yes | 7,430 | 2,607 | 0.88 | 86% | 78% | 38% of 877 |
| k2 | yes | 9,796 | 4,149 | 0.93 | 90% | 81% | 53% of 1,002 |
| k0b | no | 7,336 | 2,503 | 0.88 | 87% | 77% | 39% of 831 |
| k0c | no | 7,233 | 2,667 | 0.89 | 87% | 75% | 34% of 797 |
| s50 | no | 3,210 | 1,241 | 0.89 | 87% | 75% | 34% of 379 |
| L1 | no | 3,930 | 393 | 0.95 | 93% | 83% | 68% of 730 |

The range given with each age is meant to hold the true age 80% of the time, and over the scored solo-LTRs it nearly does (75 to 83%). It fails for the youngest: the range of an estimate below 0.01 held the true age in 34 to 68% of the cases, and where it missed, the true age was nearly always above it (93 to 98% of the misses). A third to a half of those misses are estimates of exactly 0, whose range is 0 to 0. How well the oldest solo-LTRs are dated cannot be read from these simulations, because they are the ones without a true age. `score_printe.py` prints these numbers in its `ages` line.

## 6. Run time

| Genome | Size | Intact elements | Solo-LTRs (high + medium) | Wall time | Threads | Peak memory |
|---|---|---|---|---|---|---|
| *Arabidopsis thaliana* | 120 Mb | 1,082 | 733 | 54 s | 32 | 0.21 GB |
| Rice | 386 Mb | 6,379 | 10,345 | 5 min 42 s | 32 | 0.42 GB |
| Zebra finch | 1.14 Gb | 5,370 | 27,888 | 8 min 31 s | 32 | 0.62 GB |
| Simulated k0 | 374 Mb | 19,695 | 10,776 | 7 min 54 s | 16 | 0.25 GB |
| *Oryza longiglumis* | 1.15 Gb | 28,930 | 35,143 | 1 h 48 min | 16 | 3.6 GB |
| Quinoa | 1.28 Gb | 40,172 | 38,572 | 8 h 29 min | 16 | 29 GB |
| Cotton | 2.30 Gb | 90,141 | 131,066 | 23 h 43 min | 16 | 35 GB |

The server was busy during these runs, so the times are upper bounds. Run time grows with genome size times library size. Maize was not completed: chromosome 1 (308 Mb, library of 23,321 LTRs) was 40% searched after 24 minutes on 80 threads.

Rice run on 32 and on 16 threads gave identical tables.
