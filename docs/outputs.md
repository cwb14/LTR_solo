# Outputs

Everything lands in the output folder (`-o`, default `ltr_solo_out`). Coordinates in every table are 1-based and closed, as in GFF3.

| File | What it is |
|---|---|
| `solo.tsv` | Every candidate, one row each, with its evidence. The main table. |
| `solo.gff3` | The solo-LTRs (high and medium confidence, and their copies) for a genome browser. Feature type `solo_LTR`. |
| `solo.fa` | Sequences of the high- and medium-confidence solo-LTRs and their copies. The confidence and the `id` are in each header. |
| `families.tsv` | Per family: intact elements, solo-LTRs, their ratio, LTR length, how trustworthy the family is. |
| `classes.tsv` | The same counts per classification (for example `LTR/Gypsy/CRM`). |
| `library.fa` | The consensus LTRs the genome was searched with. |
| `rejected.tsv` | LTR pieces that are not solo-LTRs, with the reason. |
| `dating_check.tsv` | The test of the age estimate on this genome's intact elements. |
| `figure.pdf`, `figure.png` | Overview figure; page 2 of the PDF is its legend. `figure_numbers.tsv` holds every number on it. |
| `summary.txt` | The numbers printed at the end of the run. |
| `work/` | Cached intermediate steps. A rerun into the same folder resumes from them. Safe to delete. |

## solo.tsv

| Column | Meaning |
|---|---|
| `chrom`, `start`, `end`, `strand` | Where the LTR is. Strand is that of the element it came from. |
| `family`, `class` | Family and classification (for example `LTR/Gypsy/Tekay`) of the intact elements whose LTR matches best. |
| `confidence` | `high` (probability ≥ 0.9 in 95% of 2,000 resamples), `medium` (≥ 0.5 in 95% of them), `low`, or `copy`. |
| `probability` | Probability that the candidate is a real solo-LTR, averaged over the resamples. See below. |
| `identity` | Identity to the family's consensus LTR. |
| `tsd`, `tsd_mismatches` | The 5-bp target-site duplication found on both sides, and its mismatches (0 or 1). `.` and `NA` when there is none. |
| `ends` | First and last two bases of the LTR, in element orientation (`tg..ca` is canonical). |
| `inside_element` | Name of the intact element whose internal region the solo-LTR sits in (a nested insertion), else `.`. |
| `age`, `age_low`, `age_high` | Age of the insertion, in the units of the divergence between the two LTRs of an intact element (K2P), and the range that held 80% of this genome's test elements. `NA` for `low` and `copy` rows, and when fewer than three relatives were found. An age of 0 (no substitution of its own) has the range 0 to 0. `age_high` alone is `NA` in the rare genome where a tenth of the test elements were dated 0. |
| `nearest_relative` | Divergence (K2P) from the most similar LTR of an intact element. |
| `relatives` | Number of relatives the age rests on. |
| `event`, `copies` | Candidates of one family with the same 50 bp on both sides share an `event` number and are counted as one insertion. `copies` is the size of that group. |
| `length` | Length of the candidate in bp. |
| `copy_of` | On a `copy` row: the confidence (`high`, `medium`, `low`) of the candidate it is a copy of. `.` on all other rows. |
| `id` | A name for the row. The same name is the `ID` in `solo.gff3` and the last word of the header in `solo.fa`. |

### Which rows to use

Use `high` and `medium` rows for counts and analyses. `solo.gff3` and `solo.fa` hold those rows and their copies, each labeled with its confidence.

`copy` rows are the same LTR again with the same 50 bp on both sides as a candidate listed before them, so they are not counted as separate insertions. `copy_of` says what they are a copy of: rows with `copy_of` `high` or `medium` are further sequences of a called solo-LTR (count them if you count LTR sequences, leave them out if you count events), rows with `copy_of` `low` are copies of a low-confidence candidate.

Three things give an LTR the same DNA on both sides more than once: a duplicated piece of chromosome (a segmental duplication, a young polyploid's other subgenome), an LTR that lies inside a longer repeat which multiplied, and a consensus LTR that is too short, so that the DNA beside every copy is the rest of the LTR. Duplicated chromosome is the smaller part. Most copies are in large groups: of the copies of called solo-LTRs, 78% in rice, 83% in *Arabidopsis* and 93% in *Oryza longiglumis* belong to groups of more than four. In *O. longiglumis* the copies of a large group are scattered over the chromosomes, and the DNA beside two of them is still alike 1 kb further out, on at least one side, in a quarter to a third of the groups, and 5 kb out in fewer than a tenth. Even in its groups of two, the DNA was still alike on both sides 5 kb out in only 8%. Read a solo-LTR with a large `copies` as one sequence found many times, not as that many events.

`low` rows are complete LTRs with no internal sequence beside them, in families or at sites where the evidence does not favor a real insertion, or does not favor it firmly enough. Some are real. The summary says what share to expect.

### What the probability means

No target-site duplication is required for a call. Instead, the tool measures two things in your genome: how often a real insertion still shows its duplication (from the intact elements, by age) and how often 5 bp match by chance (the same test with one flank moved 100 bp away). From these it estimates, for each family, what share of its candidates are real insertions, and then gives every candidate a probability. A candidate with a duplication in a family whose candidates mostly have one scores high. A candidate without one can still score high if nearly all candidates of its family are real.

How sure the tool is of a family's share depends on how much evidence the family has. So the shares are estimated 2,000 times from resampled evidence, and a candidate gets a confidence level only if its probability reaches that level's threshold in 95% of these. A `low` row can therefore have a probability above 0.5, or even above 0.9: in a family with few candidates and no TSD, that probability is too uncertain to rely on. This happens most in small genomes and small families.

The summary line reports the share expected to be real in each confidence level. On simulated genomes the stated share was within 2 points of the truth for `high`, and up to 14 points too high for `medium` (see [benchmarks](benchmarks.md)).

### Converting age to years

`age` is on the same scale as the K2P divergence of an intact element's LTR pair, so the usual formula applies: time = age / (2 × substitution rate per site per year). The age is that of the insertion, not of the recombination that removed the rest of the element.

## families.tsv

| Column | Meaning |
|---|---|
| `intact` | Intact elements whose LTRs the family's library LTRs stand for. This is the annotated family size, except where two annotated families have LTRs alike enough to be one (see `note`). An element whose LTRs could not be used (shorter than 100 bp, a tandem array) is in no family's count. |
| `solo_high`, `solo_medium`, `low`, `copies` | Candidates per confidence level. |
| `solo_expected` | Expected number of real solo-LTRs (sum of probabilities over high, medium and low). |
| `solo_to_intact` | `solo_expected` divided by `intact`. |
| `family_real_share` | Estimated share of the family's candidates that are real insertions. |
| `median_age` | Median age of its solo-LTRs. |
| `ltr_length` | Length of the family's LTR in bp: its consensus LTR, measured between the ends that the TSDs of its insertions set. Where a family has several consensus LTRs, the one that stands for the median intact element. They can differ a lot (by more than 1.2-fold in 171 of the 1,213 rice families, see `library.fa`), and the `length` of every solo-LTR is in `solo.tsv`. `NA` where no LTR of the family was used. |
| `note` | `left out: its sampled candidates behaved like no insertion` marks a family dropped before the full search (large genomes only), because in a sample of the genome its candidates looked like chance matches. `counted with <family>` marks an annotated family whose LTRs are at least 85% identical to that family's: its intact elements and solo-LTRs are counted there. |

A family with thousands of solo-LTRs, a handful of intact elements and a low `family_real_share` deserves a look before you build on it. Short non-autonomous repeats that an LTR finder annotated as LTR elements end up there.

## classes.tsv

One row per classification of the input annotation. `families` is the number of its families, and `intact`, `solo_high`, `solo_medium`, `low`, `copies` and `solo_expected` are the columns of `families.tsv` summed over them. `solo_to_intact` is `solo_expected` divided by `intact` for the whole class, and `median_age` the median age of all its solo-LTRs. Elements without a classification are their own row. Families left out after the sample search are not counted, because they were not searched for solo-LTRs. The summary gives `solo_expected`, `intact` and their ratio for Copia, for Gypsy and for everything else.

## library.fa

The consensus LTR of every subfamily, as the genome was searched with it. The header gives the family, the classification, the number of intact elements it stands for and where its ends come from: `learned` (from where its copies stop agreeing), `borrowed` (from a relative) or `annotated` (as in the input). `moved=a,b` marks a consensus LTR whose insertions end elsewhere, as their TSDs show: their 5' end lies `a` bp and their 3' end `b` bp further out than the consensus (further in if negative). The sequence itself is the one searched with. `left_out` marks a family that was searched in a sample of the genome only and then dropped.

## rejected.tsv

| Reason | Meaning |
|---|---|
| `partial_LTR` | Part of an LTR; more than 10% of it is missing. |
| `internal_sequence_before`, `_after`, `_both_sides` | A complete LTR with the element's internal sequence next to it: a truncated or unannotated element. |
| `tandem_array` | The "LTR" is one unit of a tandem repeat. |

## dating_check.tsv

For up to 2,000 intact elements, one LTR was dated exactly as a solo-LTR would be, with its partner hidden. `own_ltr_pair_k2p` is the element's own LTR-pair divergence, `estimate` is the age the tool gave. The summary reports the median of estimate / own and the range holding 80% of elements. `age_low` and `age_high` in `solo.tsv` come from that range.
