# Changelog

## 1.2.0

Clearer outputs. The calls, probabilities and ages are those of 1.1.0.

- **Copies say what they are a copy of.** New column `copy_of` in `solo.tsv` (an attribute in `solo.gff3`): the confidence of the candidate that a `copy` row repeats. The summary says how many copies belong to called solo-LTRs and how many to low-confidence candidates.
- **One name per candidate.** New column `id` in `solo.tsv`. The same name is the `ID` in `solo.gff3` (so these IDs are no longer numbered without gaps) and the last word of each header in `solo.fa`.
- **New columns:** `length` in `solo.tsv`, `ltr_length` in `families.tsv` (before `note`). The new columns of `solo.tsv` come after all the others.
- **New files:** `classes.tsv`, the counts and the solo-to-intact ratio per classification, and `library.fa`, the consensus LTRs the genome was searched with. The summary gives the ratio for Copia, Gypsy and the rest.
- **Fixed:** an age of zero was printed as `-0.0000`.
- **Fixed:** a run stopped with an error while writing its tables when a tenth of the elements in its dating check were dated zero. Such a run now gives `NA` as the upper age limit.
- **Fixed:** the figure legend and `figure_numbers.tsv` counted the copies of low-confidence candidates as copies of solo-LTRs.
- **Docs:** what a `copy` is. Most copies come in groups of more than four, more than a duplicated chromosome segment or a second subgenome explains.
- **Benchmarks:** `benchmarks/score_printe.py` also scores the ages of solo-LTRs against their true ages in simulations. The age range holds the true age for 75 to 83% of the solo-LTRs (meant: 80%), but for only 34 to 68% of those with an estimate below 0.01.

## 1.1.0

Calls that stay put when the input changes a little. Expect fewer calls than with 1.0.0, mostly fewer at medium confidence and in small families.

- **Confidence levels must hold under resampling.** A candidate is `high` or `medium` only if its probability reaches 0.9 or 0.5 in 95% of 2,000 resamples of the evidence. The reported probability is the average over the resamples. A `low` row can now have a probability above 0.5.
- **The order of the rows in the annotation no longer changes the result.** In 1.0.0 it did (8% of the rice calls).
- **Consensus LTR ends are checked against the insertions.** Where the copies of a consensus LTR show their target-site duplications at ends shifted by the same few bases, the ends move there. This also frees solo-LTRs that were rejected for "internal sequence" because their consensus LTR was cut short.
- **Fixed:** `solo.gff3` and `solo.fa` held copies of low-confidence candidates. They now hold only high- and medium-confidence solo-LTRs and their copies.
- **New:** `benchmarks/stability.py` measures how much the calls change when 2% of the intact elements are left out of the annotation.

What it does to the results (1.0.0 to 1.1.0; details in [docs/benchmarks.md](docs/benchmarks.md)):

| | 1.0.0 | 1.1.0 |
|---|---|---|
| Calls changed when 2% of the annotation is left out: rice, simulated, *O. longiglumis* (1.0.0 with only the row-order fix) | 13.8%, 3.2%, 19.7% | 5.1%, 0.7%, 8.2% |
| Simulated genomes not used in development: precision, high | 0.96 to 0.98 | 0.98 to 0.99 |
| precision, high + medium | 0.88 to 0.91 | 0.91 to 0.92 |
| recall, high + medium | 0.81 to 0.91 | 0.71 to 0.92 |
| Proven solo-LTRs with a TSD called: *O. longiglumis*, *O. ridleyi*, *O. minuta*, quinoa, cotton | 55%, 54%, 52%, 54%, 51% | 56%, 55%, 57%, 55%, 50% |
| Solo-LTRs called: *Arabidopsis*, rice, *O. longiglumis*, cotton | 1,140; 14,071; 41,297; 161,141 | 733; 10,345; 35,143; 131,066 |

The cost: in the four simulated genomes not used in development, recall at `high` fell by 1 to 5 points, and recall at high + medium fell in the two with unusual histories (0.87 to 0.84 and 0.81 to 0.71). Small genomes give fewer calls.
