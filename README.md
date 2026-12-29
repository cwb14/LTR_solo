# LTR_solo

**Find, date and classify solo-LTRs in a genome assembly.**

A solo-LTR is what is left when the two long terminal repeats (LTRs) of an LTR retrotransposon recombine and the rest of the element is lost. LTR_solo takes a genome and its intact LTR retrotransposons (from [LTR_peel](https://github.com/cwb14/LTR_peel), EDTA, LTR_retriever or DANTE_LTR) and reports every solo-LTR with its family, its age and a probability that it is real.

![Overview figure written by every run (rice)](docs/figure_rice.png)

## What you get

- **Solo-LTRs with a probability, not a yes/no.** A target-site duplication (TSD) is strong evidence for a real insertion, but old solo-LTRs have often lost theirs. LTR_solo does not require one. It measures in your genome how often real insertions keep their TSD and how often chance produces one, and scores every candidate against both.
- **An age for each solo-LTR that has close enough relatives** (most do), on the same scale as the LTR-pair divergence of intact elements, so the two can be compared directly. The accuracy of the ages is tested on your genome in every run and reported with them.
- **Family and classification** taken from the intact elements the LTR matches.
- **One insertion counted once.** Solo-LTRs that were copied along with the DNA around them (segmental duplications, polyploid subgenomes) are grouped.
- **A publication-ready overview figure** (PDF with legend, PNG) and plain tables.

## Install

```bash
git clone https://github.com/cwb14/LTR_solo.git
cd LTR_solo
mamba env create -f environment.yml
mamba activate ltr_solo
pip install --no-deps .
```

## Run

```bash
ltr_solo --genome genome.fa --ltr genome_LTRs -o out -t 16
```

- `--genome`: FASTA, plain or bgzip-compressed.
- `--ltr`: the intact elements. Either the output prefix of an LTR_peel run (the tool reads `<prefix>_depth*_clean_ltr.tsv`) or a GFF3 from EDTA, LTR_retriever or DANTE_LTR.
- `-o`: output folder. `-t`: threads. `-v`: progress messages.

There is nothing to tune. A rerun into the same folder resumes from the finished steps.

## Try it

A 4-Mb piece of *Arabidopsis thaliana* chromosome 3 with its LTR_peel annotation is included. It runs in about 10 seconds.

```bash
ltr_solo --genome example/genome.fa.gz --ltr example/ath_LTRs -o example_out -t 8
```

```
ltr_solo 1.1.0
29 solo-LTRs: 15 high confidence (probability >= 0.9 in 95% of resamples; about 99% expected real), 14 medium (>= 0.5; about 90%)
54 low-confidence candidates (about 48% expected real): listed in solo.tsv, not in solo.gff3 or solo.fa
27 copies: the same solo-LTR again, where the DNA around it was duplicated
522 other LTR pieces in rejected.tsv (truncated elements, partial LTRs)
library: 119 consensus LTRs from 141 intact elements; 0 families left out after the sample search; ends of 0 consensus LTRs set by the TSDs of their insertions
ages: 25 dated. Check on 38 intact elements with one LTR hidden: estimate / own LTR pair median 1.39, 80% between 0.78 and 4.28, 68% within 2-fold
ages are LTR-pair divergence (K2P) at insertion scale: time = age / (2 x substitution rate)
```

## Outputs

| File | What it is |
|---|---|
| `solo.tsv` | Every candidate with its evidence: position, family, class, confidence, probability, TSD, age and age range. |
| `solo.gff3`, `solo.fa` | The solo-LTRs (high and medium confidence, and their copies) for a genome browser and as sequences. |
| `families.tsv` | Intact elements and solo-LTRs per family, and their ratio. |
| `rejected.tsv` | LTR pieces that are not solo-LTRs (partial LTRs, truncated elements, tandem arrays), with the reason. |
| `dating_check.tsv` | The test of the age estimate on this genome. |
| `figure.pdf`, `figure.png` | The overview figure. Page 2 of the PDF is its legend. |

**How to read the confidence.** `high` means a probability of at least 0.9 of being a real solo-LTR, `medium` at least 0.5, and in both cases firmly: the probability must reach that level in 95% of 2,000 resamples of the evidence. Use `high` when single loci matter, and `high` plus `medium` as the working set. `low` rows are listed for transparency. Most are not real; some have a probability above 0.5 that rests on too little evidence to rely on (small families, small genomes). `copy` rows are an already-counted solo-LTR found again in duplicated DNA. The end of each run prints what share of each level is expected to be real.

**How to read the age.** Divide by twice the substitution rate to get years, as for intact elements. It is the age of the insertion, not of the recombination that made the solo-LTR.

Every column is explained in [docs/outputs.md](docs/outputs.md), the method in [docs/method.md](docs/method.md).

## How well it works

**Simulated genomes** (four [PrinTE](https://github.com/cwb14/PrinTE) genomes of about 370 Mb that were not used to build the tool; every solo-LTR is known):

| Calls | Precision | Recall |
|---|---|---|
| high | 0.98 to 0.99 | 0.49 to 0.75 |
| high + medium | 0.91 to 0.92 | 0.71 to 0.92 |

Most wrong calls are complete LTRs of elements that lost their other parts by deletion rather than by LTR recombination. From one genome alone the two cannot be told apart.

**Real genomes with a known answer.** A solo-LTR is proven where a sister species still has the intact element at the same site. In five genomes (two wild rices used while building the tool; a third wild rice, quinoa and cotton that were not), LTR_solo called 50 to 57% of the proven solo-LTRs that have a TSD. Of the elements that are intact in both species, 2.2 to 4.5% had one of their LTRs called as a solo-LTR.

**Stable calls.** A small change in the input should not change the answer. With a random 2% of the intact elements left out of the annotation, 5% of the calls changed in rice, 0.7% in a simulated genome and 8% in *Oryza longiglumis* (calls that only crossed a confidence threshold with nearly the same probability are not counted). The order of the rows in the annotation and the number of threads change nothing.

**Ages.** In the built-in test (one LTR of an intact element dated with its partner hidden) the median estimate was 0.93 to 0.99 of the true value in simulations, 1.12 in rice, 1.18 in *Arabidopsis*, 0.69 in *O. longiglumis* and 0.62 in zebra finch. Between 87% and 91% of estimates were within 2-fold in simulations, 68% in rice, 70% in *Arabidopsis*, 72% in *O. longiglumis* and 45% in zebra finch. Read single ages as rough, and age distributions as informative. Each run reports its own numbers.

**Speed** (32 threads): *Arabidopsis* (120 Mb) 54 s, rice (386 Mb) 6 min, zebra finch (1.1 Gb) 9 min. *O. longiglumis* (1.1 Gb, 29,000 intact elements) took 1 h 48 min on 16 threads. Memory stayed under 4 GB in these runs.

Full tables, and how to reproduce them, are in [docs/benchmarks.md](docs/benchmarks.md).

## Limits

- **Large, repeat-rich genomes are slow.** Run time grows with genome size times the number of intact elements. Quinoa (1.3 Gb, 40,000 intact elements) took 8.5 hours on 16 threads and 29 GB of memory, cotton (2.3 Gb, 90,000) 24 hours and 35 GB. Maize was not completed.
- **Medium-confidence calls are about three-quarters real** in simulations (0.74 to 0.79), somewhat fewer than the run itself states there (0.76 to 0.88). For claims about single loci use `high`. For counts, `solo_expected` in `families.tsv` weights every candidate by its probability.
- **Small genomes and small families give few calls.** A confidence level must hold when the evidence is resampled. Where there is little evidence, candidates without a TSD stay `low` even with a high probability: 733 solo-LTRs are called in *Arabidopsis*, and 490 candidates stay `low`, about half of them expected real.
- **Families that are not LTR retrotransposons.** If the input annotation holds short repeats mis-annotated as LTR elements, their copies can be called as solo-LTRs, mostly at medium confidence. Check families with many solo-LTRs and very few intact elements (`families.tsv`).
- **Elements the annotation missed.** An LTR of an unannotated intact or truncated element is recognized by the internal sequence next to it. That fails for about 6 in 100 such elements.
- **Consensus LTRs that are far too short.** Ends that are off are corrected from the insertions' TSDs. When an end is short by more than 90 bp, its copies stay rejected for internal sequence beside them, because only 150 bp of internal sequence are searched. Seen for 9 of 37,855 consensus LTRs in cotton, most of them 2 to 4 kb long.
- **Truncated LTRs.** An LTR must be at least 90% complete to be called. Solo-LTRs that lost more are in `rejected.tsv` as `partial_LTR`.

## Citation

If you use LTR_solo, please cite this repository (see `CITATION.cff`).

## License

GPL-3.0-or-later.
