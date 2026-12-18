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
ltr_solo 1.0.0
65 solo-LTRs: 31 high confidence (probability >= 0.9; about 97% expected real), 34 medium (>= 0.5; about 79%)
23 low-confidence candidates (about 32% expected real): listed in solo.tsv, not in solo.gff3 or solo.fa
24 copies: the same solo-LTR again, where the DNA around it was duplicated
525 other LTR pieces in rejected.tsv (truncated elements, partial LTRs)
library: 120 consensus LTRs from 141 intact elements; 0 families left out after the sample search
ages: 50 dated. Check on 38 intact elements with one LTR hidden: estimate / own LTR pair median 1.39, 80% between 0.78 and 4.28, 68% within 2-fold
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

**How to read the confidence.** `high` means a probability of at least 0.9 of being a real solo-LTR, `medium` at least 0.5. Use `high` when single loci matter, and `high` plus `medium` as the working set. `low` rows are listed for transparency and are mostly not real. `copy` rows are an already-counted solo-LTR found again in duplicated DNA. The end of each run prints what share of each level is expected to be real.

**How to read the age.** Divide by twice the substitution rate to get years, as for intact elements. It is the age of the insertion, not of the recombination that made the solo-LTR.

Every column is explained in [docs/outputs.md](docs/outputs.md), the method in [docs/method.md](docs/method.md).

## How well it works

**Simulated genomes** (four [PrinTE](https://github.com/cwb14/PrinTE) genomes of about 370 Mb that were never used while building the tool; every solo-LTR is known):

| Calls | Precision | Recall |
|---|---|---|
| high | 0.96 to 0.98 | 0.50 to 0.79 |
| high + medium | 0.88 to 0.91 | 0.81 to 0.91 |

Most wrong calls are complete LTRs of elements that lost their other parts by deletion rather than by LTR recombination. From one genome alone the two cannot be told apart.

**Against [soloLTRseeker](https://github.com/estpr/soloLTRseeker)** (default settings, same inputs; two simulated genomes, which were also used while building LTR_solo, and rice with 802 planted solo-LTRs):

| | Precision (simulated) | Recall (simulated) | Recall (planted rice) |
|---|---|---|---|
| soloLTRseeker | 0.97, 0.99 | 0.50, 0.54 | 0.42 |
| LTR_solo, high | 0.98, 0.98 | 0.71, 0.74 | 0.58 |
| LTR_solo, high + medium | 0.93, 0.92 | 0.88, 0.89 | 0.62 |

soloLTRseeker requires a TSD. That is why it finds fewer, and also why it called fewer of the decoys planted in rice (truncated elements and partial LTRs): 8 of 609, against 62 of 609 for LTR_solo at high confidence.

**A real genome with a known answer.** Solo-LTRs of *Oryza longiglumis* can be proven where the sister species *O. ridleyi* still has the intact element at the same site. Of 581 such solo-LTRs with a TSD, LTR_solo called 55% (64% counting calls whose ends differ). Of 16,875 elements that are intact in both species, 2.5% had one of their LTRs called as a solo-LTR (0.8% where the input annotation knew the element).

**Ages.** In the built-in test (one LTR of an intact element dated with its partner hidden) the median estimate was 0.93 to 0.99 of the true value in simulations, 1.15 in rice, 1.18 in *Arabidopsis*, 0.69 in *O. longiglumis* and 0.62 in zebra finch. Between 87% and 91% of estimates were within 2-fold in simulations, 67% in rice, 70% in *Arabidopsis*, 73% in *O. longiglumis* and 45% in zebra finch. Read single ages as rough, and age distributions as informative. Each run reports its own numbers.

**Speed** (32 threads): *Arabidopsis* (120 Mb) 48 s, rice (386 Mb) 5 min, zebra finch (1.1 Gb) 8 min. *O. longiglumis* (1.1 Gb, 29,000 intact elements) took 53 min on 48 threads. Memory stayed under 4 GB. Results do not depend on the number of threads.

Full tables, and how to reproduce them, are in [docs/benchmarks.md](docs/benchmarks.md).

## Limits

- **Very large, repeat-rich genomes are slow.** Maize chromosome 1 (308 Mb) was 40% searched after 24 minutes on 80 threads, which projects to several hours for the whole genome. That run was not completed.
- **Medium-confidence calls are about two-thirds to three-quarters real**, as the run itself reports. For claims about single loci use `high`. For counts, `solo_expected` in `families.tsv` weights every candidate by its probability.
- **Families that are not LTR retrotransposons.** If the input annotation holds short repeats mis-annotated as LTR elements, their copies can be called as solo-LTRs, mostly at medium confidence. Check families with many solo-LTRs and very few intact elements (`families.tsv`).
- **Elements the annotation missed.** An LTR of an unannotated intact or truncated element is recognized by the internal sequence next to it. That fails for about 8 in 100 such elements.
- **Truncated LTRs.** An LTR must be at least 90% complete to be called. Solo-LTRs that lost more are in `rejected.tsv` as `partial_LTR`.

## Citation

If you use LTR_solo, please cite this repository (see `CITATION.cff`).

## License

GPL-3.0-or-later.
