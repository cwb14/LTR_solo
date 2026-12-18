# How it works

LTR_solo takes a genome and the intact LTR retrotransposons already annotated in it, and looks for LTRs that stand alone.

1. **LTR library.** The LTRs of the intact elements are grouped into subfamilies (mmseqs2, 80% identity over 80% of the length) and a consensus is built for each. The input annotation is not trusted to the base: where the copies of a subfamily stop agreeing with each other is where the LTR ends, so ends set a little long or short in the annotation are corrected. Tandem-repeat units that were annotated as LTRs are dropped.
2. **Search.** Every consensus LTR is aligned to the genome with BLAST (`blastn -task blastn`, E-value 1e-5 scaled to the genome size, low-complexity filter on). The library is searched in pieces of fixed size, so the result does not depend on the number of threads. The 150 bp of internal sequence next to each LTR are searched as well.
3. **Evidence at each locus.**
   - *Complete.* At most 10% of the LTR is missing, and both ends can be placed to the base.
   - *Alone.* No internal sequence of the same kind of element adjoins it. Internal sequence counts when its library entry also matches the LTR, it starts within 30 bp of where the LTR ends (as placed here, or as that entry's own match places it) and it runs at least 30 bp past the LTR. An LTR with internal sequence beside it is a truncated or unannotated element, not a solo-LTR.
   - *Not an array.* The LTR is not one unit of a tandem repeat.
   - *Target-site duplication (TSD).* The 5 bp on either side are compared (one mismatch and a 1-bp shift of either end allowed). The same test is repeated with one flank taken 100 bp further away, which measures how often 5 bp match by chance at this locus.
4. **Confidence.** A TSD is evidence, not a requirement. The intact elements show how often a real insertion of a given age still has its TSD in this genome, and the shifted test shows how often chance gives one. From the two, the share of real insertions among each family's candidates is estimated, and each candidate gets the probability that it is real. Small families borrow strength from the average of all families. One shortcut is used here: a candidate's age, needed to look up how often a real insertion of that age keeps its TSD, is taken as its distance from the family consensus (1 − identity) and not as the age of step 7, which is only computed for the solo-LTRs that are called.
5. **Events.** Candidates of one family that share both flanking sequences are one insertion copied along with its surroundings. One of them carries the call, the others are labeled `copy`.
6. **Large genomes.** For genomes above 200 Mb a 5% sample is searched first. A family with at least 30 sampled candidates of which fewer than 5% look real is left out of the full search and listed in `families.tsv`.
7. **Age.** A copy carries the substitutions of its source plus those it gained since it inserted. Substitutions that none of its nearest relatives (LTRs of intact elements) share are its own, and twice their number per site is on the same scale as the divergence between the two LTRs of an intact element. Relatives are added from the nearest outward, and only until the chance that one of them happens to carry the same new base reaches 10%, so old copies are compared with few relatives and young ones with up to 20. An intact copy of the same insertion elsewhere in the genome (duplicated DNA) is not used as a relative.
8. **The age is tested in every run.** One LTR of up to 2,000 intact elements is dated the same way with its partner hidden, and compared with the element's own LTR-pair divergence. The spread of that comparison is the range given with every age.

## What it does not do

- It does not find the intact elements. Run [LTR_peel](https://github.com/cwb14/LTR_peel) first, or give a GFF3 from EDTA, LTR_retriever or DANTE_LTR.
- It does not find solo-LTRs of families that have no intact element left in the genome.
- It dates the insertion, not the recombination that made the solo-LTR.
- It works on one genome. Comparing genomes to find the intact ancestor of a solo-LTR is planned.

## Fixed settings

The tool has no tuning options. The constants sit at the top of each module in `src/ltr_solo/`, each with its reason.
