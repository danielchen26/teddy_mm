# What the state holds of a knockout's change of the RNA, by the breadth of the change — 30 November 2026

Run 56. On the owner's thought of 30 November: to show that the representation is not enough at the level of the RNA
is what would say the model needs changing or training. **Exploratory: every cell was read before. Nothing is
trained, no closed unit and no reserve donor is opened.** What is read, what is measured, what the author expected
and what each of three outcomes would mean are in [`DESIGN.md`](DESIGN.md), committed before any number
(`3716688`).

## The answer in one paragraph

**The state reads less of a knockout's change of the RNA than a linear summary of the same size does, unless the
change is broad.** A readout that was never shown the knockout reads from the state a median of 0.02 of a single
gene's change, 0.28 where a knockout moves three to nine genes, 0.41 where it moves 10 to 99, and 0.85 where it moves
100 or more. From 512 components fitted on the control cells of the same library it reads 0.12, 0.52, 0.59 and 0.86.
In the class the design named as the one that decides (10 to 99 genes, 15 units from ten knockouts) the components
are ahead in 13 units, by a median of 0.23 [0.08, 0.28]. By the design this is outcome **A: lost by the state, kept
by the yardstick.** It is evidence, at the level of the RNA, that the representation can be bettered. It is not
evidence that a model has to be trained: the summary that does better is not trained at all.

## The checks

| check | result |
|---|---|
| the genes each melanoma unit moves, against run 54 | the same in 385 of 385 units |
| the arithmetic for all genes at once, against `account.reading` itself | 20 pairs per stratum drawn by seed, 80 in all, three summaries: the two shares differ by less than 10⁻¹⁴ |
| the own transcripts read in run 53, at the state | 121 pairs in both runs: the same to 10⁻⁸ (median carried 0.018 in both) |
| the same, at the 512 components | medians 0.24 here and 0.23 there, pair by pair up to 0.12 apart: the components are fitted on the cells of the stratum, and the stratum now holds the 93 units of run 52 as well |
| one unit recounted by plain arithmetic and `account.reading` gene by gene | NONO under IFN-γ: 10 genes, read 0.0224, carried 0.0239; EIF3K under IFN-γ: 22 genes, 0.2019 and 0.2521. The same as the results |

## What was read

| stratum | cells | control cells | units | genes judged | units that move 3 to 9 genes | 10 to 99 | 100 or more |
|---|---|---|---|---|---|---|---|
| IFN-γ | 25,881 | 4,000 | 95 | 3,074 | 6 | 5 | 5 |
| no signal | 24,347 | 3,978 | 141 | 3,125 | 8 | 2 | 0 |
| co-culture | 37,871 | 5,897 | 149 | 2,893 | 19 | 8 | 5 |
| THP-1 | 7,478 | 2,386 | 5 | 2,900 | 0 | 0 | 5 |

Of the 385 melanoma units 189 move no gene beyond their own and 138 move one or two; those are not read as units,
because mock units made of control cells move up to two to five by chance (run 54). The class of three to nine is
close to that.

## The share of the change that is read

*Read*: a readout of each gene fitted on the control cells of one half and applied to the other half; for a unit,
the share of the squared change of the genes it moves, the knocked-out gene's own transcript left out. Medians over
units, with quartiles; `results/summary.json`.

| breadth | units | knockouts | the state | the 512 components of the control cells | the 512 components (of all cells) | components of the control cells minus the state |
|---|---|---|---|---|---|---|
| the single gene (the own transcript, pair by pair) | 148 pairs | 71 | **0.02** (−0.01 to 0.05) | **0.12** | 0.20 | |
| 3 to 9 genes | 33 | 28 | **0.28** (0.20 to 0.47) | **0.52** (0.40 to 0.70) | 0.65 | +0.16 [0.12, 0.25], ahead in 31 |
| **10 to 99 genes** | 15 | 10 | **0.41** (0.30 to 0.59) | **0.59** (0.49 to 0.77) | 0.70 | **+0.23 [0.08, 0.28]**, ahead in 13 |
| 100 genes or more | 10 | 5 | **0.85** (0.83 to 0.88) | **0.86** (0.83 to 0.90) | 0.87 | +0.01 [0.01, 0.02], ahead in 10 |
| THP-1, 533 to 1,226 genes | 5 | 5 | 0.75 | 0.80 | 0.53 | +0.05 [−0.03, 0.26] |

Intervals in square brackets come from 2,000 resamples of the knockouts. The same holds in each condition: in the
class of 10 to 99 the state reads 0.20, 0.39 and 0.41 under IFN-γ, with no signal and in the co-culture, and the
components of the control cells 0.49, 0.64 and 0.68. *Carried* (what any linear readout of the summary could give,
the knockout's own cells included) says the same: 0.45 against 0.61 in that class, a difference of +0.21
[0.08, 0.28]. No unit at any summary is "held as the identity of the event". Over the 58 melanoma units read, the
share the state reads rises with breadth: rank correlation 0.55 [0.19, 0.74].

The class that decides, unit by unit ([`results/`](results/)):

| knockout | condition | genes moved | read: the state | the components of the control cells |
|---|---|---|---|---|
| NONO | IFN-γ | 10 | 0.02 | 0.31 |
| NONO | co-culture | 11 | 0.33 | 0.53 |
| SET | IFN-γ | 12 | 0.60 | 0.59 |
| SSR2 | IFN-γ | 12 | 0.09 | 0.34 |
| EIF3K | no signal | 15 | 0.26 | 0.49 |
| TXNDC17 | no signal | 15 | 0.52 | 0.80 |
| SLIRP | co-culture | 15 | 0.95 | 0.94 |
| VDAC2 | co-culture | 16 | 0.95 | 0.96 |
| PTMA | co-culture | 19 | 0.41 | 0.69 |
| EIF3K | IFN-γ | 22 | 0.20 | 0.49 |
| HNRNPA1 | co-culture | 24 | 0.35 | 0.48 |
| NPC1 | co-culture | 27 | 0.39 | 0.68 |
| EIF3K | co-culture | 28 | 0.41 | 0.56 |
| TXNDC17 | co-culture | 36 | 0.58 | 0.86 |
| TXNDC17 | IFN-γ | 43 | 0.65 | 0.75 |

Breadth is not all of it. SLIRP and VDAC2 move 15 and 16 genes and the state reads 0.95 of the change; which genes
move matters as well as how many. In THP-1 the four knockouts that move 1,091 to 1,226 genes are read at 0.74 to
0.83 from the state and 0.80 to 0.81 from the components of the control cells; IRF1, which moves 533, at 0.45
against 0.70. It is the knockout run 53 had found, there by one protein, here by 533 genes.

## Against what the author expected

| expected | found |
|---|---|
| the state reads under 0.2 of three to nine genes | no: 0.28 |
| 0.15 to 0.45 of 10 to 99 | yes: 0.41 |
| 0.5 to 0.8 of 100 or more | higher: 0.85 |
| rising with breadth, rank correlation above 0.3 | yes: 0.55 |
| the components of the control cells ahead by about 0.1 in the narrow classes | ahead by more: 0.16 and 0.23 |
| and no more in the broad class | ahead by 0.01, which is resolved and small |

## What it means

By the design: **A.** In the class of 10 to 99 genes the state reads a median under 0.5 and the components of the
control cells read more, with the interval of the difference above zero. One thing has to be said with it: the
state's median of 0.41 has an interval of 0.30 to 0.59 by itself, so "under one half" is not resolved; what is
resolved is the difference to the yardstick.

1. **The representation can be bettered at the level of the RNA.** Of a change that is not broad, the state keeps
   less than a linear summary of the same size that was fitted without the knockout. For a broad change the two are
   the same. Someone who uses the state to say what a knockout does to a cell loses, against that summary, a fifth
   of the change of a knockout of middle breadth and most of what little either holds of a single gene.
2. **It does not say that a model has to be trained.** The summary that reads more is 512 components of the control
   cells, with nothing trained. The cheapest way to hold more is to keep those components beside the state. A
   trained model, built on the TEG or otherwise, is worth its training only if it reads more than they do.
3. **The yardstick loses too.** It reads 0.12 of a single gene and 0.5 to 0.6 of a narrow change. 512 numbers that
   are not told what will be asked do not hold such changes. That is the case for a state that is told what to
   keep, which is the design of the TEG; it is a case to be tested, not a result.
4. **What a test of such a model has to be.** The measure of this run, on public knockout data never read, with
   the state held to 512 numbers and computed before any gene is asked for: otherwise a model that passes its
   input through wins by copying. It has to read more than the components of the control cells in the narrow and
   middle classes and no less in the broad one. A second yardstick belongs beside the first and is not made here:
   components that have also been shown other knockouts, never the one that is read.
5. **For proteins nothing changes.** On this library what is not forecast of the proteins is almost never the
   model's doing ([run 55](../named_reading_20261130/README.md#where-the-change-that-is-not-forecast-lies)).
   The loss measured here is of the RNA.

## What this cannot say

- One library, and five units of a second. The class that decides has 15 units from ten knockouts; the broad class
  is the five pathway knockouts.
- The yardstick is fitted on the control cells of this very library; the state comes from a model that was never
  shown it. That is how the two would be used, and it is an advantage of the yardstick all the same.
- Readouts are linear, as in every run. What a readout that is not linear could take from the state was not asked.
- The genes a unit moves are chosen on the cells the shares are measured on. Both summaries are read on the same
  genes and cells, so their difference is not touched by that; the levels may be a little low.
- Every cell was read before, and the classes were fixed after the breadth of every unit was known from run 54.

## Proposed, not started

The owner's decision. Before any model is trained, the second yardstick of point 4 can be made with nothing trained
and on the units already read: components that have been shown the other knockouts. What a trained model would have
to beat is then known. Training a small model built natively on the TEG, and its sealed test, need public knockout
data with RNA, which could not be fetched from the author's workspace, and the owner's word.

## Where this leaves the work

*Asked by the owner on the evening of 30 November: what is most needed now, what the limits are, and what to do to
repair or better the model. No new number.*

**How far the loop has closed** (asked again on 2 December: what has been reached, and whether the loop cannot be
closed).

- *The outer loop, the model with the graph: closed.* The audit finds what the model does not read, the graph
  supplies it by rule, and the final test, read once, passes: 95.3% of 2,564 pairs within the range where 90% was
  required, and on the 160 pairs where the graph has something to say the error falls from 0.336 to 0.140 (run 49).
- *The prediction head: located and repaired, not yet tested sealed.* A sealed run located the loss in the head; with
  a simple readout in its place the share not read falls from 0.91 to 0.037. A passed sealed test of a repaired model
  is still lacking.
- *The inner loop, the model itself: not closed, and not closable on this library.* The fault of the encoder is
  located (the state does not keep a narrow change). For proteins there are about 5 points to take and about 2 pairs
  never read. The reason lies in the data, not in the method.

**The limits, the first of which the others wait on.**

1. *Nothing is known that is worth repairing.* For proteins the model has about 5 points to gain on this library
   (run 55). For the RNA there is a gap (0.41 against 0.59 where 10 to 99 genes move), and no use is known yet in
   which that gap costs a forecast.
2. *The data are used up.* The 95 closed units are expected to hold about 2 protein pairs (run 54); THP-1 has no
   unit that was not read.
3. *The model itself was never changed.* Every repair acted outside it or at its end. That a model trained under the
   TEG could be corrected is not tested.
4. *The yardstick is not low.* For the RNA a linear summary with nothing trained reads more than the state; a
   trained model has to beat it first.
5. *The evidence is narrow.* One library, one model, knockouts, linear readouts; runs 55 and 56 are exploratory.

**What is most needed: a place where the gap of the model costs a forecast and where questions are left to test a
repair.** The author now proposes the candidate with proteins for that
([Chen 2025](https://doi.org/10.1038/s41586-025-08795-5)) (not read in full), and had proposed on the night
before not to count it. What changed is this run. The count was then meant to confirm the naming rule, which did
not win. Now it is known where the state is weak: changes of narrow and middle breadth. The candidate knocks out
107 nuclear factors and measures 317 protein epitopes with the RNA (by the preprint of its method,
[Chen 2025, icCITE-seq](https://doi.org/10.1101/2025.01.11.632564)), and knockouts of
such factors may often be of that breadth, while the differences between donors are mostly broad, where the state
does as well as the yardstick. That is an expectation and not a result, so the first thing to do with the file is to
count: the protein pairs that change, and of those what the state reads, what the components of the control cells
read and what the RNA itself reads. Its cells were fixed, so their RNA may differ from what the model was trained
on; the Nature paper was not read in full, and what the file holds is known only when it is opened.

*Corrected on 6 December:* the candidate does not knock out 107 nuclear factors; that is another experiment of the
method's preprint. Its screen has 295 knockouts (905 guides), candidate regulators of FOXP3 with controls, read with
277 surface and 46 intracellular epitopes (the accepted manuscript, read for its design); see [chapter
2](../../chapters/2_correcting_the_model.md).

**The order of a repair, once there is such a place.** The cheapest first: the components of the control cells kept
beside the state, with nothing trained; then a state kept in blocks by the TEG; and only if those fall short, a
small model trained natively on the TEG. Each is tried on units set aside for development and then read once on
closed units, and has to beat two things: what is done now, and the linear summary that is not trained.

**Waiting for the owner:** the file of the candidate (28 GB, which could not be fetched from the author's
workspace); the word to make the second yardstick proposed above; any training.

## How to make the numbers again

```
python scripts/breadth.py --cells CELLS.tsv --library LIBRARY.npz --counts MEL_COUNTS... --counts-ifn COUNTS_IFN.npz \
       --states MEL_STATES... --thp THP1_ENC.npz --counts-thp THP_COUNTS.npz
python scripts/summary.py
```

`CELLS.tsv` is the list of run 52; the files are those of runs 53 and 54. About twenty minutes on two cores.
