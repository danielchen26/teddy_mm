# What the state holds of a knockout's change of the RNA, by the breadth of the change — design

Run 56, 30 November 2026. Written and committed before any number of this run is computed.
**Exploratory: every cell was read before. Nothing is trained, no closed unit and no reserve donor is opened.**

## Why

The owner's thought of 30 November: to show that the representation is not enough at the level of the RNA is what
would say the model needs changing or training. Run 53 has two pieces of that. Of a knocked-out gene's own
transcript the state carries a median of 0.01 (151 pairs). In THP-1 it carries 0.79 to 1.04 of PD-L1's change for
four knockouts that move more than 1,100 genes and 0.56 for IRF1, which moves 550. Nothing between one gene and
several hundred was measured, and nothing at the level of the RNA beyond the one gene. Two things are missing before
"the representation is not enough" says anything about the model
([run 55, "the level of the RNA"](../named_reading_20261130/README.md#where-a-model-would-be-tested)):

- **a use**: what someone needs from the state. Here: for a knockout the readouts were never shown, which genes it
  moves and by how much;
- **a comparison**: 512 numbers cannot hold twenty thousand genes, so any state loses something. What has to be
  shown is a loss of something that a summary of the same size keeps.

## What is read

**Melanoma** (Frangieh 2021): the 385 units of run 54, in three conditions, with the cells, counts and states read
before. **THP-1** (Papalexi 2021): the five knockouts of the development cells, 7,478 cells, as in part T of run 53;
a stratum of its own, where every knockout is broad.

*A pair* is a unit and a gene. A gene is judged if its mean among the control cells of the condition is at least 0.5
counts per 10,000. A unit *moves* a gene by the rule of run 54, unchanged: the change of log(1 + counts per 10,000)
is at least four errors on all cells, and at least two errors with the same sign in each half of the cells. The
*breadth* of a unit is the number of genes it moves, the knocked-out gene's own transcript left out. The breadth of
every melanoma unit is known from run 54 (189 units move none, 138 one or two, 33 three to nine, 15 ten to 99, ten
100 or more, which are the five pathway knockouts in two conditions); what the state holds of those changes is not
known.

## Three summaries of a cell, each of 512 numbers

- **the state**: the mean of the last layer, as in every run;
- **the 512 components**, as every run before made them: of the log counts of all cells of the stratum, the event's
  cells among them;
- **the 512 components of the control cells**: fitted on the control cells of the stratum alone and applied to every
  cell. This is the yardstick that counts here, because like the state it has not been shown the event.

## What is measured

For every pair that moves, the two shares of `account.reading`, by its own arithmetic:

- **read**: a readout of the gene fitted on the control cells of one half, applied to the cells of the other half:
  the share of the gene's change it gives. This is the use: the readout has never been shown the knockout.
- **carried**: one minus what the knockout still changes in the gene beside the summary; what any linear readout of
  the summary could give, the knockout's own cells included. Where a summary tells the event's cells from the
  control cells almost completely (`overlap` below 0.10), `account.reading` sets it to one, "held as the identity of
  the event"; that convention is kept and counted.

`account.reading` reads one pair at a time and would take hours for these pairs, so the same arithmetic is written
for all genes of a unit at once. It is checked against `account.reading` itself on 60 pairs drawn by seed, for each
summary; the two must agree to 0.02 in both shares, or the numbers are not used.

For a unit, over the genes it moves: **the share of the squared change that is read**, 1 − Σ(change − read)² /
Σ change², and the same for carried. A summary that contains the gene gives one; a summary with nothing of it gives
zero.

The units are set out by breadth, in classes fixed here: **the single gene** (the own transcript, pair by pair, as in
run 53), **3 to 9 genes**, **10 to 99**, **100 or more**. Units that move one or two genes are not read as units:
mock units made of control cells move up to two to five by chance (run 54). The class of 3 to 9 is close to that
and is reported with that said.

**The number that decides** is the share read by the state in the class of 10 to 99 genes, and there the paired
difference between the components of the control cells and the state, with an interval from 2,000 resamples of the
knockouts (a knockout with units in several conditions is drawn whole; seed 20261130).

## Checks

- the number of genes each melanoma unit moves must equal run 54's, unit by unit;
- on the own transcripts read in run 53, the state's and the components' shares must agree with run 53's
  (medians 0.01 and 0.16 carried);
- the 60 pairs against `account.reading`, above.

## What the author expects

Not confident. Share read by the state, median over units: under 0.2 for 3 to 9 genes, 0.15 to 0.45 for 10 to 99,
0.5 to 0.8 for 100 or more; rising with breadth (rank correlation above 0.3 over the units of three genes or more).
The components of the control cells read more than the state in the narrow classes, by about 0.1, and no more in the
broad one. One thing that speaks against the second expectation: for PD-L1 in THP-1 the state read more than the
components did (0.53 to 0.75 against 0.26).

## What each outcome would mean

- **A. Lost by the state, kept by the yardstick.** In the class of 10 to 99 genes the state reads a median under
  0.5, and the components of the control cells read more, with the interval of the difference above zero. Then the
  state loses, of changes of middle breadth, what a linear summary of the same size keeps without having seen the
  event: evidence at the level of the RNA that the representation can be bettered. A model to replace it would be
  tested by this same measure on public knockout data never read, and would have to beat these components.
- **B. Lost by both.** The state reads under 0.5 and the components do no better (difference not resolved, or the
  state ahead). Then 512 numbers of either kind do not hold a change of this breadth for an event never shown. That
  is no fault of this model against a simple one. It speaks for telling the state what to keep, which is the design
  of the TEG, and it shows no trained model to be worse than an untrained summary.
- **C. Not lost.** The state reads a median of 0.5 or more in the class of 10 to 99. Then on this library the single
  gene stays the only loss, and the argument at the level of the RNA has no evidence here.

Whatever comes out: the class that decides has 15 units from ten knockouts, and the broad class the five pathway
knockouts. It is a first look on one library. The curve itself needs public knockout data with RNA, which are not
at hand.
