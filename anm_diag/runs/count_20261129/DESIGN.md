# Count first: how many pairs can be judged, and of which kind

29 November 2026. Run 54. Asked by the owner on 29 November. **Nothing is trained. No closed unit and no reserve
donor is opened.** This document is committed before any gene value is read for the count. The count describes; it is
made on cells read before and is not a confirmatory run.

## 1. Why

The loop's rule since run 52: count the pairs that can be judged before anything is drawn. The owner asked what it
would take for a model to be corrected under the TEG. Whatever model is trained, it will be judged on events it has
not seen, so the first thing to know is how many (event, readout) pairs change at all, and of which kind. The 20
proteins are counted (run 53: 146 of 9,920 pairs). The RNA is not, except the knocked-out gene's own transcript (run
53: 151 of 276).

## 2. The units

Every melanoma unit read so far whose RNA counts are at hand:

| condition | units |
|---|---|
| no signal given, co-culture | the units of batches 2 to 4, of the final audit, and the 93 units of run 52 (opened then; development data now) |
| IFN-γ | the 95 knockouts whose counts were exported for run 51 |

Not in the count: the IFN-γ events whose RNA was never exported (their proteins are in run 53's inventory), and
THP-1. A unit needs at least 20 cells in each half.

## 3. The readouts

The 20 proteins, as the centred log-ratio. Every gene whose mean among the control cells of the condition is at least
0.5 counts per 10,000. Per cell a gene is read as the log of one plus its counts per 10,000, which is what the account
reads (run 53, part C).

## 4. A pair that can be judged

As in the account, unchanged: the change is the mean of the unit minus the mean of the control cells; its error is
the root of the two variances of the means; a pair can be judged at **four errors** (`account.MIN_SNR`).

About a million pairs are read and the counts of a gene are far from normal, so two things stand beside that number:

- **replicated**: the same sign in both halves of the cells (the halves of run 51), and at least two errors in each;
- **the null**: mock units made of control cells of the same condition (five partitions into groups of the median
  size of a unit; each group is read against the remaining control cells). What a unit shows with no event at all:
  the pairs of four errors, and those replicated, per unit, mean and largest.

Sizes are reported beside the counts: a change of (counts per 10,000 + 1) by a factor of 1.5 and of 2.

## 5. Kinds

| kind | event | readout |
|---|---|---|
| own | any | the knocked-out gene's own transcript; for a protein, a declared pair |
| pathway | IFNGR1, IFNGR2, JAK1, JAK2, STAT1 | any other |
| other | any other knockout | any other |

A **broad event**: a unit with more replicated pairs, beyond its own, than the largest mock unit of its condition.

## 6. What is reported

- Per condition and kind: pairs, pairs of four errors, replicated, and what the null gives; by size.
- Per unit: its replicated pairs beyond its own; the broad events by name.
- A check of the script against run 53: the own transcripts of four errors on the units of that run.
- **What the 95 closed units are expected to hold**, with no closed unit read: per condition, the rate per unit
  among the 93 units of run 52 (the other half of the same lot) and, beside it, among the units of the final audit
  (drawn by lot on 22 November), times the number of closed units. Interval: the units resampled 2,000 times (seed
  20261129).

## 7. What each outcome would mean, written before

- **Beyond own and pathway, nothing above the null.** A knockout of this library then has no effect on other genes
  that the loop can judge. A test on knockouts never seen can only ask whether the knocked-out gene's own transcript
  falls, which any system told the event answers. A model trained under the TEG could not be told from a table on
  this library, and the test has to come from events with a broad effect (signals, donors, disease) or from another
  data set.
- **Some other events are broad.** Then there is something to forecast for an event never seen. How many such pairs
  the closed units are expected to hold says whether a sealed test is possible here.

What the author expects: about half of the own transcripts can be judged (known). The five move tens of genes each
under IFN-γ and in the co-culture and stay at the null with no signal given. Of the other events most stay at the
null; 5 to 15 of about 380 units are broad (probability 0.6 that the number is between 3 and 20). That the closed
units are expected to hold at least 30 replicated pairs beyond own, above the null: 0.5.
