# Count first: how many pairs can be judged, and of which kind — 29 November 2026

Run 54. Asked by the owner. Nothing was trained; no closed unit and no reserve donor was opened. What is counted and
why is in [`DESIGN.md`](DESIGN.md), committed before any gene value was read (`036192a`); the script was checked on
made-up values and committed before the reading (`7e89f6c`, and `e0f7f3c` for one line of the check against run 53,
found before any count file was opened). The count describes cells read before. It is not a confirmatory run.

Before the count the inventory of the re-audit (run 53, part A) was computed again: it comes back byte for byte.

## What was counted

385 units (a knockout in a condition; 179 knockouts) whose RNA counts are at hand, each read against the control
cells of its condition: 141 with no signal given, 149 in the co-culture, 95 under IFN-γ. Readouts: the 20 proteins,
and the 2,893 to 3,125 genes whose mean among the control cells is at least 0.5 per 10,000. A pair can be judged at
four errors, as in the account. *Replicated*: the same sign in both halves of the cells and at least two errors in
each. *The null*: 360 mock units made of control cells, read against the other control cells.

The script against run 53: on the 136 own transcripts both runs read, the errors agree to 6 × 10⁻⁷ and the same 121
reach four errors.

## The count

Gene readouts, all three conditions together ([`results/count.json`](results/count.json)):

| kind | pairs | four errors | replicated | what the null gives | changed 1.5-fold | 2-fold |
|---|---|---|---|---|---|---|
| **own**: the knocked-out gene's own transcript | 170 | 148 | 145 | 0 | 76 | 29 |
| **pathway**: IFNGR1, IFNGR2, JAK1, JAK2, STAT1, any other gene | 45,449 | 2,954 | 2,813 | 6 | 408 | 191 |
| **other**: any other knockout, any other gene | 1,118,093 | 687 | 604 | 143 | 31 | 8 |

By condition (replicated; in brackets what the null gives):

| | units | own | pathway | other |
|---|---|---|---|---|
| no signal given | 141 | 48 | 4 (2) | 132 (66) |
| co-culture | 149 | 61 | 1,722 (2) | 311 (53) |
| IFN-γ | 95 | 36 | 1,087 (1) | 161 (25) |

A mock unit shows 0.3 to 0.5 replicated pairs, and at most 2 to 5.

- **Own.** 145 of the 170 own transcripts above the expression filter are replicated. (Run 53 read every own
  transcript, with no filter: 151 of 276 at four errors.)
- **The five.** With no signal given they stay at the null (0 to 3 genes each). Under IFN-γ each moves 184 to 250
  genes, in the co-culture 318 to 372. This is 80% of every replicated pair of the count.
- **Every other knockout.** Of 370 units, 186 show no replicated gene beyond their own and 147 show one to three,
  which a mock unit also shows. 22 show four to nine and 15 show ten or more. About 460 pairs stand above the null,
  0.04% of the pairs read, and 31 of them change by a factor of 1.5. Ten knockouts move ten or more genes in some
  condition: TXNDC17 (15, 36 and 43 in the three conditions), EIF3K (15, 28, 22), NPC1 (27), HNRNPA1 (6, 24, 6),
  PTMA (19), VDAC2 (16), SLIRP (15), SSR2 (12), SET (12), NONO (8, 11, 10).
- **What they move is not noise.** The strongest genes of a unit are in [`results/count.json`](results/count.json):
  TXNDC17 moves PTGR1, GCLM, AKR1C2, TXNRD1; SMAD4 moves ID1 and ID3, SMAD3 moves PMEPA1; VDAC2, SLIRP and C1QBP
  move the mitochondrial transcripts (MT-ND, MT-CO); SSR2 moves SEC61B, SPCS2, CALR; HNRNPA1 moves HNRNPA3 and
  HNRNPA2B1; STAT3 moves B2M, HLA-A and HLA-B. Several knockouts share a direction (the mitochondrial ones). This is
  read off the names and was not tested.

Proteins, on the same 385 units (replicated; pairs in brackets): own 29 (42), pathway 70 (297), other 40 (7,361). A
mock unit shows none. The inventory of all 496 units is run 53's.

## What the 95 closed units are expected to hold

No closed unit was read. The rate per unit among the 93 units of run 52, which are the other half of the same lot,
times the number of closed units; the interval by resampling units.

| | closed units | own transcripts | gene pairs beyond own, above the null | broad events | protein pairs |
|---|---|---|---|---|---|
| no signal given | 47 | 15 [9, 22] | 7 [−3, 18] | 0 [0, 0] | 1 [0, 3] |
| co-culture | 48 | 12 [7, 18] | 62 [13, 131] | 4 [1, 8] | 1 [0, 3] |

The units of the final audit, drawn by lot from a larger pool on 22 November, give more (27 and 95 pairs, 1.5 and 9
broad events): the batches chosen by hand since then took units from the pool, and the closed units are what is left.

## What it means

By the two outcomes written before the count: **some other events are broad, so there is something to forecast for
an event never seen; and the closed units are expected to hold about four such events.**

- A sealed test on the closed units would have about 28 own transcripts, which any system that is told the event
  answers, and about 70 other pairs from about four events. Four events give no interval over events. **The closed
  units cannot carry a test of a model's forecasts for knockouts it has not seen.** They stay closed.
- What this library does hold is on units already read: the five (2,813 pairs, large), about ten other knockouts
  with a programme of their own (about 460 pairs, small), and the own transcripts. Work on them is development.
- A sealed test of forecasts for events never seen needs a data set with many events of broad effect.

What the author expected, written before: about half of the own transcripts (87% above the filter; the filter was
not in the expectation); the five move tens of genes each (hundreds); 5 to 15 broad units, 3 to 20 at 0.6 (37 units
by the rule as declared, 27 knockouts; the rule's line is 2 to 5 genes, and 15 units show ten or more); at least 30
pairs above the null in the closed units, 0.5 (about 69).

## Two checks added after the count

Both were made the same evening, when the three steps proposed after the count were audited again
([`NEXT.md`](NEXT.md)). Neither reads a unit that had not been read.

**Clones.** "Replicated" above means the two random halves of a unit's cells agree. In a pooled screen the two
halves can hold cells of the same clones, and then they agree for a reason that is not the knockout: a recent
preprint shows this on sixteen screens, this one among them ([Huang 2026](https://doi.org/10.48550/arXiv.2610.32962)).
So the count was made again under IFN-γ, the one condition whose guide labels are at hand here, with the halves made
of different guides: the unit's largest guide against its other guides. The null was made harder too: mock units of
three or four whole non-targeting guides, so that a mock unit carries its own clones
([`results/clones_check.json`](results/clones_check.json), 3,074 genes, 59 non-targeting guides of at least 40 cells).

| replicated gene pairs, IFN-γ | at four errors | in random halves | across guides |
|---|---|---|---|
| the five (5 units) | 1,141 | 1,087 | 1,056 |
| every other knockout (90 units) | 187 | 161 | 144 |
| a mock unit of 3 non-targeting guides (per unit; the largest) | 0.49; 5 | 0.38; 3 | 0.40; 4 |
| a mock unit of 4 non-targeting guides (per unit; the largest) | 0.36; 4 | 0.27; 3 | 0.27; 3 |

The count stands. Across guides the other knockouts keep 144 of 161 pairs, and the same knockouts lead: TXNDC17 44,
EIF3K 18, SSR2 11, SET 10, NONO 8. Shared clones are not what the count sees under IFN-γ. With no signal given and in
the co-culture the same check was not made: the guide labels of those cells are not at hand here.

**Families.** Could a rule that finds types among events be tried on the broad knockouts? A tally on
`results/count.json` ([`results/families.json`](results/families.json)): leaving out the five, 37 units of 24
knockouts show at least four replicated genes beyond their own. Calling two units of one condition alike when they
share three of their strongest genes, there is one family: C1QBP, CD47, SLIRP and VDAC2 in the co-culture, which all
move the mitochondrial transcripts (MT-CO, MT-ND). No other two knockouts are alike. The share of mitochondrial
transcripts is also a usual sign of the condition a cell is in, so this one family may not be a pathway at all.
**This library holds 24 events to type and at most one type to find.**

## Limits

- The 111 IFN-γ events whose RNA was never exported, and THP-1, are not in the count.
- A gene is read as the account reads it, cell by cell. A change of a group's mean that a few cells carry counts
  like any other.
- The null is made of control cells. A difference between cells that carry any guide and control cells would not
  be in it; that half of the units show nothing and that the five show nothing with no signal given speak against
  a large one.
- "Broad" is a line at the largest mock unit (2 to 5 genes). The table by number of genes is the better reading.

## Reproduce

```
python scripts/count.py --cells CELLS.tsv --library LIBRARY.npz --counts MEL_COUNTS... --counts-ifn COUNTS_IFN.npz --packs PACK...
python scripts/clones.py --library LIBRARY.npz --counts-ifn COUNTS_IFN.npz
python scripts/families.py
```

`CELLS.tsv` is the list of run 52. The count files of the 93 units of run 52 were written on the owner's machine
when their states were computed.
