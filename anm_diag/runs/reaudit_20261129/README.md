# A re-audit of the loop's own account — 29 November 2026

Run 53. Asked by the owner after run 52 came back empty. **No new data, no training, no rule changed**; every cell
was read before, and nothing here is confirmatory. What was asked, and what each answer would mean, is in
[`DESIGN.md`](DESIGN.md), committed before the numbers (`6af2768`). One check was added while the work ran (the
tokens, below), because the design had called a gene's transcript "in the input by definition" and that turned out
to need checking too.

## The answer in one paragraph

There is no single fault. The last link of the loop (correct the model) was aimed, three times, at places where this
data has nothing for it: at the head, which no forecast of the loop uses; at the mean over gene positions through
one pair in THP-1; and at units drawn by lot, of which 1.5% change at all. Underneath is a fact the loop had not
measured: **the state keeps broad changes and drops single genes, and it drops them twice before the state** — at
the 2,048 positions the encoder is given, and at the mean over them. The account could not see this, because the
"input" it compared the state with was a third thing, 512 components, nearly as blind to a single gene as the state
is. What the loop did establish is untouched: its forecasts are made and judged for groups of cells, on data never
read.

## A. What there is to explain

Every melanoma unit read so far: 496 unit-conditions, 20 proteins, 9,920 pairs
([`results/inventory.json`](results/inventory.json)).

**146 pairs change by at least four errors: 1.5%.**

| kind | pairs | unit-conditions | share of the squared change |
|---|---|---|---|
| **own**: the knocked-out gene makes the protein or its partner (the 14 declared pairs) | 29 | 28 | **59%** |
| **pathway**: the five knockouts of the IFN-γ pathway | 72 | 10 | **30%** |
| beside one of those: another protein of such a unit | 20 | 8 | 2% |
| **other**: TAPBP → MHC-I, ITGA3 → CD49f, SSR2 → CD9, STAT3 → MHC-I, … | 25 | 19 | 9% |

## B. What "not in the input" is, on the own pairs

29 own pairs whose RNA is at hand ([`results/own_pairs.json`](results/own_pairs.json),
[`results/transcript_of_the_readout.json`](results/transcript_of_the_readout.json)).

**One cell.** `carried`, by `account.reading`, unchanged:

| what the readout is given of one cell | median | quartiles | largest |
|---|---|---|---|
| the 512 components (the account's "input") | 0.02 | 0.00 to 0.05 | 0.26 |
| the 512 components and the knocked-out gene's own count | 0.04 | 0.01 to 0.12 | 0.52 |
| the knocked-out gene's own count alone | 0.06 | 0.03 to 0.21 | 0.53 |
| the state | 0.02 | 0.00 to 0.07 | 0.26 |

The best of the three views reaches 0.20 in 9 of 29 pairs, all of them B2M or HLA-A, -B, -C: transcripts abundant
enough for one cell's count to say something. For the other 20 no view of one cell's RNA holds the change.

**The group.** The knocked-out gene's transcript falls to a median of 0.53 of its level in control cells (0.33 to
0.87). Where that gene is the protein's own gene (25 pairs): if the protein followed its transcript in proportion,
the fall would give **0.47** of the protein's change on the five proteins measured well above the isotypes (CD58,
CD47, CD59, PD-L1, CD44; 15 pairs), and 0.67 over all 25 (the others sit near the isotypes, where the protein
cannot fall further). For B2M → MHC-I the protein's own transcripts do not move (×1.02 to ×1.07) while the protein
falls by 1.3 to 1.9: all of it happens after transcription.

**So, against what was asked:** at the level of one cell the label mostly stands — it should read *not readable
from one cell's RNA* — and for the abundant genes the 512 components missed 0.2 to 0.5 that the gene's own count
holds. At the level of the group **about half of an own pair's change is in the RNA**, as the fall of the gene's
own transcript, and "not in the input, 97% to 102%" is wrong there. The account is made cell by cell and the
forecast is made for the group; the account answered the first and was read as the second.

*The author's statement to the owner on 29 November* ("the label does not match the fact") *is therefore half
right:* right for the group, mostly wrong for the cell.

## C. Where the model loses before its state

The readout is the knocked-out gene's own transcript ([`results/own_transcript.json`](results/own_transcript.json)).
276 knockout-conditions tested, **151** with a change of at least four errors.

| | median `carried` | quartiles |
|---|---|---|
| the 512 components | 0.16 | 0.05 to 0.27 |
| **the state** | **0.01** | −0.02 to 0.06 |

The state is below 0.10 in 129 of 151 pairs, and carries less than the view in 125. It reaches 0.5 in three:
STAT1 under IFN-γ and in the co-culture, and IFNGR2 under IFN-γ — genes whose own transcript is part of the
programme they control. The same in every condition (IFN-γ 0.02, no signal −0.02, co-culture 0.01).

**The tokens (added during the work).** [`results/context.json`](results/context.json), `scripts/context.py`, on
the 25,071 melanoma cells of the final audit:

- a cell has a median of 3,386 detected genes the checkpoint knows; the encoder is given 2,048 positions, and
  **95% of the cells fill all of them**. The encoder sees a median of **60%** of a cell's detected genes;
- in the cells where the knocked-out gene has a count, its token is among the positions in a median of **39%** of
  them (quartiles 19% to 63%; under one half for 59 of 99 knockouts). For 10 of 116 knockouts the checkpoint has no
  token for the gene at all;
- a knockout lowers its gene's count and so pushes the token out of the window: HLA-C 87% → 38%, SET 99% → 67%,
  TAPBP 55% → 28%, CD58 37% → 19%.

So "in the input by definition", as the design had it, is true of the RNA and not of what the encoder is given. The
two losses can be told apart: for the 31 pairs whose token is present in at least 80% of the cells, the state still
carries a median of **0.02** (the view 0.18). Present or not, the mean over positions does not keep it.

**THP-1** ([`results/thp1.json`](results/thp1.json)), five knockouts, PD-L1:

| knockout | genes it moves by four errors | what the state carries of PD-L1's change | the view |
|---|---|---|---|
| IFNGR1 | 1,190 | 0.88 | 0.93 |
| IFNGR2 | 1,252 | 0.81 | 0.83 |
| JAK2 | 1,227 | 0.79 | 0.83 |
| STAT1 | 1,132 | 1.04 | 0.95 |
| **IRF1** | **550** | **0.56** | 0.77 |

The one loss before the state the loop had located is the knockout with the narrowest change. Five points; it
agrees with the rest and proves nothing alone.

## The other kinds

- **pathway** (30%): on PD-L1 and MHC-I the protein's own transcript moves with it in 12 of 17 pairs (median
  ×0.48), and following it would give 0.90 of the change. It is in the RNA, broad, and the state carries 0.93 of it
  (run 51; every one of those 57 shares is carried cell by cell, none "by identity").
- **other** (9%): of 21 pairs with RNA, the protein's own transcript moves with it in two (STAT3 → MHC-I, ×1.2 to
  ×1.4). TAPBP, ITGA3 and SSR2 act after transcription (the transcripts of their proteins stay within ×0.9 to
  ×1.2); TXNDC17 → CD49f is on the line (×0.73, just under four errors).

## D. What the loop's forecast reads the state with

A readout fitted on the control cells of the stratum (`S0` in every audit). **The head as shipped is in no forecast
the loop made.** It appears in the first sealed runs and in the account's `as_trained`. Run 52 set out to correct a
part the loop does not use.

## What this changes, and what it does not

**Does not change.** The forecasts, the intervals and the final audit (run 49): they are made for groups, from the
state and the graph, and were judged on units never read. The known-answer check (run 51). The division of labour
they show is now measured: the state carries what is broad and transcriptional (30% of the squared change); the
graph's edges carry the rest (own 59%, other 9%), from records of the same pair.

**Changes.**

1. *The account's first part needs three names where it had one.* "Not in the input" has meant one minus what 512
   components carry of one cell. Not in the RNA of the group, not readable from one cell, and not given to the
   encoder are three different things, and for own pairs they come out near 0.5, 0.9 and 0.6.
2. *"Lost before the state" was understated wherever a single gene matters*, because the view it was measured
   against loses 84% of a single gene's change itself.
3. *The target of the last link.* Not the head. The state's loss of single genes: 151 pairs with a known answer at
   0.01, in two places (the window, the mean), where the loop had one pair before.

## What is proposed, and what it would cost

Nothing below is started; it waits for the owner.

1. **Repair the instrument.** Give the account its three inputs by name — the tokens given, a view that keeps the
   genes the pair names, and the group — and make the old accounts again. No data is spent. It is a change to the
   account, so it is a change of rule.
2. **Give the last link the target the re-audit found: a state that keeps the genes the question names.** A
   position guaranteed for the gene of the readout and the gene of the event, and their outputs kept beside the
   mean. No retraining of the encoder. The count, made first: of the 95 units still closed, about half would have
   an own transcript that changes by four errors (151 of 276 here), so some 50 pairs — a sealed test is possible
   for this question, as it was not for the head. What it would not show by itself: a better forecast of a protein.
   That is bounded by B — at most the half of an own pair that rides on its transcript, read for the group — and
   the closed units hold no own pair and none of the five, so that part could only be asked in retrospect.
3. **Where the model should matter more**: changes that are broad and transcriptional, which is what donors and
   disease are. That is the owner's stated aim and the 73 reserve donors; its method has had one development round.

## Files

`scripts/reaudit.py` parts A, BC, E, T; `scripts/context.py` (on the owner's machine: RNA and tokens only).
`results/`: `inventory.json` (A), `own_pairs.json` (B, one cell), `transcript_of_the_readout.json` (B and E, the
group), `own_transcript.json` (C), `context.json` (the tokens), `thp1.json`.
