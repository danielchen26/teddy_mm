# A re-audit of the loop's own account

29 November 2026. Run 53. Asked by the owner after run 52 came back empty: where is the problem, really, and what is
the next step. **No new data, no training, no rule changed.** Every cell used here was read before. Nothing here is
confirmatory. This page is committed before the numbers are computed: what is asked, how, and what each answer
would mean.

## Why

Three things came together:

1. Run 52 set out to correct the head and its judge had one pair to work with.
2. The accounts of the final audit put 13 of 14 changes at "not in the input" (75% to 103%), and at most 12% at
   "held, not read", which is the part a head could recover.
3. Yet the transcript of a knocked-out gene is plainly lower in its cells (B2M 12.4 → 5.2 per 10,000; CD58 0.48 →
   0.26). `not_in_the_input` is defined as one minus what the best *view* of the input carries, and the view is 512
   components of the log counts. The author told the owner the label might not match the fact. That statement is
   itself audited here (B).

## What is asked

**A. The inventory.** Over every melanoma unit read so far (three conditions, 20 proteins): how many pairs change by
at least four errors, and of which kind: *own* (a pair the graph declares as direct: the knocked-out gene makes the
protein or its partner), *pathway* (the five knockouts of the IFN-γ pathway, the class run 51 found), *beside one of
those* (another protein of a unit that has an own or pathway pair), *other*.

**B. What "not in the input" is**, on the own pairs, where the answer to "is the gene affected" is known.

| | measured how | if it comes out … it means |
|---|---|---|
| B1 the group | the ratio of the gene's own transcript, knockout over control; and how much of the protein's change that ratio would give if protein followed transcript in proportion | *most of it*: the change is in the RNA of the group and the account's label is wrong at that level. *A small part*: the knockout removes the protein after transcription, and RNA cannot show it at any level |
| B2 the cell | `carried` (`account.reading`, unchanged) at the 512 components, at the 512 components **with the gene's own count added**, at the gene's own count alone, and at the state | *adding the gene lifts it*: the view was the limit, and every account that rests on it has to be made again with a better view. *It stays near zero*: no view of one cell's RNA holds it; the label stands, read as "not readable from a cell's RNA" |

**C. Where the model loses before its state**, measured where the input is known to hold the answer: the readout is
the knocked-out gene's own transcript, which is in the input by definition. For every knockout and condition whose
RNA is at hand and whose transcript changes by at least four errors: what the 512 components carry and what the
state carries.

| if the state carries … | it means |
|---|---|
| about what the view carries | the state keeps single-gene changes; nothing is lost before it even here |
| much less | the mean over gene positions loses single-gene changes: a located loss with hundreds of known-answer pairs — the first well-powered target the model link has had. Whether recovering it would matter for any *protein* is what B1 decides |

**D. What the loop's own forecast reads the state with.** By the code: is the head as shipped used anywhere in the
forecasts the audits judged?

## What is not done

No unit of the 95 still closed is opened. Nothing is fitted to be judged later. The numbers describe; the write-up
says what they change in how earlier results should be read, and proposes one next step with its count made first.
