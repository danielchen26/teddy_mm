# Chapter 2: correcting the model itself — the plan

Written on 4 December 2026, on the owner's word to close chapter 1 and go on. Every threshold below is fixed before
the file it applies to is opened. **Where it stands, 7 December:** steps 0 to 2 are done. The file was opened, the lot
sealed ([`2_seal/`](2_seal/)), and the count made on the development knockouts
([run 57](../runs/chen_count_20261207/)). **The gate fails on G2, by 0.003, and chapter 2 stops on this file.** The
closed third stays unread. Chapter 1:
[`1_knockout_screens.md`](1_knockout_screens.md).

## The question

Can an audit lead to a change of the model itself that a sealed test then shows to be better? Chapter 1 closed the
loop on the model with the graph and located a fault of the encoder: the state keeps less of a change of a few genes
than 512 components of the control cells do. It could not show a corrected model, because there the fault costs no
protein forecast and no questions were left.

## What chapter 2 is for, and what it is not

It is for the framework's own claim: audit, then a corrected model, then a sealed test. It is not the owner's aim for
teddy_mm of 16 November, a head that works on donors and diseases it has not seen. On donors the encoder is not where
the limit lies (chapter 1, the line on donors); what is missing there is coverage of the study. If chapter 2
succeeds, TEDDY is better at reading knockouts of narrow or middle breadth, and nothing follows for unseen donors.

## Where: what the place must have

Three things together, and enough of them.

- **The change is in the RNA**, so that a model of the RNA could take it: the RNA read without any model reads more
  of the changing proteins than the state does.
- **The graph cannot stand in**: the change is not one the graph forecasts from records it already has, as it does a
  knocked-out gene's own protein.
- **Questions are left** that no run has read, enough to carry one sealed test.

The candidate is the screen of [Chen 2025](https://doi.org/10.1038/s41586-025-08795-5) (the accepted manuscript, read
for its design; an author correction followed on 10 July 2025,
[10.1038/s41586-025-09356-6](https://doi.org/10.1038/s41586-025-09356-6)). Primary human CD4 T cells, polarized
toward regulatory T cells (anti-CD3 and anti-CD28 with TGF-β, IL-2 and ascorbate), carry one of 295 knockouts made by
905 guides: candidate regulators of FOXP3 from a genome-wide screen, with controls. Each cell is fixed and
permeabilized, and its RNA is read with 277 surface and 46 intracellular epitopes. How many cells the processed file
holds was not stated in what was read (it holds 114,398: step 0). It is chosen because it has knockouts, RNA and proteins in the same cell, many
more knockouts than chapter 1 had, and regulators of a transcription factor among them, whose changes may often be of
narrow or middle breadth, where chapter 1 found the state weakest. That is an expectation; step 2 counts it. The
others were weighed and set aside: the donors (the encoder is not the limit there); the public screens with RNA alone
(they test the representation, not the multimodal task); a model with a fault planted by hand (it would speak for the
method and not for TEDDY; kept in reserve).

*Corrected on 6 December.* An earlier version of this plan described the screen by another experiment, reported in
the preprint of the method ([Chen 2025, icCITE-seq](https://doi.org/10.1101/2025.01.11.632564)): 107 nuclear factors
knocked out and 59,777 cells. That is not the screen of the Nature paper.

## Step 0. The file (the owner's)

One `.rds` file of 28.0 GB under CC BY 4.0, Zenodo record 16020737 (found on 29 November and not opened again since;
the text of the paper read lists the sequencing at DDBJ, PRJDB16517, and the scripts on GitHub, so the record's title
is to be checked before the download). It cannot be fetched from the author's workspace. It goes to the owner's machine, into the folder of local outputs. `readRDS` holds the whole object in
memory, which may need more memory than the file is large. Then `tools/inspect_rds.R` writes what the object holds
and its table of cells, and reads no value of a count matrix. TEDDY's states for these cells are computed on the
owner's machine, as for chapter 1.

*Done on 7 December.* A Seurat object of 114,398 cells: 29,297 genes, 277 surface and 46 intracellular epitopes, 907
guides; 295 knockouts, each in both donors, and 2,938 control cells with 20 non-targeting guides
([`2_seal/`](2_seal/README.md)).

## Step 1. The split, sealed before any count is read

The unit is the knockout, with all its cells. From the table of cells alone, a third of the knockouts are drawn by
lot (seed 20261204) and closed; the controls are split the same way. The lot and the sha256 of the file are committed
before any count matrix is read. The closed knockouts are not read until step 4.

*Sealed on 7 December.* Closed: 98 knockouts and 7 control guides (38,613 cells). Development: 197 knockouts and 13
control guides (75,785 cells). The lot, the method and both sha256 are in [`2_seal/seal.json`](2_seal/seal.json).

## Step 2. The count, on the development knockouts (nothing trained)

For each knockout: the genes it moves (the rule of run 54) and the protein pairs that change (four errors on all
cells, two in each half). For the pairs that change, what is read of the change, by a readout fitted on control cells
and never shown the knockout:

- from the state;
- from 512 components of the control cells (the first yardstick, run 56);
- from 512 components fitted on the control cells and the other development knockouts, never this one (the second
  yardstick: a summary that has seen as much as a trained model would);
- from the RNA itself, as many genes as are measured (what a model of the RNA could at most take).

The change that is not forecast is split by kind, as in run 55: a knocked-out gene's own protein, the knockouts that
move many genes, the others.

## The gate, fixed now

The place tests a model only if all three hold on the development knockouts:

| | the condition | why |
|---|---|---|
| **G1** | the closed third is expected to hold at least 20 knockouts with a protein pair that changes, and at least 60 such pairs | the knockout is the unit of every interval; with fewer, a difference seldom resolves |
| **G2** | the RNA itself reads at least 0.10 more of the squared change of those pairs than the state does, the interval above zero | there is something a model of the RNA could take and TEDDY does not |
| **G3** | at least half of that squared change lies in pairs other than a knocked-out gene's own protein | the graph forecasts own proteins by the class of their edge; a model is needed for the rest |

If the gate fails, chapter 2 says so and stops on this file. That would be a second library where the encoder is not
what limits a protein forecast. The model with a planted fault is then the owner's decision.

*Counted on 7 December* ([run 57](../runs/chen_count_20261207/)). G1 holds: the closed third is expected to hold 55.8
[49.3, 62.3] knockouts with a protein pair that changes, and 433 [333, 548] pairs. G3 holds: 0.992 of the squared
change is in pairs that are not own. **G2 fails**: over 881 protein pairs that change, the RNA itself reads 0.377 of
the squared change and the state 0.281, a difference of 0.097 [0.066, 0.129], short of 0.10. The state reads as much
as 512 components of the control cells (0.284); components that saw the other knockouts read 0.313. Most of the
change, 0.62 of it, is read by no linear readout of the RNA.

## Step 3. Corrections of the model, on the development knockouts

The cheapest first, each read by the same readouts, leaving one knockout out at a time:

1. **A state kept in blocks by the types of the TEG**, with nothing trained (run 40 did this by hand for one event).
2. **A small model trained natively on the TEG**, only if the first falls short, and only on the owner's word: it is
   training.

A correction goes forward only if it reads more than the unchanged state and no less than the second yardstick, with
the interval above zero, and loses nothing on knockouts that move many genes. A summary kept beside the state is not
a correction of the model: it is what the yardsticks measure.

## Step 4. The sealed test, once

Its design, its pass lines and its scoring are committed first; the closed knockouts are then read once, on the
owner's word. It passes if, on the closed knockouts, the corrected model reads more of the changing protein pairs
than the unchanged one (interval of the difference above zero), no less than the second yardstick, and no worse on
broad changes.

## What each outcome would mean

- **The gate fails.** The encoder is not the limit here either, and the inner loop needs a place of another kind.
- **The gate passes and a correction passes the sealed test.** For the first time an audit has led to a corrected
  model that a sealed test confirms.
- **The gate passes and no correction passes.** The fault is located and costs forecasts, and neither a typed state
  nor a small native model takes it back. That is a finding about the corrections, and it weighs against the
  hypothesis that a model built on the TEG can be corrected where TEDDY cannot.

## Risks known now

The cells were fixed, which costs RNA (the preprint of the method reports 34% fewer molecules and 23% fewer genes per
cell), and
they are primary T cells: TEDDY may read them less well than it read the cell lines of chapter 1. What the file holds
is known only when it is opened. Computing the states needs time on the owner's machine.

## What needs the owner's word

The download (given on 6 December, done on 7 December). Any training (step 3, second correction). The sealed read (step 4). The 95 closed melanoma units and
the 73 reserve donors stay closed throughout.
