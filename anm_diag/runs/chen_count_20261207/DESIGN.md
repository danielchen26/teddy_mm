# Chapter 2, step 2: the count on the development knockouts of Chen 2025 — design

Run 57, 7 December 2026. Written and committed **before any value of a count matrix is read**, under the plan of
[`chapters/2_correcting_the_model.md`](../../chapters/2_correcting_the_model.md) and after the lot of
[`chapters/2_seal/`](../../chapters/2_seal/). **Nothing is trained. No cell of a closed unit is exported, read or
summed.** The count describes; it decides only whether the place can test a model (the gate).

## The cells

The development units of `2_seal/units.tsv`: 197 knockouts and 13 non-targeting guides, 75,785 cells. The 1,931 cells
of the 13 guides are the control cells. Every cell is in one of two donors and one of 15 lanes; every knockout is in
both donors.

The export (`export_dev.R`, on the owner's machine) takes the development cells from the table of cells and writes
only their columns: RNA counts, the 277 surface and 46 intracellular epitope counts, and the table of cells. It checks
that the cells it writes are exactly the 75,785 of `units.tsv` and that none belongs to a closed unit.

## The readouts

- **Proteins**: 268 surface and 45 intracellular epitopes, the isotype controls left out (surface mIgG1k, mIgG2ak,
  mIgG2bk, rIgG2bk, rIgG1k, rIgG1l, rIgG2ak, rIgG2ck, ArmHamIgG; intracellular mIgG2b). Each panel is read as in
  chapter 1, the centred log-ratio: log(1 + count) minus its mean over the panel's epitopes in the same cell, the
  isotype controls included in that mean.
- **Genes**: every gene whose mean among the control cells is at least 0.5 counts per 10,000, read as log(1 + counts
  per 10,000), as in runs 54 to 56.

## A pair that changes

A pair is a knockout and a readout. Its change is the mean of the knockout's cells minus the mean of the control
cells; its error, the root of the two variances of the means. **A pair changes** if the change is at least four errors
on all cells, and at least two errors with the same sign **in each donor** (the knockout's cells of a donor against
the control cells of that donor). Run 54 replicated in random halves of the cells; it found afterwards that cells of
one guide descend from few transduced cells, so random halves share clones and can agree where the knockout does
nothing. Two donors are two people: no clone is in both.

**The null.** Mock units of control cells: the 13 guides are split at random into four groups of three (one left
over), five times (seed 20261207), 20 mock units; each is read against the cells of the other ten guides by the same
rule. What a unit shows with no knockout: the protein pairs and the genes that change, per mock unit, mean and
largest.

## Kinds

| kind | pair |
|---|---|
| **own** | a knockout and an epitope of its own gene's product, declared below from the names alone |
| **broad** | any other pair of a knockout that moves more genes, its own transcript left out, than the largest mock unit |
| **other** | the rest |

Own, declared before any value is read (the development knockouts are marked †): BATF3 – BATF3; BCL11B† – BCL11B;
CCND3† – Cyclin-D3; CD3E – CD3; FOXP1† – FOXP1; FOXP3† – the four FOXP3 epitopes; GATA3† – GATA3; IKZF3† – Aiolos
(two); IRF4† – IRF4; LCP2† – phospho-SLP-76; MAPK1† – ERK2 and phospho-p44/42; SLC3A2† – CD98; STAT5A and STAT5B† –
phospho-STAT5; ZBTB7B† – ThPOK. CD3D – CD3 is not own: the antibody binds CD3ε.

## Four summaries of a cell, each read by a readout fitted on control cells

1. **the state**: TEDDY-G 70M, the mean of the last layer, made by the official tokeniser as in chapter 1 (counts
   per 10,000 divided by the gene medians, the 2,048 largest in order). Genes are named by symbol in this file; they
   are mapped to TEDDY's vocabulary through the 10x GRCh38-3.0.0 feature table, as teddy_mm maps its own genes
   (`tools/symbol_map_10x.py`). The share of counts that maps is reported. As in runs 53 to 56, each cell's state
   is scaled to unit length.
2. **the first yardstick**: 512 components of log(1 + counts per 10,000) of the genes detected in at least 1% of the
   control cells, fitted on the control cells alone, as run 56 made them.
3. **the second yardstick**: 512 components fitted on the control cells and the cells of the other development
   knockouts. The knockouts are split into ten folds by seed 20261207; a knockout is read with the components fitted
   without its fold. It has seen as much as a model trained on these knockouts would, and never this one.
4. **the RNA itself**: the same log values of the same genes, whole: what the two yardsticks summarize.

**What is read** is the `read` share of `account.reading`: a readout of each epitope fitted on the control cells of
one half of the cells and applied to the knockout's cells of the other half, both ways, the change and what is read
summed over the two (`rna_breadth_20261130/scripts/breadth.py`, `shares`). The halves are those of every earlier run:
by a hash of the cell's name. For the three summaries of 512 numbers the arithmetic is `shares`, unchanged. For the
RNA itself, with more columns than control cells, the same ridge is solved in its dual form, and its grid of weights
is extended from 10³ to 10⁵: what a model of the RNA could at most take should not be cut short by the grid. The
`carried` share is reported for the three summaries of 512 numbers and not made for the RNA itself.

Over a set of pairs, **the share of the squared change that is read**: 1 − Σ(change − read)² / Σ change².

## What is reported

- Per kind: protein pairs that change, knockouts with at least one, Σ change², and the share read by each of the four
  summaries; beside them, what the null gives.
- Per knockout: genes moved, protein pairs that change, the four shares.
- The knocked-out gene's own transcript: how many fall at four errors (a check that the knockouts work).

## The gate, as the plan fixed it, computed here

- **G1.** The closed third is expected to hold at least 20 knockouts with a protein pair that changes, and at least 60
  such pairs. Expected = (development count − what the null gives for 197 units) × 98 / 197. The null's part: the
  mean per mock unit of pairs that change, and the share of mock units with at least one, times 197.
- **G2.** Over all protein pairs that change, the RNA itself reads at least 0.10 more of the squared change than the
  state does, and the 95% interval of the difference is above zero (2,000 resamples of the knockouts, seed 20261207).
- **G3.** At least half of that squared change lies in pairs that are not own.

The place tests a model only if all three hold. If it does not, chapter 2 says so and stops on this file.

## Checks

- **States**: the same code makes the states of 96 cells of chapter 1 whose states are stored; the largest difference
  must be at most 10⁻⁴, or no state is used.
- **The arithmetic**: on 60 protein pairs drawn by seed, `shares` against `account.reading` itself for each summary of
  512 numbers, within 0.02 (run 56); the dual ridge against `ridges` on 400 genes, readouts within 10⁻⁶.
- **The seal**: the export holds the 75,785 development cells and no other.

## What the author expects

Not confident. Pairs that change among 197 × 313: 400 to 2,000, in 60 to 140 knockouts beyond the null; G1 passes
(probability 0.9). Many knockouts are of glycosylation and of the secretory path (ALG, DPAGT1, DDOST, RPN, GANAB,
TRAPPC and others); they may change many surface epitopes after the RNA, which no summary of the RNA can read. Own
pairs hold 0.1 to 0.3 of the squared change; G3 passes (0.85). The state reads 0.2 to 0.4 of it; the RNA itself reads
more by 0.0 to 0.2; G2 passes with probability 0.35.

## What each outcome would mean (from the plan)

- **The gate fails.** The encoder is not the limit here either, and the inner loop needs a place of another kind. If
  G2 fails because neither the state nor the RNA reads the change, the proteins change after the RNA, as in chapter 1.
- **The gate passes.** There is something in the RNA that a model could take and TEDDY does not, enough of it outside
  own proteins, and enough questions closed to test a correction once. Step 3 follows, the cheapest correction first;
  any training waits for the owner's word.

## Risks

The cells were fixed: their RNA is not what TEDDY was trained on. The centred log-ratio of a panel moves every epitope
when many fall at once (a compositional effect); the same values enter every summary, so the comparison holds, but a
pair can change through the others. 13 control guides are fewer than the knockouts' cells; the readouts are fitted on
about 965 control cells per half.
