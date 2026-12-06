# The reading of what a pair names — what came out

30 November 2026. Run 55, on the owner's word: repair the instrument, write the rule into the framework, count a
candidate with proteins. **Exploratory.** Every cell was read before; nothing was trained; no closed unit and no
reserve donor was opened. The rule, what would be measured and what the author expected were committed before any
number ([`DESIGN.md`](DESIGN.md), `50b3e95`).

## The answer in one paragraph

The rule *a readout follows what it is made from, above its background* is now in the framework
(`events.group_ratio`, `events.named`, `events.follows`; the account keeps what it forecasts beside its four parts,
as `in_the_group`). **As declared, it failed.** Where a gene has few counts it raised false alarms: 285 of the 7,097
pairs in which nothing changes, and over all pairs a squared error 2.6 times that of forecasting no change. The
cause is one line: a mean of zero among the cells of an event was read as a change of many errors. It was amended
once, after the result, to the error the two means would have if the event changed nothing: 5 false alarms in
7,097. In that form it forecasts about half of the change of a knocked-out gene's own protein with no record of
the event (0.48 of the squared change) and it adds to what the state reads. **It does not beat what the framework
already does for those pairs**, the size by the class of the edge: 0.47 against 0.42, a difference that is not
resolved over 13 genes. By the outcome written beforehand, it stays a reading of the instrument and is not used
for forecasts.

## What was measured

385 units of at least 50 cells in three conditions (95 under IFN-γ, 141 with no signal, 149 in the co-culture), 20
readouts: 7,700 pairs. The change is that of a readout against the isotype antibodies. 120 pairs change by four
errors, from 52 unit-conditions. `results/named.json` is the rule as declared, `results/named_amended.json` the
amended one; `results/pairs*.tsv` hold every pair.

**1. The pairs that change, by kind** (share of the squared change that is forecast; amended reading):

| kind | pairs | its part of the squared change | the named reading | the state | the named reading where it is used, else the state |
|---|---|---|---|---|---|
| own: the knocked-out gene makes the protein or its partner | 30 | 54% | **0.48** | 0.09 | 0.51 |
| pathway: the five knockouts | 58 | 34% | 0.45 | **0.80** | 0.85 |
| beside one of those | 10 | 1% | 0 | 0.16 | 0.16 |
| other | 22 | 11% | 0.05 | 0.07 | 0.11 |
| all | 120 | | 0.41 | 0.33 | **0.58** |

As declared the same table reads 0.48, 0.48, 0, 0.05 and 0.42 for the named reading: the pairs that change are
not where the declared form went wrong.

**2. Where nothing changes.**

| | as declared | amended |
|---|---|---|
| pairs in which the reading is used, of 7,700 | 929 | 68 |
| of them with a ratio of exactly zero | 857 | |
| pairs under two errors in which it forecasts more than four errors, of 7,097 | **285** | 5 |
| forecasts with the sign of the measured change | 301 of 511 | 62 of 66 |
| squared error over all pairs, as a share of forecasting no change: the named reading | **2.60** | 0.73 |
| the same: the state | 0.70 | 0.70 |
| the same: the named reading where it is used, else the state | 2.42 | **0.54** |

The 857 are genes with few counts (CXCR4, KIT, TEK, PDGFRA, KDR and ITGB3; PDGFRB four times): among the fifty to
three hundred cells of a unit none has a count, the ratio is zero, and the error of its logarithm, as declared,
called that many errors.

**3. Against the class, for own pairs.** All 42 declared own pairs with RNA at hand, 13 genes, each gene left out
in turn for the class; 30 of them change by four errors.

| forecast | share of the squared change |
|---|---|
| the class of the edge: the mean share of the other genes' own pairs, times the pair's level | 0.42 |
| the named reading (amended) | 0.47 |
| the state | 0.09 |

Squared error of the class minus that of the named reading: +1.5 [−11.9, 14.7] in the amended form, +0.3 [−13.4,
13.7] as declared; genes resampled. **Not resolved.** *Derived afterwards, not declared:* the named reading where
it is used and the class elsewhere gives 0.55 against 0.42, +3.7 [−3.2, 11.8]; five genes better, four worse, four
the same. Not resolved either.

**4. The first part of an account, by its three names**, on the 30 own pairs that change:

| what was called "not in the input" | median | quartiles | pairs |
|---|---|---|---|
| readable from one cell, at the best of four views (run 53) | 0.07 | 0.05 to 0.21 | 28 |
| forecast by the named reading in the group | 0.52 | 0.27 to 0.76 | 30 |
| the knocked-out gene's token is among the 2,048 positions, in its own cells (run 53) | 0.54 | 0.19 to 0.90 | 16 |

In 7 of the 30 the named reading is not used and forecasts nothing: CD274 in all three conditions, CD58 in two,
CD44 and IFNGR1 in one each. In five of them the transcript does fall to about half (0.48 to 0.56), in two to 0.84
and 0.87, but by 0.6 to 3.8 errors: with a hundred cells and few counts a halving does not reach four errors.

## Against what the author expected

| expected | probability | outcome |
|---|---|---|
| own, between 0.4 and 0.7 | 0.6 | 0.48: yes |
| pathway, at least 0.5 | 0.6 | 0.48 as declared, 0.45 amended: no |
| other, under 0.2 | 0.8 | 0.05: yes |
| where nothing changes, a forecast beyond four errors in under 3% | 0.6 | 4.0% as declared: **no**; 0.07% amended |
| smaller squared error than the class on own pairs, interval above zero | 0.5 | not resolved: no |
| the combination forecasts more of the changed pairs than the state alone | 0.75 | 0.58 against 0.33: yes |

## What it means

- **For the forecasts of the loop: nothing changes.** A knocked-out gene's own protein is forecast today by the
  class of its edge, and the transcript of that gene, read in the group, forecasts it no better. Counting what the
  framework does now (the state, and the class for the 42 own pairs), 0.43 of the squared change of all pairs is
  forecast; with the named reading where it is used, 0.47. That comparison was not declared.
- **The fault located in run 53 is real and, here, does not cost a protein forecast.** The state drops a single
  gene. What a single gene's transcript could add for its own protein is about half of that protein's change; the
  class of the edge already gets as much; and the rest happens after the transcript: a knockout cuts the protein and
  not always the message, and in seven pairs the fall of the message cannot be told from noise in one unit.
- **The instrument says more than it did.** "Not in the input" was one number about one cell. Beside it now stands
  what the group holds: for own pairs a median of 0.07 from one cell and 0.52 from the group.
- **Nothing here tests the model, and nothing is confirmatory.** The reading was amended after its result; the
  amended numbers describe these units and are not a test of the amended rule.

## Where the change that is not forecast lies

*Derived afterwards, on 30 November, from `results/named_amended.json`; exploratory.* The owner asked whether the
count on the candidate is still needed, and where the root of the problem is. Over the 120 pairs that change, with
the named reading where it is used and the state elsewhere, 58% of the squared change is forecast (with the class
of the edge in place of the named reading it is 58% as well). Each kind's part of the squared change, times the
share that is not forecast, gives the other 42 points:

| kind | points not forecast | can a better model of the RNA supply them |
|---|---|---|
| own | 26.1 | no: they do not show in the transcript of the gene |
| other | 10.0 | mostly not, by mechanism: 15 of the 22 pairs come from SSR2, TAPBP and ITGA3, genes of the processing, the delivery to the surface and the pairing of proteins. Not measured in this run |
| pathway | 5.0 | possibly: the one part known to be lost inside the model (runs 41 and 42: for IRF1, 0.89 in the input and 0.52 in the state) |
| beside an own or pathway pair | 1.0 | |

So on this library a better encoder has about 5 points to gain at most, and the closed units are expected to hold
about 2 protein pairs on which a gain could be tested (run 54). **The link that corrects the model has not closed
because the model is not what limits a protein forecast here.** Neither the repair nor the form in which the model
was trained is the binding constraint: with a perfect repair there would still be about 5 points to take.

Two consequences.

- *The count on the candidate with proteins loses its purpose.* It was to confirm the rule on fresh data, and the
  rule did not beat the class. Proposed: do not fetch the file for that.
- *What the verdict covers* (the owner asked, the same night). It is about this library alone: the melanoma screen,
  single-gene knockouts, RNA and 20 surface proteins. In it the change that is not forecast is almost never the
  model's doing, so a corrected encoder could not be seen to forecast better here. It does not say that TEDDY has no
  fault (the state drops a single gene; part of IRF1 is lost), nor that the model needs no correction, nor anything
  about other data: THP-1 is not in this split, and the donors, whose data also hold RNA and proteins, are not
  either. The reason lies in the data. Most proteins that change are a knocked-out gene's own, which the event
  itself tells and no model has to infer from RNA; others follow genes of protein processing and delivery, after
  the RNA; what does ask for RNA to protein is the five pathway knockouts, and of those the state carries 0.80;
  and 120 of 7,700 pairs change at all. Taking the verdict means no longer looking for a repair of the encoder on
  this library. It does not mean giving up the correction of the model.
- *The one decision.* Whether to go on and show an audit, then a corrected model, then a better sealed test, in a
  place where the model is the limit, counting first the faults that cost something. Candidates: donors and
  disease, where no event is named and the graph cannot stand in (the 73 reserve donors); a model with a planted,
  known fault, which is the cleanest and speaks for the method, not for TEDDY; Chen 2025, where the author expects
  the state to carry the broad changes as it does here (a guess). An earlier wording gave this as two ways to
  choose between; the verdict on this library stands either way.

## Where a model would be tested

*Asked by the owner on 30 November: what is the place that tests the model, when data with proteins were said to be
scarce, and what the reserve donors have to do with it. No new number; earlier runs are read again.*

A place tests the model when three things hold together: the change of the protein is in the RNA; no record of the
graph can stand in for the model (the event was never seen, or nothing is named); and questions are left that no run
has read. What was said to be scarce is one kind of data, knockouts with proteins measured: the two screens of this
repository, nearly used up, and one candidate. Cells with RNA and proteins measured together and no knockout are
many, and this repository holds some: the donors.

| candidate | in the RNA | the graph cannot stand in | questions never read |
|---|---|---|---|
| this library, the melanoma knockouts | mostly not (above) | no: the graph supplies the own pairs | about 2 protein pairs (run 54) |
| donors and disease | not settled | yes: no grouping of donors covers a member, and a donor's batch-mates say about a fifth of what it measured ([`../type_growth_20261124`](../type_growth_20261124/README.md)) | the 73 reserve donors |
| Chen 2025, knockouts of nuclear factors in T cells | not counted | yes, for a knockout never seen | all of it; not counted |
| public knockout data with RNA only (added the same night, below) | yes: what is tested is the RNA itself | yes, for a knockout never seen | thousands of events; it tests whether the representation is enough, not whether a protein is forecast better |
| a model with a planted, known fault | yes, by construction | yes | yes; it speaks for the method, not for TEDDY |

**The reserve donors.** The owner's aim of 16 November is a head that works on donors and diseases it has not
seen. Its data are blood cells with RNA and proteins and no knockout
([Stephenson 2021](https://doi.org/10.1038/s41591-021-01329-2)) (not read in full): healthy donors and patients
with COVID-19. One test was read once, on 40 donors drawn by rule, 20 healthy and 20 patients: the gain of a head
trained with more cells did not carry to that study, −0.013 [−0.022, −0.004]
([`../round1_coverage_20261116`](../round1_coverage_20261116/README.md)). The 73 donors that were not drawn stay
closed. They can serve as one more sealed test and no more, which is why opening them takes the owner's word.

**What is not settled there.** On those 40 donors 0.798 of the variation of the proteins is left unexplained even
by a readout fitted on the donor's own cells, at the state; whether that is noise of the measurement or signal the
state does not hold, the run could not say. On the eight development donors the account put 11 of 26 changes
outside the input, by the measure of one cell that run 53 corrected, and one part before the state
([`../one_loop_20261125`](../one_loop_20261125/README.md)); a donor is also a batch there.

**Proposed first, then set behind the next paragraph; not started.** Before any reserve donor: on the 48 donors
already read, count how much of a protein's variation is readable from the RNA and not from the state. Nothing
trained, nothing closed opened. If that is large, the donors are a place that tests the model and the 73 are its
sealed test; if it is small, they are not one either.

**The level of the RNA** (the owner's two thoughts of the same night: to show that the representation is not enough
at the level of the RNA is what would say the model needs changing or training; and a model built natively on the
TEG might solve much). The table above looked at proteins alone and lacked a row. At the level of the RNA the three
conditions hold on public knockout data: what is tested is the RNA itself, a knockout never seen has no record in
the graph, and the public sets hold thousands of events. It is not the multimodal task.

What is known at that level is run 53: of a knocked-out gene's own transcript the state carries a median of 0.01
(151 pairs); in THP-1 it carries 0.79 to 1.04 of PD-L1's change for the four knockouts that move more than 1,100
genes and 0.56 for IRF1, which moves 550. Two things are missing before that says the model needs changing. A
comparison: 512 numbers cannot hold twenty thousand genes, so any model loses something, and what has to be shown
is a loss of something that could be kept and that someone needs; changes of middle breadth, tens to hundreds of
genes, were never measured. And a use: for the protein forecasts of this library the representation is enough
(above); for which genes a knockout never seen moves, it has not been asked.

A model built natively on the TEG would, by design, keep what is named (a block of the state for each thing named)
and give a located fault a place to be corrected. It would not read what is not in the RNA (the 26 points of own
proteins above), and it could not be seen to do better on a library that does not test a model. It is a hypothesis:
the native model has been trained on symbolic tasks and not on cells, and in the public benchmark of 2025 no deep
model beat the simple yardsticks ([Ahlmann-Eltze 2025](https://doi.org/10.1038/s41592-025-02772-6)).

**Proposed, not started; the owner's decision.** One: with nothing trained, on the units already read, set the
knockouts out by the number of genes each moves and measure how much of each change the state carries. Two: if the
narrow changes are lost, that is the evidence that the model needs changing. Three: only then train a small model
built natively on the TEG, and test it sealed on public RNA data: more of the narrow changes carried, the broad ones
no worse, and the simple yardsticks beaten.

## The third thing: the candidate with proteins

The processed object of Chen 2025 (Zenodo record 16020737, one file of 28 GB) **was not fetched**: the host is not
on the allow list of the author's workspace, on the cloud side and on the owner's machine alike. The count on it
waits for the file.

What could be read without it is the preprint of the method
([Chen 2025, icCITE-seq](https://doi.org/10.1101/2025.01.11.632564), read through an account of its full text). Its
experiment in primary human CD4 T cells stains 277 surface and 40 intracellular epitopes, perturbs 107 nuclear
factors, and reads 59,777 cells; fixing and opening the cells costs 34% of the molecules and 23% of the genes
detected per cell, and transcript levels still correlate at 0.93 to 0.95 with fresh cells. A pair in which a
knocked-out gene has its own protein in the panel needs the two lists to meet: the knockouts are nuclear factors
and most of the panel is surface markers, so such pairs are likely a handful (the named intracellular epitopes
include IRF4, STAT3, T-bet, TCF7 and FOXP3), not hundreds. That is an estimate from the method's preprint, not a
count on the object of the Nature paper.

*Corrected on 6 December.* The numbers above belong to another experiment of the method's preprint. The screen of the
Nature paper (its accepted manuscript, read for its design) has 295 knockouts made by 905 guides, candidate regulators
of FOXP3 with controls, in CD4 T cells polarized toward regulatory T cells, read with 277 surface and 46 intracellular
epitopes. The estimate of own-protein pairs above does not apply to it; see [chapter
2](../../chapters/2_correcting_the_model.md).

## Limits

- One study, one library, units read before; the kinds and the classes are those of earlier runs.
- The law has no constant, and so no way to say that a protein outlasts its message; the class has one constant per
  class. On 13 genes neither is told from the other.
- The change is taken against the isotypes; the loop forecasts the centred log-ratio. The two were not compared.
- The combination with the state takes one or the other; where both hold the same change (the pathway pairs) a
  better combination would weigh them.

## Files

`scripts/named.py`; `results/named.json`, `results/pairs.tsv` (as declared); `results/named_amended.json`,
`results/pairs_amended.tsv` (amended). In the module: `anm_diag/events.py` (`group_ratio`, `named`, `follows`),
`anm_diag/account.py` (`chain`, `plan` and `account` take `named`), with tests.

```
python scripts/named.py --cells CELLS.tsv --library LIBRARY.npz --packs PACK... --states STATES... \
       --counts COUNTS... --counts-ifn COUNTS_IFN.npz [--reading amended]
```
