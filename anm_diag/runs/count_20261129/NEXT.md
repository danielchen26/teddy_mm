# After the count: the three steps audited again, and the public data that could carry the test — 29 November 2026

Asked by the owner: audit the three steps proposed after the count and say how much of each can be done; then look
for public perturbation data on which a model built on the TEG could be shown to work on cells. Nothing was trained,
no data set was downloaded, no closed unit and no reserve donor was opened. The papers were found through PubMed,
bioRxiv, arXiv and a web search; what was read of each is said at the end.

## The three steps, audited again

| step, as proposed | what this library gives it | how much can be done |
|---|---|---|
| 1. No training: let the rule that proposes types find them among the broad knockouts | 24 knockouts to type and one family to find ([`results/families.json`](results/families.json)), which may be the condition of the cells and not a pathway | All of it, in minutes. It answers almost nothing: one family found or missed is an anecdote, and it says nothing about the type of an event never seen. Worth running only to see that the code path works. |
| 2. Write the data in TEG form; train two small models of equal size, one given the typed event and one not; leave events out | 179 knockouts, of which 5 + 24 move more than their own transcript; the own transcript is answered by anything that is told the event (145 of 170) | Half. The data format is worth writing, because the same format reads the public sets below. The comparison is not worth running here: with 29 informative events its outcome is known beforehand and it has no interval over events. |
| 3. A sealed test on public data | nothing: the 95 closed units are expected to hold about four broad events | This is the step that has to carry the weight, and development has to move there too, not only the test. |

The clone check added to the count ([`README.md`](README.md)) does not change this: the count stands.

**Why.** A model that takes typed events can only be tested where there are many events of broad effect, replicated
by something other than the same clones, and where the types have a known answer. This library was built for another
question: three conditions and twenty proteins around one pathway. It stays the place where TEDDY is audited.

## What "works on cells" would have to mean

Two layers. The first: its forecasts are no worse than the simple rivals'. The second, which is what the loop needs:
when the audit points at a part of the model, that part can be changed, and a sealed test gets better.

The design ([`../typed_state_20261125/DESIGN.md`](../typed_state_20261125/DESIGN.md)) makes the first three claims
below, and the native model of the owner's other project the fourth. Each can be tested on a data set that has a
known answer, against a simple rival:

| claim | on cells | known answer | simple rival |
|---|---|---|---|
| **A. Types.** Events that no readout tells apart are one type | knockdowns of one protein complex; cytokines of one family | CORUM complexes; cytokine families and receptors | clustering the mean profiles |
| **B. Composition.** Two events on different blocks add; on the same block they do not | two genes perturbed in one cell | the measured double | the sum of the two singles |
| **C. Context.** What an event does depends on the state it meets | one knockdown at rest and after stimulation; one cytokine in sixteen cell types; one line against another | the measured profile in the other context or donor | the mean over contexts; a linear model |
| **D. Histories.** The state is what the history leaves | signals given in sequence over days | the sequence that was given | a classifier on the final RNA |

The public yardstick is hard. On double perturbations no deep model was better than the sum of the two singles; on
single perturbations never seen none was consistently better than the mean of the training set or a linear model;
and on the 5,035 interactions found among 124,000 no model was better than predicting no change
([Ahlmann-Eltze 2025](https://doi.org/10.1038/s41592-025-02772-6)).

## The data

| data set | events | what replicates an effect | serves | access and size | limits |
|---|---|---|---|---|---|
| [Replogle 2022](https://doi.org/10.1016/j.cell.2022.05.013): CRISPRi in K562 (all expressed genes, day 8; essential genes, day 6) and RPE1 (essential genes, day 7) | more than 2.5 million cells; 2,987 of 9,608 knockdowns change the cell as a whole (11 of 585 controls do); **1,973 strong events** (at least 50 genes changed); 327 CORUM complexes present, members correlate at 0.61 against 0.10 | most genes carry one library element (two guides in one vector), so there are no independent guides; the second cell line replicates the essential genes | A, C (two lines), the yardstick for events never seen | browser with single-cell and pseudobulk files (gwps.wi.mit.edu); read by `pertpy` in the scPerturb format; sizes not checked | RNA only; cell lines |
| [Norman 2019](https://doi.org/10.1126/science.aax4438): CRISPR activation in K562, singles and pairs | 287 perturbations (132 pairs and their singles), about 110,000 cells, 273 cells per perturbation (median) | one pooled experiment | B, the yardstick for doubles | small; read by `pertpy` | a weighted sum of the two singles already explains 71% of the variance on average; few pairs; one line |
| [Zhu 2026](https://doi.org/10.1016/j.cell.2026.08.002): CRISPRi of all expressed genes in primary human CD4 T cells at rest, 8 h and 48 h after stimulation | about 22 million cells with one guide; 11,527 genes with an estimate; 575 cells per gene and condition (mean); the median knockdown changes 2 genes, the top 5% more than 427; **3,341 strong events** from 1,860 regulators in 111 clusters, a third of them coherent in only one or two of the three conditions | **four donors and two guides per gene** | A, C, and a two-step history (knockdown, then stimulation, with its time) | cell-level counts, pseudobulk counts and estimates on the CZI Virtual Cell Models platform; raw data GEO GSE314342; large | RNA only (probe-based); one stimulation |
| [Oesinghaus 2025](https://doi.org/10.64898/2025.12.12.693897), preprint: 90 cytokines and a control on blood cells of 12 donors, 24 h | 9,697,974 cells, 16 cell types; strong responses to IL-1, the common-γ-chain interleukins, IL-4, IL-10, the interferons and IL-32-β, most other cytokines act on one or a few cell types | **twelve donors** | A (families), C (cell type, and four donors with a high interferon baseline), edges (a cytokine that acts through a second one: IL-2, IL-12 and IL-15 on monocytes through the IFN-γ of NK cells) | per the provider's page: pseudobulk about 6 GB, cells 41 GB, CC BY-NC 4.0 | no gene is perturbed; one time point, so direct and indirect effects are mixed |
| [Hutchins 2026](https://doi.org/10.1038/s41592-026-03213-8): signals given in sequence to human embryonic stem cells | three screens of 19,155, 11,857 and 9,921 cells; combinations of six pathways given in sequence, over up to four steps; 64 conditions in two of the screens | — | **D**, the only one with ordered histories longer than two | small; whether the data are public could not be confirmed (the journal's page could not be opened from here) | about 150 to 300 cells per condition |
| [Zhang 2026](https://doi.org/10.1016/j.cell.2026.08.035) (not read in full): 1,100 drug and dose conditions in 50 cancer cell lines | 100 million cells | — | C (cell line), amplitude (dose) | very large | a drug has several targets, so the types have no clean answer |
| this library (run 54) | 179 knockouts at hand in three conditions; **29 events that move more than their own transcript** | guides (checked under IFN-γ) | the audit of TEDDY; the only one with proteins | at hand | too few events |

Two more things that bear on the choice. A typical knockdown is estimated to change about 45 genes and a typical
essential gene more than 500, most of it below what a standard analysis detects
([Nadig 2025](https://doi.org/10.1038/s41588-025-02169-3)) (not read in full): the count here, where half of the
units show nothing, is what the field sees. And on the drug atlas and the cytokine atlas a small generative model
given only the labels of a condition is reported to come close to the agreement between repeated measurements
([Conci 2026](https://doi.org/10.64898/2026.10.30.763081)) (not read in full): there the usual task leaves little
room for any model to stand out.

## Reading

- **There is such data for A, B and C**, with roughly a hundred times the events of this library (1,973 and 3,341 strong
  events against 29), with known answers for the types, and in two sets with donors as replicates.
- **For D there is only small data.** D is the claim that set the native model apart on symbols (long histories). A
  cell in a pooled screen carries one or two events. So public cell data can show that the model works on cells in
  the sense of A to C; it cannot today show the long-history advantage at scale.
- **The bar is public and high.** A realistic "works": as good as the sum, the mean and the linear model on the
  yardstick, and the known types found. A win over them would be news and is not to be promised.
- **The clones lesson carries over.** Where a screen offers donors or independent guides, replication is judged
  across them and not across random halves of cells ([Huang 2026](https://doi.org/10.48550/arXiv.2610.32962)).
  Replogle 2022 offers neither for most genes; its second cell line is the replicate.
- **These sets measure RNA only, so they serve another line of work than the audit of TEDDY.** Line 1 is the audit
  of TEDDY, RNA to protein, on the two screens that measure both in the same cell (the melanoma screen and the THP-1
  screen); it needs none of this. Line 2 would be a small model trained under the TEG, from an event to the change of
  the RNA; it is not the multimodal task. In the usual collection of public perturbation data (scPerturb, version
  1.4) the only sets with proteins are those two screens; newer sets were not searched for.
- An event, in these sets: a gene switched on (Norman 2019), a gene turned down (Replogle 2022; Zhu 2026, followed by
  a stimulation), a cytokine added (Oesinghaus 2025), rounds of signals given in sequence (Hutchins 2026), a drug at
  a dose (Zhang 2026). A strong event is one that moves many genes.

## Proposed for line 2, not started

1. Count first, on pseudobulk-size files: for each candidate, how many (event, gene) pairs can be judged across its
   own replicates, by the rule of the count.
2. Development on Norman 2019 (small; B and the yardstick for doubles) and on Replogle 2022, essential genes in K562
   and RPE1 (A against CORUM; C across the two lines; the yardstick for events never seen).
3. The sealed test inside Zhu 2026, by lot and declared before its test part is downloaded: perturbed genes held out
   and one donor held out. It is another laboratory, primary cells and another technology than the development sets.
4. Hutchins 2026 for D, if its data turn out to be public.

Each of these needs the owner's word, and so does opening line 2 at all: nothing is downloaded and nothing is
trained before it.

## Line 1: why its inner part has not closed, and public data that measure proteins

Added late on 29 November. The owner asked whether line 1 cannot close because no model was trained natively under
the TEG and no matching data can be found; and asked for the search for public data with proteins to be finished.

**What has closed and what has not.** The outer loop has closed: a forecast, a sealed test, a repair computed
outside the model, the final test. The inner part has not: the audit points at a fault, the model itself is changed,
and a sealed test gets better. Three reasons, by how sure they are:

1. *Established.* Three trainings were aimed at the wrong place (runs 38, 50 and 52). The fault was located only on
   29 November (run 53): the state does not keep a single gene (151 pairs, median 0.01), while it keeps a broad
   change (0.93). No repair has been aimed at it since; the nearest thing is the untrained typed state of
   25 November (IRF1: 0.40 to 0.27, with 0.18 as the floor).
2. *Established, and corrected on 30 November.* Whether a **protein forecast** gets better cannot be judged on this
   library: the questions in which one gene decides a protein are few, 42 pairs of a knockout and its own protein in
   the units read and about two expected in the 95 closed units (run 54). Whether **the state keeps the knocked-out
   gene** can be judged: about 27 own transcripts are expected in the closed units (15 and 12 in the two conditions,
   run 54). Run 53 had proposed exactly that test, and this note first left it out.
3. *A hypothesis, not a cause:* that a model has to be trained under the TEG before it can be corrected. Other
   repairs exist (a state that keeps the named genes; training the encoder). None of them can be judged before
   reason 2 is lifted.

**So the located fault can be closed on this library, with neither a native model nor new data.** New data are
needed only for the other question, whether a protein forecast gets better.

**Where a forecast falls short, and what repairs each place** (added 30 November; the owner asked whether the loop
stayed open because the trainings were aimed at the wrong place, whether training under the TEG was the right idea,
and what other repairs there are). The census of 25 November
([`../batch2_forecast_20261125`](../batch2_forecast_20261125/README.md), 34 accounts, development data) already says
where the open part of an account lies:

| open part | accounts, of 34 | what repairs it | where that stands |
|---|---|---|---|
| not in the input | 23 | tell the forecast the event. Outside the model: the edges of the graph. Inside: the event written into the input, and training | outside: done, and the final test passes. Inside: never tried; it needs many events with proteins to train on and to judge |
| held in the state, not read | 8 | another reading method | a readout fitted on control cells, with records of events of the same type, reads it (run 41). Correcting the head was tried once (run 52): the head is in no forecast, no conclusion |
| lost before the state | 1 (IRF1) | change the state | of IRF1's change of PD-L1 the input holds 0.89 and the mean state 0.52; the state typed by hand, nothing trained, 0.73 (run 40); the averaging trained, 0.66, and 0.64 with the labels shuffled (run 50); the last layer trained does not bring it back, and the same with the labels shuffled (run 38) |

**Correction, 30 November.** The table above is the measure of 25 November, and run 53 had already corrected it
([`../reaudit_20261129`](../reaudit_20261129/README.md)): "not in the input" had meant one minus what 512 components
carry of one cell, and that view is itself nearly blind to a single gene. For a knockout and its own protein about
half of the change is in the RNA of the group; "lost before the state" was understated wherever a single gene
matters. So two sentences that first stood here are withdrawn: that the largest part cannot be repaired by any
training because the information is not in the RNA, and that the located fault is one account in 34. What stands:
of the three trainings none was aimed at the 151 pairs in which the fault was later measured; the repairs tried rest
on one example (IRF1), and the lightest of them, the state in blocks with nothing trained, went furthest. Moving the
graph into the model, which is what training under the TEG would do for the first place, has no bearing on the
located fault.

**The way to close the loop on the located fault** is run 53's second proposal, not started: (1) a state that keeps
the genes a question names, that is, a position guaranteed for the gene of the event and the gene of the readout, and
their outputs kept beside the mean, with no weight of the encoder changed; (2) developed on the 151 pairs already
read, with the rule and the forecast committed first; (3) the 95 closed units read once, where about 27 own
transcripts are expected to be judged. What it would show: a fault the audit points at, the state changed, and
fresh sealed questions answered better. What it would not show: a better forecast of a protein. It needs the
owner's word, for the change of rule and for opening the closed units.

**Is that repair general, and what has it to do with the multimodal task?** (asked by the owner on 30 November)

*General.* As first written it is a patch for one fault of one model. It is one case of a rule the owner's design
already has: what the TEG names, the state keeps on its own. The gene of the event, the gene of the readout and the
gene set of every type in the graph each get a guaranteed position and a block of the state; the rest is averaged
as before; a single gene is the finest type. Put that way the framework has one rule for each stage at which an
account can be open: not in the RNA, an edge of the graph; not given to the encoder, a guaranteed position; averaged
away, the state in blocks; not read, another reading method. The state was put in blocks once before, by gene sets
declared by hand and with nothing trained (run 40, one example: 0.52 to 0.73, with 0.89 in the input). The rule
does not reach an event that names no gene (a cytokine, a drug, a donor) unless a type with a gene set is proposed
for it.

*Multimodal.* The purpose is a protein forecast. Of what changes in the proteins, a knocked-out gene's own protein
is the largest kind: 29 pairs, 59% of the squared change (run 53, part A). The loop forecasts it today from records
of the same pair in the graph, so a knockout with no record has no forecast (*wrong; corrected under run 55
below: the framework forecasts it by the class of its edge*). The knocked-out gene's transcript
falls to 0.53 of its level on average, and if the protein followed in proportion about half of that kind's change
(0.47) is in the RNA (run 53, part B). Only a state that keeps the gene lets the model itself forecast that half.

*So the test has two levels.* The RNA level can be sealed on this library: about 27 own transcripts in the 95
closed units. The protein level cannot: about two such pairs are expected there. It can be asked in retrospect on
the 29 pairs already read, with the rule frozen on the RNA alone and the protein forecasts committed first; that is
not confirmatory. A confirmatory answer on proteins needs fresh data that measure them, which is what the search
below was for.

**The crux, and the order of the work** (asked by the owner on 30 November; nothing below is started).

The state is one average, made without looking at the question, while a question always names something: the gene
that was knocked out, the protein that is read. What only a few genes carry either does not get into the 2,048
positions or is averaged away. The audit is typed and the state is not, so the audit can point at a part that the
state does not have. The general repair is to let the TEG decide what the state keeps.

1. **The instrument** (run 53, first proposal; no data, no training). The account gets its inputs by name: the
   positions given to the encoder, a view that keeps the named genes, the RNA of the group. With them it tells four
   stages apart: not in the RNA, not given to the encoder, averaged away, not read. The old accounts are made again.
2. **The rule**, written and committed before any number: for each stage its repair (an edge; a guaranteed
   position; a block of the state; another reading method), and the graph as the only source of what is named.
3. **The encoder run again on the owner's machine**, inference only, with the guaranteed positions, keeping the
   outputs at the named positions.
4. **Development on the RNA alone**, on the 151 pairs already read; a broad change must not get worse. The rule is
   frozen, the protein forecasts are committed, and the 29 own-protein pairs already read are judged in retrospect.
5. **The sealed test on the RNA**: the 95 closed units, read once.

Later, and only if the rule works with nothing trained: the same rule as a training target for the weights; and
fresh data with proteins for a confirmatory answer on the multimodal task. Steps 1 and 2 need the owner's word for
a change of rule; step 3 his machine; step 5 his word to open the closed units.

**Does the rule mean writing the input in the form of the TEG?** (asked by the owner on 30 November: the model was
never trained that way.) No; and the question shows where the plan above was wrong.

The input of TEDDY-G is the order of the 2,048 genes with the highest values; it carries no values, and a gene with
no count has no token (`teddy_mm/teddy_encoder.py`, `rank_encode_official`). A gene forced into the window can only
stand last. So a named gene cannot be carried through the frozen encoder, and steps 3 and 5 above are revised:

- **The rule in its clean form.** A forecast reads two things: the state of the model, for a broad change, and the
  reading of the genes the question names, taken straight from the RNA of the group. The model is not touched and the
  encoder is not run again. Naming is a matter of capacity: one state of 512 numbers cannot hold what each of twenty
  thousand genes does. Strictly this is not a repair of TEDDY; it sets beside it what it cannot hold.
- **A sealed test on the RNA would only check the plumbing.** Told which gene to keep, the reading keeps it. The 95
  closed units are not worth opening for that.
- **The test that matters is on proteins, and its answer in retrospect exists** (run 53, part B, exploratory): a
  protein following its own transcript in proportion explains 0.47 of the change of an own protein on the five
  proteins measured well (15 pairs). What the rule adds is a forecast for a knockout with no record (*wrong; see
  run 55 below*). On this library
  that can only be asked in retrospect (29 pairs, each gene left out in turn). A confirmatory answer needs fresh
  data that measure proteins, in which knocked-out genes have their own protein in the panel.
- **Writing the input in the form of the TEG and training** is a different step. It is needed only if the model
  itself is to learn how a named thing moves the other readouts. It is still a hypothesis.

So the order of the work is: the instrument; the rule; the count on a candidate with proteins. Nothing is started.

**Public perturbation data that measure proteins.** Searched: scPerturb 1.4 (54 files), the 56 loaders of `pertpy`,
a 2026 review of CRISPR screens in immunology ([Shi 2026](https://doi.org/10.1084/jem.20241266)) (not read in
full), PubMed, bioRxiv and a web search.

| data set | RNA in the same cell | proteins | events | where it stands |
|---|---|---|---|---|
| the two screens of line 1 (the melanoma screen, the THP-1 screen) | yes | yes | knockouts | the only sets with proteins in scPerturb and in `pertpy`; their fresh questions are nearly used up |
| [Chen 2025](https://doi.org/10.1038/s41586-025-08795-5) (not read in full), Perturb-icCITE-seq | yes | more than 300 surface and intracellular epitopes, per the review | knockouts of "hundreds of genes", candidates from a genome-wide screen for regulators of FOXP3, in primary human T cells | **a candidate.** Processed data are public (Zenodo record 16020737, one object of 28 GB, CC BY 4.0). The number of genes, the cells per gene and the donors are not confirmed: the publisher's page could not be opened from here |
| [Wang 2026](https://doi.org/10.64898/2026.08.08.743670), preprint, SCITO-Perturb-seq | **no** | 201 surface proteins | activation of 18,325 genes, two guides each, in CD4 T cells of one donor; 3.13 million cells; 2,848 genes change at least one protein; 4,297 significant pairs of a gene and a protein | TEDDY cannot read it: its input is RNA. Known answers from an event to a protein, as side evidence only. GEO GSE330295 as the preprint gives it |
| Cascade, announced in November 2026 | 100 million cells | more than 1,000 secreted proteins in about 11,000 profiles, not in the same cell | cytokines, chemokines and drugs on blood cells of 12 donors | being generated; to be licensed, not public |

Two more signs that paired data are scarce: the review above lists, besides these, only methods without a data set
of size; and a 2026 model for multimodal perturbation prediction infers its proteins from RNA and checks them on the
CITE-seq of one patient ([Shi 2026, StateXDiff](https://doi.org/10.48550/arXiv.2605.16104)) (not read in full).

**Proposed, not started.** Read Chen 2025 in full; then count, on its object, how many pairs of a knockout and a
protein can be judged across its own replicates, and how many of its proteins the head of TEDDY outputs. Known
risks before any count: the cells are fixed and opened for the intracellular stain, so their RNA may differ from what
TEDDY was trained on; they are T cells in culture; and the knocked-out genes were chosen because they move FOXP3.
The 28 GB are downloaded only on the owner's word.

**What came of it** (run 55, 30 November, on the owner's word to do all three; [`../named_reading_20261130`](../named_reading_20261130/README.md)).

*A correction first.* Twice above it says that a knockout with no record has no forecast of its own protein. That
was wrong. The framework forecasts an unseen pair that has an edge by the class of that edge: the mean share of the
other own pairs, times the scale of the pair (`account.Law.new`). The comparison that matters is therefore the rule
against the class, not the rule against nothing.

1. *The instrument.* Done. The account keeps, beside its first part, what the group holds
   (`in_the_group`). For a knocked-out gene's own protein, on the 30 pairs that change: a median of 0.07 readable
   from one cell, 0.52 forecast from the group. Only this kind of the old accounts was made again.
2. *The rule.* Written into the framework and measured on the 385 units read before. As declared it failed: 285
   false alarms in the 7,097 pairs in which nothing changes, from genes with few counts. Amended once after the
   result: 5. On own pairs it forecasts 0.47 of the squared change and the class of the edge 0.42 (42 pairs, 13
   genes, each gene left out in turn); the state forecasts 0.09. The two are not told apart, and by the outcome
   written beforehand the rule stays a reading of the instrument and is not used for forecasts.
3. *The count on the candidate with proteins.* Not made: the file could not be fetched from the author's workspace.
   It waits for the owner to download it.

*What follows.* The fault located in run 53 is real, and on this library it does not cost a protein forecast: the
graph already supplies what the state drops, and the other half of an own protein's change does not show in the
transcript of its gene. Of the two kinds that hold most of the change in the proteins (own 54%, the pathway 34%, by
the measure of run 55), one is supplied by the graph and the other is carried by the state (0.80). The link that
corrects the model itself is not closed, and this library leaves it little room. What the model itself is worth
would show where the graph has no record and the change is broad: an event never seen that moves other proteins.
That needs fresh data with proteins. Nothing was trained; no closed unit and no reserve donor was opened.

*Where the root is* (asked by the owner the same night). Of the squared change of the 120 pairs that change, 58% is
forecast; of the other 42 points a better encoder could supply about 5 at most (the pathway pairs), and the closed
units hold about 2 protein pairs to test a gain on. The link has not closed because the model is not what limits a
protein forecast here, not for want of a repair or of a model trained under the TEG. The count on the candidate
loses its purpose and is proposed to be dropped. The verdict is about this library alone (single-gene knockouts, 20
surface proteins), not about TEDDY or the multimodal task; what it covers, and the one decision left to the owner,
are in the [README of run 55](../named_reading_20261130/README.md#where-the-change-that-is-not-forecast-lies).

## What was read

Read in the full text, by passages: Replogle 2022 (design, the tests, the complexes, data availability), Norman 2019
(main text), Zhu 2026 (design, replication, clusters, data availability), Oesinghaus 2025 (design, donors,
families, cascades), Hutchins 2026 (design and methods; its data-availability statement is not in the copy read),
Ahlmann-Eltze 2025 and Huang 2026 (through an account of the full text). Abstract only: Nadig 2025, Zhang 2026,
Conci 2026. GEO could not be queried from here, so the accession above is as the paper gives it. Numbers taken from
a full text delivered by a connector can lose formatting and should be checked in the paper before they are used.
For the section on proteins: Wang 2026 through an account of its full text; Chen 2025 by its abstract, the review's
account and a commentary; the review by its first half; StateXDiff by the pages on its data. A correction to Chen 2025
was published in July 2025 and was not read. The announcement of Cascade is a news item, not a paper.
