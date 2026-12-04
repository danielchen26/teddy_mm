# Chapter 1: TEDDY on two knockout screens with proteins — what was shown, and what was not

Closed on 4 December 2026, on the owner's word. 56 runs, 4 of them confirmatory (designed and sealed first, read
once). Every number below is taken from the run that made it, which is named beside it; nothing here is computed
anew. "Exploratory" means the cells had been read before, or the method was fixed after earlier results were seen.

**The scope.** One model: TEDDY-G 70M with the teddy_mm protein head. Two libraries: Perturb-CITE-seq on melanoma cells
(Frangieh 2021; 20 surface proteins; with IFN-γ, with no signal, in co-culture) and ECCITE-seq on THP-1 cells
(Papalexi 2021). One kind of event: a single gene knocked out. Linear readouts throughout. A second line, on donors,
is summed up at the end.

## The verdict

**The loop closes on the model with the graph. The loop that would correct the model itself is not closed, and these
data cannot close it.** That is not for want of a method. In these libraries the model is not what limits a protein
forecast, and the questions no run has read are used up. The audit located a fault of the encoder and measured that,
here, it costs no protein forecast: on these data its verdict on the encoder is that nothing is worth repairing.

## What was shown

1. **The instrument names the stage where a change is lost.** For PD-L1 under knockouts of the IFN-γ pathway, the
   change is readable from the RNA, from the tokens and from the state, and lost in the head: *u* = +0.04 at the
   state and +0.46 at the head's output in melanoma (sealed, run once: [`frangieh2021_headfix`](../runs/frangieh2021_headfix/),
   [`papalexi2021_headfix`](../runs/papalexi2021_headfix/)). The fix to the head's input came after the first sealed
   run had been seen, so a strict reader takes the head-stage conclusion as exploratory. A confirmation on co-culture
   cells never read, also sealed, rejected the head's output again (*u* = 0.70) and refuted the forecasts sealed with it:
   there the state lost a small part too.
2. **The loop closes on the model with the graph** (confirmatory: [run 49](../runs/final_audit_20261127/)). The audit
   finds what the model does not read, the graph supplies it by rule, and 133 units never read are forecast once:
   2,443 of 2,564 pairs fall inside their 95% intervals (95.3%; at least 90% was asked), and where the graph has
   something to say (160 pairs) the error falls from 0.336 to 0.140.
3. **The head: located and repaired, not shown corrected.** Repairing the located step removes 84% and 91% of what
   the head loses, on knockouts the repair never saw (exploratory, 12 November). No repaired head is shown free of the
   loss. The one sealed attempt to correct the head did not answer its question: of 279 pairs, one changed
   ([run 52](../runs/head_correction_20261128/)).
4. **The encoder: located.** The state carries a median of 0.01 of a knocked-out gene's own transcript (151 pairs,
   [run 53](../runs/reaudit_20261129/)). A readout never shown the knockout reads 0.41 from the state of a change of
   10 to 99 genes, where 512 components of the control cells read 0.59 (difference +0.23 [0.08, 0.28], 15 units); of
   a change of 100 genes or more, 0.85 against 0.86 ([run 56](../runs/rna_breadth_20261130/)). Exploratory.
5. **That fault costs no protein forecast here** (exploratory: [run 54](../runs/count_20261129/),
   [run 55](../runs/named_reading_20261130/)). Of the squared change of the 120 protein pairs that change, 58% is
   forecast. Of the other 42 points, 26 belong to a knocked-out gene's own protein beyond its transcript, 10 to other
   knockouts (mostly genes of protein processing; not measured), 5 to the pathway knockouts, which is the most a better
   encoder could take, and 1 to pairs beside them. The 95 closed units are expected to hold about 2 protein pairs.

## Where the limits lie

| limit | whose | |
|---|---|---|
| nothing worth repairing on proteins: a better encoder has about 5 points to take | the data | most proteins that change are a knocked-out gene's own (the event tells it) or change after the RNA |
| no questions left: about 2 protein pairs in the closed units | the data | |
| the state does not keep a single gene | the model | its input is the order of 2,048 genes with no values, and the state is their mean |
| no model was ever changed and shown better on a sealed test | the framework | these data could not show it, but the gap is the framework's |
| readouts are linear | the framework | what a readout that is not linear takes from the state was not asked |

## Faults of the framework found and repaired in this chapter

- A sealed run spent 93 units on a question they could not answer, because the count was not made before the lot
  (run 52). Since then the questions are counted first ([run 54](../runs/count_20261129/)).
- The account's first part, "not in the input", measured one cell and was read for more; the census of 25 November
  was in that measure. Corrected by run 53; what the group holds stands beside it since run 55 (`in_the_group`).
- A state was judged against nothing of its own size. Since run 56 it is read against 512 components of the control
  cells.
- A statement of the plan, "a knockout with no record has no forecast", was wrong: the framework forecasts it by the
  class of its edge (corrected in run 55).

## What this chapter does not show

- That the framework can drive a change of a model that a sealed test confirms. It was never shown on any data.
- Anything of another model, of events other than knockouts, of readouts that are not linear, or of a library where
  the changes of the proteins are in the RNA.

## The line on donors

The owner's aim of 16 November is a head that works on donors and diseases it has not seen. On 12 groups the head was
not trained on it delivers 80% to 95% of what a readout of the donor's own cells delivers, and nothing is lost before
the head against 512 RNA components: the state reads more in 20 of 20 groups
([`generalization_20261112`](../runs/generalization_20261112/), exploratory). What is missing there is coverage of
the study. A head trained with that coverage was tested once on 40 donors of a COVID-19 study, 20 of them patients:
the gain of development did not carry, −0.013 [−0.022, −0.004]
([`round1_coverage_20261116`](../runs/round1_coverage_20261116/), sealed, read once). On donors the encoder is not
where the limit lies.

## What is left untouched

The 95 closed units of the melanoma library and the 73 reserve donors of the COVID-19 study. Each can serve one
sealed test.

## What comes next

[Chapter 2](2_correcting_the_model.md): a place where the model's fault costs a forecast and questions are left, and
there an audit, a corrected model and a sealed test.
