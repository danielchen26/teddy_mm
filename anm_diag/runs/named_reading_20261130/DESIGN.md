# The reading of what a pair names — design, written before any number of this run

30 November 2026. Run 55. Asked by the owner: do all three things proposed after run 54 and its notes
([`../count_20261129/NEXT.md`](../count_20261129/NEXT.md)): repair the instrument, write the rule into the
framework, and count a candidate data set with proteins. No training. No unit that has not been read is read: the 95
closed units and the 73 reserve donors stay closed. Everything here is exploratory: every cell was read before.

## What was found before, and one correction

The state of TEDDY keeps a broad change and drops a single gene (run 53). A state of 512 numbers, made without
looking at the question, cannot hold what each of some twenty thousand genes does; and the input of the encoder is
the order of the 2,048 genes with the highest values, with no values, so a gene that a question names cannot be
carried through the frozen encoder either. What a question names has to be read beside the state.

*Correction of what the author told the owner on 30 November:* "a knockout with no record has no forecast of its own
protein" is wrong. The framework forecasts it today by the class of its edge: the mean share of the recorded own
pairs, times the pair's scale (`account.Law.new`, `events.own_edges`, `events.by_scale`). What the framework does
not use is anything the event's own cells say about that pair before the protein is looked at.

## The rule

**A readout follows what it is made from, above its background.** For a pair of an event and a readout in one
condition:

- *What the pair names:* the genes of the readout's own measurement (the panel's declaration), and a declared
  partner of the readout if the event's site is that partner.
- *Its reading in the group:* the mean counts per 10,000 of those genes among the event's cells over the same among
  the control cells of the condition, a ratio ρ, with the error of its logarithm from the two means. For the
  readout's own genes the counts are summed over them; a partner is read on its own.
- *When it is used:* only where the logarithm of the ratio stands out by four errors. Where the partner's ratio is
  used and is the smaller one, it is taken. Where nothing stands out, ρ = 1 and the reading forecasts no change.
- *The law, with no constant fitted:* let c be how far the readout stands above the background among control cells
  (the log count of its antibody minus the mean log count of the isotype antibodies). The amount above background is
  taken to follow the ratio: the forecast of the change of that quantity is log(1 + ρ·(e^c − 1)) − c, and zero where
  c is not above zero. At ρ = 0 it is −c, the fall to the background; far above the background it is log ρ.

It is general in this sense: it names no gene, no protein and no model, needs no record of the event, and applies to
every pair whose readout declares what it is made from. It does not reach a readout that declares nothing, nor a
change that happens after the transcript.

## The instrument

The account's first part, "not in the input", has meant one minus what a view of 512 components carries of one cell
(run 53). The module gets the reading of the group beside it: `chain` and `plan` take what the named reading
forecasts of the pair's change, and a part that is not readable from one cell is routed to the named reading where
the group holds it, before a record or an edge is asked for. Nothing that the module returned before changes when no
named reading is given.

## What is measured

On the melanoma units read so far whose RNA is at hand, in the three conditions, every unit of at least 50 cells and
every one of the 20 readouts. The measured change y is that of the readout against the isotypes, with its error.

1. **The named reading alone.** By the kinds of run 53 (own, pathway, beside one of those, other), among the pairs
   that change by four errors: the share of the squared change it forecasts, 1 − Σ(y − f)² / Σy².
2. **Where nothing changes.** Over all pairs: how often the reading is used, and among the pairs whose measured
   change is under two errors, how often it forecasts a change larger than four errors of the measurement.
3. **Against the class, for own pairs.** Every declared own pair with RNA at hand, whether its protein changed or
   not. The class forecasts the mean share (y / c) of the own pairs of the other genes, times c; every gene is left
   out in turn. Compared pair by pair by squared error, with an interval from resampling genes.
4. **Beside the state.** What a readout fitted on the control cells of one half reads at the state on the other
   half (the loop's own reading with no record), for the same pairs; and the simplest combination, the named
   reading where it is used and the state's reading elsewhere. Shares as in 1.

## What the author expects

Run 53 already gave, for the proportional form with no background: 0.47 of the change of own pairs on the five
proteins measured well, 0.67 over 25 pairs, 0.90 on 17 pathway pairs of PD-L1 and MHC-I, 0.22 on other pairs. Those
are known. Not known: the law with the background, the pairs that were not selected by their change, the false
alarms, and the two comparisons.

- own, share of the squared change: between 0.4 and 0.7 (probability 0.6);
- pathway: at least 0.5 (0.6); other: under 0.2 (0.8);
- where nothing changes, a forecast beyond four errors in under 3% of pairs (0.6);
- the named reading has the smaller squared error than the class over own pairs, interval above zero (0.5);
- the combination forecasts more of the squared change of all changed pairs than the state alone (0.75).

## What each outcome would mean

If the named reading forecasts about half of the own pairs and does not raise false alarms, the rule goes into the
framework as the forecast of a pair with no record, and the next question is a confirmatory one on data never read,
which this library cannot give (run 54): it needs fresh data that measure proteins. If it does no better than the
class, the rule stays a reading of the instrument and is not used for forecasts. Either way nothing here is a test
of the model, and no claim about the model follows.

## The third thing: a candidate with proteins

The processed object of Chen 2025 (Zenodo record 16020737, 28 GB) cannot be fetched from the author's workspace:
the host is not on its allow list, on the cloud side and on the owner's machine alike. The count on it (how many
knocked-out genes have their own protein in the antibody panel) waits for the file. What can be read without it is
reported in the README.
