# Run 57: the count on Chen 2025's development knockouts, and the gate

7 December 2026. Chapter 2, step 2 ([plan](../../chapters/2_correcting_the_model.md)). Designed and committed before
any value of a count matrix was read ([`DESIGN.md`](DESIGN.md), commits `7076c34`, `b3934c5`; scripts `22d28a9`).
**Nothing was trained. No cell of a closed unit was exported or read.** Exploratory in the sense of chapter 1: it
describes the development knockouts and decides whether the place can test a model.

## The verdict

**The gate fails, on G2, by 0.003.** Over the 881 protein pairs that change, the whole RNA reads 0.097 more of the
squared change than TEDDY's state does; the line, fixed before, was 0.10. The interval, [0.066, 0.129], holds the
line, so these data cannot say whether the true gap is above or below it; by the rule they do not pass. As the plan
says, **chapter 2 stops on this file.** G1 and G3 hold with room.

| | the condition | found | |
|---|---|---|---|
| G1 | the closed third expected to hold ≥ 20 knockouts with a protein pair that changes, ≥ 60 pairs | 55.8 [49.3, 62.3] knockouts; 433 [333, 548] pairs | holds |
| G2 | the RNA itself reads ≥ 0.10 more of the squared change than the state, interval above zero | +0.097 [0.066, 0.129] | **fails** |
| G3 | ≥ half of the squared change in pairs that are not own | 0.992 [0.985, 0.997] | holds |

## What was read

| over the 881 pairs | read | carried |
|---|---|---|
| the state | 0.281 | 0.525 |
| the first yardstick (512 components of the control cells) | 0.284 | 0.518 |
| the second yardstick (512 components that saw the other knockouts) | 0.313 | 0.708 |
| the RNA itself (14,859 genes) | 0.377 | not made |

1. **Here the state keeps as much as a summary of its size.** It reads 0.281, the 512 components of the control
   cells 0.284. In chapter 1 the state was behind such components in keeping a change of the RNA itself of 10 to 99
   genes (0.41 against 0.59, run 56); in reading these proteins it is not.
2. **What the state leaves, a summary of 512 numbers mostly leaves too.** Components that saw the other knockouts, as
   much as a model trained on them would see, read 0.03 more; the whole RNA, 0.10 more.
3. **Most of the change is read by no linear readout of the RNA.** Even the whole RNA reads 0.38 of it: 0.62 of the
   squared change of these protein pairs is not where a readout fitted on control cells finds it. The proteins move
   after the RNA, or otherwise than the control cells' covariation of RNA and protein says.
4. **Own proteins are a small part.** 10 own pairs in 9 knockouts hold 0.8% of the squared change.

## The count

- 75,785 cells: 197 knockouts, 1,931 control cells. 313 epitopes read. Genes judged (≥ 0.5 per 10,000 among the
  control cells): 3,436; genes of the view (detected in ≥ 1% of the control cells): 14,859. The cells were fixed, which
  costs RNA.
- **Protein pairs that change**: 881, in 122 of 197 knockouts. The null, 20 mock units of control guides, gives 0.05
  pairs per unit (one pair in one unit) and at most 2 genes moved.
- **Genes moved** (beyond the knocked-out gene's own transcript): 0 for 47 knockouts, 1 or 2 for 38, 3 to 9 for 34,
  10 to 99 for 69, 100 or more for 9. A knockout is *broad* if it moves more than the largest mock unit, 2 genes: 112
  are. With so quiet a null nearly every knockout that does anything is broad, so the split by kind says little
  beyond own (broad 830 pairs, read 0.285 by the state and 0.384 by the RNA; other 41 pairs, 0.190 and 0.232).
- The knockouts with the most protein change: ZBTB7B (ThPOK; 375 genes, 64 pairs, about 11% of the squared change; the
  state reads 0.15, the control components 0.28, the RNA 0.33), DAD1, LCP2, CD3D, MED19, MEAF6, DUSP4, MAPK1. Every
  knockout is in [`results/per_knockout.json`](results/per_knockout.json).
- **The knocked-out gene's own transcript** falls by four errors in 26 of the 90 knockouts whose gene is judged.

## Checks

- **States**: the same code made again the states of 96 cells of chapter 1; the largest difference was 0.0. 17,388 of
  29,297 genes map to TEDDY's vocabulary, 96.2% of the counts.
- **Arithmetic**: `shares` against `account.reading` on 60 pairs, for each summary of 512 numbers, within 1.4 × 10⁻¹⁴;
  the dual ridge against `ridges`, 4.5 × 10⁻¹⁵. The weight of the RNA's readouts reached the top of the extended grid
  for 2% of them.
- **The seal**: the export held the 75,785 development cells and no other (`results/export.txt`).

## What it means

The question of chapter 2 needed a place where the model is the limit of a protein forecast. On these T cells the
state reads as much as a summary of its size, and the room left by any summary of the RNA is about a tenth of the
change, of which a summary that saw the other knockouts takes a third. A corrected model would have at most that
tenth to take, and the rule set before the count said it is not enough. **This is the second library where the
encoder is not what limits a protein forecast.** What limits it here is that most of the change of the proteins is
not in the RNA as a readout fitted on control cells finds it.

The closed third, 98 knockouts and 7 control guides, stays closed and unread. The plan leaves the next place to the
owner: a model with a fault planted by hand (kept in reserve), or a place of another kind.

## Where the change is lost (exploratory, read after the gate)

Asked on 7 December, after the gate: where the root lies. The verdict does not change. `carried` lets the readout
learn from the knockout's own cells (of the other half); `read` shows it control cells only.

| over the 881 pairs | carried | read |
|---|---|---|
| the state | 0.525 | 0.281 |
| the first yardstick (components of the control cells) | 0.518 | 0.284 |
| the second yardstick (components that saw the other knockouts) | 0.708 | 0.313 |

For none of the 122 knockouts, in any summary, does `carried` rest on the identity convention (overlap < 0.10): it
is measured, not assumed ([`scripts/probe57.py`](scripts/probe57.py), [`results/probe57.json`](results/probe57.json)).

1. **The largest loss is the readout's.** Of what a summary carries of the change, a readout that has seen only
   control cells reads about half: the relation of RNA to protein learned on unperturbed cells does not hold in
   knocked-out ones.
2. **The encoder loses a part the gate could not see.** The state carries as much as components of the control cells,
   and 0.18 less than components that saw the other knockouts. Part of that may be the number of cells they were
   fitted on (about 68,000 against 1,931), which these data cannot separate from having seen perturbations.
3. **G2 was set on `read`**, where the readout holds every summary between 0.28 and 0.38 and the differences between
   them are hidden.
4. **Two thirds of the knockouts do not lower their own transcript** (26 of 90 do): which gene was knocked out is
   mostly not in the RNA at all, only in the event.

## Files

`DESIGN.md`; `scripts/export_dev.R`, `scripts/states57.py`, `scripts/count57.py`; `results/count57.json` (the
summary, the null, the kinds, the gate, the checks), `results/per_knockout.json`, `results/states_manifest.json`,
`results/export.txt`; exploratory, after the gate: `scripts/probe57.py`, `results/probe57.json`.
