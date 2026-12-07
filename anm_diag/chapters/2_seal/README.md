# Chapter 2, steps 0 and 1: the file opened, the lot sealed

Done on 7 December 2026, on the owner's machine, under the plan of
[`2_correcting_the_model.md`](../2_correcting_the_model.md). **No value of any count matrix has been read**, of the RNA
or of the proteins. The closed units are not read until step 4, and step 4 needs the owner's word.

## Step 0: what the file holds

The file of Zenodo record 16020737 (CC BY 4.0): 27,958,353,838 bytes, sha256
`7f3c9e787c5c2f4658cd9ec02fd3dab28dc5af99127ba9f61027b9c53e943a21`. Opened with
[`tools/inspect_rds.R`](../../tools/inspect_rds.R) (sha256 `15a63f6d…1dac`; R 4.6 with SeuratObject 5.4.0), which read
the object in 1.4 minutes and wrote its table of cells and the names of its features.

| | |
|---|---|
| object | Seurat, 114,398 cells |
| RNA | 29,297 genes; layers `counts`, `data`, `scale.data` |
| proteins | 277 surface epitopes (`ADT`), 46 intracellular (`intra`, FOXP3, CTLA4, IRF4, Ki67 and isotype controls among them) |
| guides | 907 (`CROP`): three for each of 294 knockouts, five for one, 20 non-targeting |
| knockouts | 295, each in both donors; 156 to 783 cells, median 385 |
| controls | 2,938 cells with one of 20 non-targeting guides |
| donors, lanes | 2 (53,897 and 60,501 cells), 15 |
| reductions | `pca`, `umap` |

What the object holds matches the screen of the paper. The table of cells carries, for every cell, the totals the
authors computed (molecules and genes per cell, share of mitochondrial reads); only their ranges over all cells were
looked at.

## Step 1: the lot

The unit is the knockout with all its cells; for the controls it is the guide. From the table of cells alone,
[`seal.py`](seal.py) sorts the 295 knockouts by name and draws a third (98) with `random.Random(20261204)`, then sorts
the 20 non-targeting guides and draws a third (7) with the same generator.

| | knockouts | control guides | cells |
|---|---|---|---|
| development | 197 | 13 (1,931 cells) | 75,785 |
| closed | 98 | 7 (1,007 cells) | 38,613 |

The lot is in [`seal.json`](seal.json) (sha256 `cb8443d8…c873`), with the sha256 of the file and of the table of cells
(`8ef9c25d…5b90`); every unit, its cells by donor and its part are in [`units.tsv`](units.tsv). Drawn with Python
3.10.12 on the owner's machine and drawn again, from `units.tsv` alone, with Python 3.13.18: the same lot.

## Next: step 2

The count on the 197 development knockouts, with the 13 development guides as controls, by the gate fixed in the plan.
Its design is committed before any count is read. It needs TEDDY's states for the development cells, computed on the
owner's machine.
