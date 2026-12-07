#!/usr/bin/env Rscript
# Run 57: the development cells of Chen 2025 and nothing else, written for the count. On the owner's machine.
#
#   Rscript export_dev.R FILE.rds UNITS.tsv OUT_DIR
#
# UNITS.tsv is chapters/2_seal/units.tsv. A cell is taken if its knockout is a development unit, or if it carries a
# non-targeting guide that is a development unit. Only the columns of those cells are taken out of the object; nothing
# of a closed cell is written, printed or summed. Writes to OUT_DIR:
#   cells.tsv                   cell, unit (the knockout, or "control"), guide, donor, lane
#   rna_i.bin rna_p.bin rna_x.bin   RNA counts, genes x cells, compressed by column (int32: row index, column start, count)
#   rna_genes.txt
#   adt.bin intra.bin           epitope counts (int32), cell by cell (each cell's epitopes together)
#   adt_features.txt intra_features.txt
#   export.txt                  what was written, with the checks

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) stop("usage: Rscript export_dev.R FILE.rds UNITS.tsv OUT_DIR")
path <- args[1]; units_path <- args[2]; out <- args[3]
dir.create(out, showWarnings = FALSE, recursive = TRUE)
sink(file.path(out, "export.txt"), split = TRUE)
suppressPackageStartupMessages(library(SeuratObject))

u <- utils::read.delim(units_path, colClasses = "character")
dev_ko <- u$unit[u$kind == "knockout" & u$part == "development"]
dev_ctl <- u$unit[u$kind == "control guide" & u$part == "development"]
closed_ko <- u$unit[u$kind == "knockout" & u$part == "closed"]
closed_ctl <- u$unit[u$kind == "control guide" & u$part == "closed"]
stopifnot(length(dev_ko) == 197, length(dev_ctl) == 13, length(closed_ko) == 98, length(closed_ctl) == 7)
want <- sum(as.integer(u$cells[u$part == "development"]))

t0 <- Sys.time()
x <- readRDS(path)
md <- x@meta.data
keep <- (md$PerturbedGene %in% dev_ko) | (md$PerturbedGene == "NTC" & md$gRNA %in% dev_ctl)
stopifnot(sum(keep) == want, !any(md$PerturbedGene[keep] %in% closed_ko), !any(md$gRNA[keep] %in% closed_ctl))
cells <- rownames(md)[keep]
cat("development cells:", length(cells), "of", nrow(md), "| expected", want, "\n")

tab <- data.frame(cell = cells, unit = ifelse(md$PerturbedGene[keep] == "NTC", "control", md$PerturbedGene[keep]),
                  guide = md$gRNA[keep], donor = md$Donor[keep], lane = md$orig.ident[keep])
utils::write.table(tab, file.path(out, "cells.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("units:", length(unique(tab$unit[tab$unit != "control"])), "knockouts;", sum(tab$unit == "control"), "control cells\n")

m <- SeuratObject::LayerData(x, assay = "RNA", layer = "counts")[, cells]
if (!methods::is(m, "dgCMatrix")) m <- methods::as(m, "CsparseMatrix")
stopifnot(identical(colnames(m), cells), all(m@x == round(m@x)), length(m@x) < 2^31)
writeBin(as.integer(m@i), file.path(out, "rna_i.bin"), size = 4)
writeBin(as.integer(m@p), file.path(out, "rna_p.bin"), size = 4)
writeBin(as.integer(m@x), file.path(out, "rna_x.bin"), size = 4)
writeLines(rownames(m), file.path(out, "rna_genes.txt"))
cat("RNA:", nrow(m), "genes x", ncol(m), "cells,", length(m@x), "entries\n")
rm(m)

for (a in c("ADT", "intra")) {
  e <- as.matrix(SeuratObject::LayerData(x, assay = a, layer = "counts")[, cells])
  stopifnot(identical(colnames(e), cells), all(e == round(e)))
  name <- tolower(a)
  writeBin(as.integer(e), file.path(out, paste0(name, ".bin")), size = 4)
  writeLines(rownames(e), file.path(out, paste0(name, "_features.txt")))
  cat(a, ":", nrow(e), "epitopes x", ncol(e), "cells\n")
}
cat("done in", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min\n")
sink()
