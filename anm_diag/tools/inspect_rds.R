#!/usr/bin/env Rscript
# What an .rds file of single cells holds, without printing or writing any value of a count matrix.
# Chapter 2, step 0 (chapters/2_correcting_the_model.md).
#
#   Rscript inspect_rds.R FILE.rds OUT_DIR
#
# Prints the class, the assays (or experiments) with their sizes, layers and first feature names, the reductions,
# and every column of the table of cells with its kind and its commonest values. Writes to OUT_DIR:
#   cells.csv.gz          the table of cells (metadata only)
#   features_<assay>.txt  the feature names of each assay
#   inspect.txt           what is printed here
# Reads the whole object into memory first, as readRDS does; that may need more memory than the file is large.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) stop("usage: Rscript inspect_rds.R FILE.rds OUT_DIR")
path <- args[1]
out <- args[2]
dir.create(out, showWarnings = FALSE, recursive = TRUE)
sink(file.path(out, "inspect.txt"), split = TRUE)

try_part <- function(label, expr) tryCatch(expr, error = function(e) cat("  (", label, " could not be read: ", conditionMessage(e), ")\n", sep = ""))

cat("file:", basename(path), "| size:", round(file.size(path) / 1e9, 2), "GB\n")
t0 <- Sys.time()
x <- readRDS(path)
cat("read in", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min | class:", paste(class(x), collapse = ", "), "\n\n")

cells_table <- function(md) {
  cat("cells:", nrow(md), "| columns of the table of cells:", ncol(md), "\n")
  for (nm in colnames(md)) {
    v <- md[[nm]]
    if (is.numeric(v)) {
      cat(sprintf("  %-32s numeric, %s to %s\n", nm, signif(min(v, na.rm = TRUE), 4), signif(max(v, na.rm = TRUE), 4)))
    } else {
      tb <- sort(table(as.character(v), useNA = "ifany"), decreasing = TRUE)
      k <- seq_len(min(10, length(tb)))
      cat(sprintf("  %-32s %d values: %s%s\n", nm, length(tb), paste(sprintf("%s (%d)", names(tb)[k], as.integer(tb[k])), collapse = ", "), if (length(tb) > 10) ", ..." else ""))
    }
  }
  utils::write.csv(md, gzfile(file.path(out, "cells.csv.gz")), row.names = TRUE)
  cat("written: cells.csv.gz\n")
}

features <- function(name, f) {
  writeLines(as.character(f), file.path(out, paste0("features_", gsub("[^A-Za-z0-9_.-]", "_", name), ".txt")))
  cat("  features:", length(f), "| first:", paste(head(f, 8), collapse = ", "), "\n")
}

if (inherits(x, "Seurat")) {
  suppressPackageStartupMessages(library(SeuratObject))
  for (a in names(x@assays)) {
    A <- x@assays[[a]]
    cat("assay", a, "|", class(A)[1], "|", nrow(A), "features x", ncol(A), "cells\n")
    try_part("layers", cat("  layers:", paste(SeuratObject::Layers(A), collapse = ", "), "\n"))
    try_part("features", features(a, rownames(A)))
  }
  try_part("reductions", cat("reductions:", paste(names(x@reductions), collapse = ", "), "\n\n"))
  try_part("table of cells", cells_table(x@meta.data))
} else if (inherits(x, "SingleCellExperiment")) {
  suppressPackageStartupMessages(library(SingleCellExperiment))
  cat("main experiment |", nrow(x), "features x", ncol(x), "cells | assays:", paste(SummarizedExperiment::assayNames(x), collapse = ", "), "\n")
  try_part("features", features("main", rownames(x)))
  for (e in SingleCellExperiment::altExpNames(x)) {
    E <- SingleCellExperiment::altExp(x, e)
    cat("experiment", e, "|", nrow(E), "features x", ncol(E), "cells | assays:", paste(SummarizedExperiment::assayNames(E), collapse = ", "), "\n")
    try_part("features", features(e, rownames(E)))
  }
  try_part("reductions", cat("reductions:", paste(SingleCellExperiment::reducedDimNames(x), collapse = ", "), "\n\n"))
  try_part("table of cells", cells_table(as.data.frame(SummarizedExperiment::colData(x))))
} else {
  cat("not a Seurat or SingleCellExperiment object; its structure, two levels deep:\n")
  utils::str(x, max.level = 2, list.len = 40, vec.len = 3)
}
sink()
