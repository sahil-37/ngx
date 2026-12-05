#!/usr/bin/env Rscript
# One-time export of the DSSC benchmark .rds files into language-neutral files.
#
#   Rscript scripts/convert_rds.R <datasets_dir> <out_dir>
#
# Layout written under <out_dir>:
#   sc/<Group>/<Name>/counts.{i,p,x}.bin + counts.meta.tsv   (genes x cells, CSC)
#   sc/<Group>/<Name>/genes.txt, cells.txt, pheno.tsv
#   bulk/<Name>/<element path>.tsv | .txt | .{i,p,x}.bin       (recursive list export)
#
# Large numeric matrices are exported as CSC binaries (int32 i/p, float64 x) built
# column-chunk by column-chunk so dense 4 GB matrices never need a second dense copy.

suppressPackageStartupMessages(library(Matrix))

args <- commandArgs(trailingOnly = TRUE)
src <- if (length(args) >= 1) args[1] else "datasets"
out <- if (length(args) >= 2) args[2] else "data/processed/rds"
SPARSE_MIN_CELLS <- 5e6   # matrices bigger than this go to CSC binary
SKIP <- c("Sg", "Ss")      # precomputed similarity matrices; recomputed in Python

read_any <- function(f) {
  tryCatch(readRDS(f), error = function(e) {
    env <- new.env(); load(f, envir = env); mget(ls(env), envir = env)
  })
}

write_csc <- function(m, prefix, chunk = 2000L) {
  nr <- nrow(m); nc <- ncol(m)
  parts <- list()
  for (s in seq(1L, nc, by = chunk)) {
    e <- min(nc, s + chunk - 1L)
    blk <- as.matrix(m[, s:e, drop = FALSE])
    storage.mode(blk) <- "double"
    parts[[length(parts) + 1L]] <- as(blk, "CsparseMatrix")
  }
  sp <- do.call(cbind, parts)
  sp <- as(sp, "dgCMatrix")
  writeBin(as.integer(sp@i), paste0(prefix, ".i.bin"), size = 4)
  writeBin(as.integer(sp@p), paste0(prefix, ".p.bin"), size = 4)
  writeBin(as.double(sp@x), paste0(prefix, ".x.bin"), size = 8)
  write.table(data.frame(nrow = nr, ncol = nc, nnz = length(sp@x)),
              paste0(prefix, ".meta.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  rn <- rownames(m); cn <- colnames(m)
  if (!is.null(rn)) writeLines(rn, paste0(prefix, ".rows.txt"))
  if (!is.null(cn)) writeLines(cn, paste0(prefix, ".cols.txt"))
}

write_tab <- function(x, path) {
  df <- as.data.frame(x, check.names = FALSE, stringsAsFactors = FALSE)
  rn <- rownames(x)
  if (is.null(rn)) rn <- as.character(seq_len(nrow(df)))
  df <- cbind(`_row` = rn, df)
  write.table(df, path, sep = "\t", quote = FALSE, row.names = FALSE, col.names = TRUE)
}

export_element <- function(x, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  if (is.data.frame(x) || is.matrix(x) || is(x, "Matrix")) {
    numeric_mat <- is.matrix(x) && is.numeric(x) || is(x, "Matrix")
    if (numeric_mat && prod(dim(x)) > SPARSE_MIN_CELLS) {
      write_csc(x, path)
    } else {
      write_tab(x, paste0(path, ".tsv"))
    }
  } else if (is.table(x)) {
    write_tab(as.data.frame(x), paste0(path, ".tsv"))
  } else if (is.list(x)) {
    for (n in names(x)) if (!(n %in% SKIP)) export_element(x[[n]], file.path(path, n))
  } else if (is.atomic(x)) {
    writeLines(as.character(x), paste0(path, ".txt"))
  }
}

# ---- single-cell matrices (Intra-data / Inter-data) -------------------------
for (grp in c("Intra-data", "Inter-data")) {
  fs <- list.files(file.path(src, grp), pattern = "\\.rds$", full.names = TRUE)
  fs <- fs[!grepl("_phenoData\\.rds$", fs)]
  for (f in fs) {
    name <- sub("\\.rds$", "", basename(f))
    od <- file.path(out, "sc", grp, name)
    if (file.exists(file.path(od, "pheno.tsv"))) { message("skip ", od); next }
    dir.create(od, recursive = TRUE, showWarnings = FALSE)
    message("sc  ", grp, "/", name)
    m <- read_any(f)
    write_csc(m, file.path(od, "counts"))
    rm(m); invisible(gc())
    ph <- read_any(sub("\\.rds$", "_phenoData.rds", f))
    write.table(ph, file.path(od, "pheno.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  }
}

# ---- bulk mixtures / WholeBlood (trueData) ----------------------------------
for (f in list.files(file.path(src, "trueData"), pattern = "\\.rds$", full.names = TRUE)) {
  name <- sub("\\.rds$", "", basename(f))
  od <- file.path(out, "bulk", name)
  if (file.exists(file.path(od, ".done"))) { message("skip ", od); next }
  message("bulk ", name)
  x <- read_any(f)
  for (n in names(x)) if (!(n %in% SKIP)) export_element(x[[n]], file.path(od, n))
  rm(x); invisible(gc())
  file.create(file.path(od, ".done"))
}
message("done")
