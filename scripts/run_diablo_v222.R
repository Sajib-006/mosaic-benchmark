#!/usr/bin/env Rscript
# v222 analysis 5: DIABLO (mixOmics block.splsda) for one outer fold. Called by diablo_v222.py.
# Inputs in <dir>: tr_<block>.csv, te_<block>.csv (no header; rows = patients), ytr.txt (class labels), classes.txt.
# Tuning inside the outer training rows only: ncomp 1 to 3, keepX in {10,25,50,100} (same for all blocks), design 0.1 off the diagonal,
# inner 3-fold stratified CV (seed 2026 + fold), macro-F1 of the max.dist weighted vote. Output: pred.csv (class per test patient), best.json-like line in info.txt.
.libPaths(unique(c(Sys.getenv("R_LIBS_USER"), .libPaths())))   # the Rlib copy must come first (rlang version clash on some nodes)
suppressMessages(library(mixOmics))
args <- commandArgs(trailingOnly = TRUE); dir <- args[1]; fold <- as.integer(args[2])
blocks <- c("mrna", "meth", "mirna")
rd <- function(f) as.matrix(read.csv(f, header = FALSE))
Xtr <- lapply(blocks, function(b) rd(file.path(dir, paste0("tr_", b, ".csv")))); names(Xtr) <- blocks
Xte <- lapply(blocks, function(b) rd(file.path(dir, paste0("te_", b, ".csv")))); names(Xte) <- blocks
for (b in blocks) { colnames(Xtr[[b]]) <- colnames(Xte[[b]]) <- paste0(b, "_", seq_len(ncol(Xtr[[b]]))) }
classes <- readLines(file.path(dir, "classes.txt")); ytr <- factor(readLines(file.path(dir, "ytr.txt")), levels = classes)
design <- matrix(0.1, 3, 3, dimnames = list(blocks, blocks)); diag(design) <- 0
macro_f1 <- function(truth, pred) {
  f <- sapply(levels(truth), function(k) { tp <- sum(truth == k & pred == k); fp <- sum(truth != k & pred == k); fn <- sum(truth == k & pred != k)
    if (tp == 0) 0 else 2 * tp / (2 * tp + fp + fn) }); mean(f) }
fit_pred <- function(Xa, ya, Xb, nc, k) {
  # features with zero variance in this fitting set are dropped (mixOmics stops on them); the same columns are dropped from the new data
  kc <- lapply(blocks, function(b) which(apply(Xa[[b]], 2, sd) > 0)); names(kc) <- blocks
  Xa <- lapply(blocks, function(b) Xa[[b]][, kc[[b]], drop = FALSE]); names(Xa) <- blocks
  Xb <- lapply(blocks, function(b) Xb[[b]][, kc[[b]], drop = FALSE]); names(Xb) <- blocks
  keep <- lapply(blocks, function(b) rep(min(k, ncol(Xa[[b]])), nc)); names(keep) <- blocks
  m <- block.splsda(X = Xa, Y = ya, ncomp = nc, keepX = keep, design = design)
  p <- predict(m, newdata = Xb, dist = "max.dist"); factor(as.character(p$WeightedVote$max.dist[, nc]), levels = levels(ya)) }
set.seed(2026 + fold)
fid <- integer(length(ytr)); for (k in levels(ytr)) { ix <- which(ytr == k); ix <- sample(ix); fid[ix] <- rep_len(sample(1:3), length(ix)) }
grid <- expand.grid(k = c(10, 25, 50, 100), nc = 1:3); grid <- grid[order(grid$nc, grid$k), ]; sc <- numeric(nrow(grid))
for (g in seq_len(nrow(grid))) {
  fs <- numeric(3)
  for (f in 1:3) {
    a <- which(fid != f); b <- which(fid == f)
    pr <- tryCatch(fit_pred(lapply(Xtr, function(x) x[a, , drop = FALSE]), droplevels(ytr[a]) , lapply(Xtr, function(x) x[b, , drop = FALSE]), grid$nc[g], grid$k[g]), error = function(e) NULL)
    fs[f] <- if (is.null(pr)) 0 else macro_f1(ytr[b], pr)
  }
  sc[g] <- mean(fs)
}
best <- which.max(sc)
pred <- fit_pred(Xtr, ytr, Xte, grid$nc[best], grid$k[best])
write.table(data.frame(pred = as.character(pred)), file.path(dir, "pred.csv"), row.names = FALSE, col.names = FALSE, quote = FALSE)
writeLines(sprintf("ncomp=%d keepX=%d inner_f1=%.4f", grid$nc[best], grid$k[best], sc[best]), file.path(dir, "info.txt"))
