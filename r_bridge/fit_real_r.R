# Fit R references (cellWise::MacroPCA and authors' cellPCA) on real datasets.
# Saves p x q loadings, n x p binary cell-outlier flags, timing, and status.
#
# Usage:
#   Rscript fit_real_r.R <dataset_csv> <has_header_rownames: 0|1> <q> <method: macropca|cellpca> <out_prefix> [cellPCA_code.R]

.libPaths(c(Sys.getenv("RLIB"), .libPaths()))
suppressPackageStartupMessages(library(cellWise))

args <- commandArgs(trailingOnly = TRUE)
data_csv <- args[1]
has_hdr <- as.integer(args[2]) == 1L
q <- as.integer(args[3])
method <- args[4]
out_prefix <- args[5]

if (method == "cellpca") {
  suppressPackageStartupMessages({ library(rrcov); library(RobStatTM) })
  source(args[6])
}

if (has_hdr) {
  df <- read.csv(data_csv, row.names = 1, check.names = FALSE)
  X <- as.matrix(df)
} else {
  X <- as.matrix(read.csv(data_csv, header = FALSE))
}
n <- nrow(X); p <- ncol(X)
cat(sprintf("[%s] loaded %s (%d x %d, NAs=%d), q=%d\n", method, basename(data_csv), n, p, sum(is.na(X)), q))

t0 <- Sys.time()
res_ok <- tryCatch({
  if (method == "macropca") {
    # Datasets passed here are already appropriately scaled (TopGear pre-scaled via estLocScale;
    # Glass & Golub in common physical/expression units), so scale = FALSE matches the exact X seen by Python.
    fast_ddc <- (p > 250)
    fit <- MacroPCA(X, k = q, MacroPCApars = list(
      scale = FALSE,
      DDCpars = list(fastDDC = fast_ddc, silent = TRUE),
      silent = TRUE
    ))
    V <- fit$loadings[, 1:q, drop = FALSE]
    # Map loadings/flags back to full n x p matrix if MacroPCA dropped rows or columns internally
    if (!is.null(fit$remX) && (nrow(fit$remX) < n || ncol(fit$remX) < p)) {
      chk <- checkDataSet(X, silent = TRUE)
      full_V <- matrix(0, nrow = p, ncol = q)
      full_V[chk$colInAnalysis, ] <- V
      flags <- matrix(0L, nrow = n, ncol = p)
      if (length(fit$indcells) > 0) {
        sub_flags <- matrix(0L, nrow = nrow(fit$remX), ncol = ncol(fit$remX))
        sub_flags[fit$indcells] <- 1L
        flags[chk$rowInAnalysis, chk$colInAnalysis] <- sub_flags
      }
      V <- full_V
    } else {
      flags <- matrix(0L, nrow = n, ncol = p)
      if (length(fit$indcells) > 0) flags[fit$indcells] <- 1L
    }
    list(V = V, flags = flags, n_dropped = p - ncol(fit$remX))
  } else {
    fit <- cellPCA(X, q = q, trace = FALSE)
    V <- fit$V[, 1:q, drop = FALSE]
    flags <- matrix(0L, nrow = n, ncol = p)
    # cellPCA stores cellwise weights in fit$weights_c (values < 0.5 indicate cellwise outliers)
    if (!is.null(fit$weights_c)) {
      wc <- fit$weights_c
      if (nrow(wc) == n && ncol(wc) == p) {
        flags[which(!is.na(X) & wc < 0.5)] <- 1L
      }
    }
    list(V = V, flags = flags, n_dropped = 0L)
  }
}, error = function(e) {
  writeLines(conditionMessage(e), paste0(out_prefix, ".err"))
  NULL
})
elapsed <- as.numeric(Sys.time() - t0, units = "secs")

if (!is.null(res_ok)) {
  write.table(res_ok$V, paste0(out_prefix, "_loadings.csv"), sep = ",", row.names = FALSE, col.names = FALSE)
  write.table(res_ok$flags, paste0(out_prefix, "_flags.csv"), sep = ",", row.names = FALSE, col.names = FALSE)
  writeLines(c(
    paste0("seconds=", format(elapsed, digits = 6)),
    paste0("n_flagged=", sum(res_ok$flags)),
    paste0("n_dropped=", res_ok$n_dropped)
  ), paste0(out_prefix, "_meta.txt"))
  cat(sprintf("[%s] OK in %.2fs, flagged=%d, dropped=%d\n", method, elapsed, sum(res_ok$flags), res_ok$n_dropped))
} else {
  writeLines(paste0("seconds=", format(elapsed, digits = 6)), paste0(out_prefix, "_meta.txt"))
  cat(sprintf("[%s] ERROR in %.2fs\n", method, elapsed))
}
