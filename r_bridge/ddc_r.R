# Diagnostic R helper for Step 1:
# Mode 1: ddc    -> runs cellWise::DDC(X, DDCpars=list(silent=TRUE)), saves Ximp, flags (0/1), scaleX, deshrinkage
# Mode 2: macropca_scale -> runs cellWise::MacroPCA(X, k=2, scale=TRUE/FALSE), saves loadings, flags (0/1), time
#
# Usage:
#   Rscript ddc_r.R ddc <file_list.txt> <out_dir>
#   Rscript ddc_r.R macropca_scale <file_list.txt> <out_dir> <TRUE|FALSE>

.libPaths(c(Sys.getenv("RLIB"), .libPaths()))
suppressPackageStartupMessages(library(cellWise))

args <- commandArgs(trailingOnly = TRUE)
mode <- args[1]
files <- readLines(args[2])
out_dir <- args[3]

if (mode == "ddc") {
  for (f in files) {
    base <- sub("\\.csv$", "", basename(f))
    X <- as.matrix(read.csv(f, header = FALSE))
    t0 <- Sys.time()
    res <- DDC(X, DDCpars = list(silent = TRUE))
    elapsed <- as.numeric(Sys.time() - t0, units = "secs")
    flags <- matrix(0L, nrow = nrow(X), ncol = ncol(X))
    if (length(res$indcells) > 0) flags[res$indcells] <- 1L
    write.table(res$Ximp, file.path(out_dir, paste0(base, "_ddc_ximp.csv")), sep = ",", row.names = FALSE, col.names = FALSE)
    write.table(flags, file.path(out_dir, paste0(base, "_ddc_flags.csv")), sep = ",", row.names = FALSE, col.names = FALSE)
    writeLines(format(res$scaleX, digits = 12), file.path(out_dir, paste0(base, "_ddc_scale.txt")))
    writeLines(format(res$deshrinkage, digits = 12), file.path(out_dir, paste0(base, "_ddc_deshrink.txt")))
    writeLines(format(elapsed), file.path(out_dir, paste0(base, "_ddc.time")))
  }
} else if (mode == "macropca_scale") {
  do_scale <- as.logical(args[4])
  tag <- ifelse(do_scale, "scaleT", "scaleF")
  for (f in files) {
    base <- sub("\\.csv$", "", basename(f))
    X <- as.matrix(read.csv(f, header = FALSE))
    t0 <- Sys.time()
    res <- MacroPCA(X, k = 2, MacroPCApars = list(scale = do_scale, silent = TRUE))
    elapsed <- as.numeric(Sys.time() - t0, units = "secs")
    V <- res$loadings[, 1:2]
    flags <- matrix(0L, nrow = nrow(X), ncol = ncol(X))
    if (length(res$indcells) > 0) flags[res$indcells] <- 1L
    write.table(V, file.path(out_dir, paste0(base, "_macropca_", tag, ".csv")), sep = ",", row.names = FALSE, col.names = FALSE)
    write.table(flags, file.path(out_dir, paste0(base, "_macropca_", tag, "_flags.csv")), sep = ",", row.names = FALSE, col.names = FALSE)
    writeLines(format(elapsed), file.path(out_dir, paste0(base, "_macropca_", tag, ".time")))
  }
} else {
  stop(paste("Unknown mode:", mode))
}
