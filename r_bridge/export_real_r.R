# Export canonical TopGear and Glass matrices from R packages (robustHD + cellWise)
# to ASCII CSVs so Python and R see BIT-FOR-BIT IDENTICAL real datasets.
#
# Usage: Rscript export_real_r.R <out_dir>
.libPaths(c(Sys.getenv("RLIB"), .libPaths()))
suppressPackageStartupMessages({ library(cellWise); library(robustHD) })

out_dir <- commandArgs(trailingOnly = TRUE)[1]
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# 1. TopGear: exact cellWise MacroPCA_examples vignette preprocessing
data(TopGear)
myTopGear <- TopGear
rownames(myTopGear) <- paste(myTopGear[, 1], myTopGear[, 2])
rownames(myTopGear)[165] <- "Mercedes-Benz G"
myTopGear <- myTopGear[, -31]  # drop Verdict
transTG <- myTopGear
for (v in c("Price", "Displacement", "BHP", "Torque", "TopSpeed")) {
  transTG[[v]] <- log(myTopGear[[v]])
}
chkTG <- checkDataSet(transTG, silent = TRUE)
remTG <- as.matrix(chkTG$remX)
# Robustly standardize columns with cellWise::estLocScale so unscaled methods (cellPCA, PCA, ROBPCA, PCP)
# operate on the same dimensionless scale as MacroPCA(scale=TRUE)
lsTG <- estLocScale(remTG)
remTG_scaled <- sweep(sweep(remTG, 2, lsTG$loc, "-"), 2, lsTG$scale, "/")

# Complete-case subset (no NAs) so ALL methods can be compared on identical observations
keep_cc <- complete.cases(remTG_scaled)
remTG_cc_scaled <- remTG_scaled[keep_cc, , drop = FALSE]

write.csv(remTG, file.path(out_dir, "topgear_raw_na.csv"), row.names = TRUE, na = "NaN")
write.csv(remTG_scaled, file.path(out_dir, "topgear_scaled_na.csv"), row.names = TRUE, na = "NaN")
write.csv(remTG_cc_scaled, file.path(out_dir, "topgear_cc_scaled.csv"), row.names = TRUE, na = "NaN")

cat(sprintf("TopGear remTG: %d x %d (NAs=%d); complete cases: %d x %d\n",
            nrow(remTG), ncol(remTG), sum(is.na(remTG)), nrow(remTG_cc_scaled), ncol(remTG_cc_scaled)))

# 2. Glass: cellWise::data_glass (180 x 750 EPXMA glass spectra)
data(data_glass)
Xglass <- as.matrix(data_glass)
chkG <- checkDataSet(Xglass, silent = TRUE)
remG <- as.matrix(chkG$remX)

write.table(Xglass, file.path(out_dir, "glass_raw.csv"), sep = ",", row.names = FALSE, col.names = FALSE)
write.table(remG, file.path(out_dir, "glass_clean.csv"), sep = ",", row.names = FALSE, col.names = FALSE)
writeLines(as.character(chkG$colInAnalysis), file.path(out_dir, "glass_clean_cols.txt"))

cat(sprintf("Glass raw: %d x %d (NAs=%d); checkDataSet clean: %d x %d (dropped %d cols)\n",
            nrow(Xglass), ncol(Xglass), sum(is.na(Xglass)), nrow(remG), ncol(remG), ncol(Xglass) - ncol(remG)))
