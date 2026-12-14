#!/usr/bin/env Rscript
# step4_collinearity.R -- REFIT v3 Step 4: Pearson correlations and VIFs of the 15 terms
# (13 occ_covars + MWMT + MCMT) on the REAL design matrices of one bundle, separately
# for camera occ_covars rows and iNat xdat_inat rows (year layer 1; covariates are static).
# Usage: Rscript step4_collinearity.R <bundle.RDS> <species> <out_dir>
# Writes <out_dir>/collinearity_<species>.csv; exit 4 if any |r| > 0.8 or VIF > 10.
args <- commandArgs(TRUE); b <- readRDS(args[1]); sp <- args[2]; od <- args[3]
cl <- b$constants_list
Xc <- cbind(cl$occ_covars, MWMT = cl$MWMT, MCMT = cl$MCMT)
Xi <- cbind(cl$xdat_inat[, , 1], MWMT = cl$MWMT_inat[, 1], MCMT = cl$MCMT_inat[, 1])
stopifnot(identical(colnames(Xc), colnames(Xi)), ncol(Xc) == 15)
out <- list(); flag <- character(0)
for (k in c("camera", "inat")) {
  X <- if (k == "camera") Xc else Xi
  R <- cor(X); vif <- diag(solve(R))
  d <- data.frame(species = sp, stream = k, n_rows = nrow(X), term = colnames(X), VIF = round(vif, 3), round(R, 4), check.names = FALSE)
  out[[k]] <- d
  R0 <- R; diag(R0) <- 0; w <- which(abs(R0) == max(abs(R0)), arr.ind = TRUE)[1, ]
  cat(sprintf("%s %-6s rows %7d  max|r| %.3f (%s vs %s)  max VIF %.2f (%s)\n", sp, k, nrow(X), max(abs(R0)),
              colnames(X)[w[1]], colnames(X)[w[2]], max(vif), names(which.max(vif))))
  if (max(abs(R0)) > 0.8) flag <- c(flag, sprintf("%s |r| %.3f", k, max(abs(R0))))
  if (max(vif) > 10) flag <- c(flag, sprintf("%s VIF %.2f", k, max(vif)))
}
dir.create(od, showWarnings = FALSE, recursive = TRUE)
write.csv(do.call(rbind, out), file.path(od, paste0("collinearity_", sp, ".csv")), row.names = FALSE)
if (length(flag)) { cat("STEP 4 STOP:", sp, paste(flag, collapse = "; "), "\n"); quit(status = 4) }
cat("STEP 4 PASS:", sp, "\n")
