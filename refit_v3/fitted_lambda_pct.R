#!/usr/bin/env Rscript
# fitted_lambda_pct.R -- per-camera-site abundance intensity implied by a v3 pilot fit (Roland 2026-12-07, truth-tail
# check for the stream_sims generator). lambda_i = exp(link_occ_intercept[cell_i] + MWMT_i * MWMT_effect[cell_i] +
# MCMT_i * MCMT_effect[cell_i] + occ_beta . x_i + year_beta * year_occ_i), the camera linear predictor of
# model_code_v3_national_scalar_ctr.R (cloglog occupancy = Royle-Nichols intensity, the quantity stream_sims simulates).
# Posterior mean of lambda per site over every 100th draw of all 12 chains; reports percentiles across camera site-years.
# Usage: Rscript fitted_lambda_pct.R <run token>   Writes /share/rwkays/rwkays/refit_v3/fitted_lambda/<run>.csv
run <- commandArgs(TRUE)[1]; RD <- file.path("/share/rwkays/rwkays/refit_v3/HPC_r2", run)
OD <- "/share/rwkays/rwkays/refit_v3/fitted_lambda"; dir.create(OD, showWarnings = FALSE)
out <- file.path(OD, paste0(run, ".csv")); if (file.exists(out)) stop("exists: ", out)
cl <- readRDS(file.path(RD, paste0("input_data_", run, ".RDS")))$constants_list
X <- as.matrix(cl$occ_covars); n <- nrow(X); stopifnot(length(cl$cell) == n, length(cl$year_occ) == n)
svc <- !is.null(cl$MWMT) && length(cl$MWMT) == n
acc <- numeric(n); nd <- 0
for (k in 1:12) {
  s <- readRDS(file.path(RD, sprintf("chain_%s_%d_single.RDS", run, k)))$samples; s <- s[seq(100, nrow(s), by = 100), , drop = FALSE]
  ob <- s[, sprintf("occ_beta[%d]", seq_len(ncol(X))), drop = FALSE]
  li <- s[, grep("^link_occ_intercept", colnames(s)), drop = FALSE]
  for (d in seq_len(nrow(s))) {
    eta <- (if (ncol(li) == 1) li[d, 1] else li[d, cl$cell]) + drop(X %*% ob[d, ]) + s[d, "year_beta"] * cl$year_occ
    if (svc) eta <- eta + cl$MWMT * s[d, sprintf("MWMT_effect[%d]", cl$cell)] + cl$MCMT * s[d, sprintf("MCMT_effect[%d]", cl$cell)]
    acc <- acc + exp(eta); nd <- nd + 1 }
  rm(s); gc(FALSE); cat("chain", k, "draws so far", nd, "\n")
}
lam <- acc / nd; q <- quantile(lam, c(.5, .99, .999, 1))
r <- data.frame(run = run, camera_site_years = n, draws = nd, svc = svc, p50 = q[1], p99 = q[2], p999 = q[3], max = q[4], mean = mean(lam))
write.csv(r, out, row.names = FALSE); print(r)
