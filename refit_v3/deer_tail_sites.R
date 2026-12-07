#!/usr/bin/env Rscript
# deer_tail_sites.R -- camera site-years with large fitted abundance (Roland 2026-12-07, "deer abundance tail"; cause
# finding only, no model change). For a pilot run (default v3 deer version c, HPC_r2) computes, per camera site-year i,
# the camera linear predictor of model_code_v3_national_scalar_ctr.R
#   eta_i = link_occ_intercept[cell_i] + MWMT_i * MWMT_effect[cell_i] + MCMT_i * MCMT_effect[cell_i]
#           + sum_j occ_beta[j] * x_ij + year_beta * year_occ_i,      lambda_i = exp(eta_i)  (Royle-Nichols intensity)
# over every 100th draw of every chain (as fitted_lambda_pct.R), and keeps the posterior mean of each additive term.
# For sites with posterior-mean lambda > THR (default 100) writes: coordinates, year, cell, posterior mean / median /
# 2.5-97.5% of lambda, each covariate in SD units (the standardised value the model sees; MWMT/MCMT as stored in the
# bundle), each term's posterior-mean contribution to eta, and the term with the largest |contribution|. The cell
# intercept is reported as its own term and ALSO split as (intercept - mean intercept over cells), so a site whose
# cell intercept is merely typical does not read as "intercept-driven".
# Usage: RUN_ROOT=... Rscript deer_tail_sites.R <run token> [THR]
#   writes $OUT_DIR/<run>_sites_gt<THR>.csv and <run>_all_sites_lambda.csv (refuses to overwrite).
args <- commandArgs(TRUE); run <- args[1]; THR <- if (length(args) > 1) as.numeric(args[2]) else 100
RD <- file.path(Sys.getenv("RUN_ROOT", "/share/rwkays/rwkays/refit_v3/HPC_r2"), run)
OD <- Sys.getenv("OUT_DIR", "/share/rwkays/rwkays/refit_v3/deer_tail"); dir.create(OD, showWarnings = FALSE)
o1 <- file.path(OD, sprintf("%s_sites_gt%g.csv", run, THR)); o2 <- file.path(OD, paste0(run, "_all_sites_lambda.csv"))
if (file.exists(o1) || file.exists(o2)) stop("exists, refusing to overwrite: ", o1)
b <- readRDS(file.path(RD, paste0("input_data_", run, ".RDS"))); cl <- b$constants_list
X <- as.matrix(cl$occ_covars); n <- nrow(X); p <- ncol(X); stopifnot(length(cl$cell) == n, length(cl$year_occ) == n)
oc <- b$real_data$occ.covs; stopifnot(nrow(oc) == n)
svc <- !is.null(cl$MWMT) && length(cl$MWMT) == n; stopifnot(svc)
terms <- c("cell_intercept", "MWMT_x_effect", "MCMT_x_effect", colnames(X), "year")
chains <- sort(as.integer(sub(sprintf("^chain_%s_([0-9]+)_single[.]RDS$", run), "\\1",
                          list.files(RD, sprintf("^chain_%s_[0-9]+_single[.]RDS$", run)))))
cat(run, ": chains", paste(chains, collapse = ","), "\n")
contrib <- matrix(0, n, length(terms), dimnames = list(NULL, terms)); L <- list(); nd <- 0; li_mean <- 0
for (k in chains) {
  s <- readRDS(file.path(RD, sprintf("chain_%s_%d_single.RDS", run, k)))$samples; s <- s[seq(100, nrow(s), by = 100), , drop = FALSE]
  ob <- s[, sprintf("occ_beta[%d]", seq_len(p)), drop = FALSE]
  li <- s[, grep("^link_occ_intercept", colnames(s)), drop = FALSE]
  me <- s[, sprintf("MWMT_effect[%d]", cl$cell), drop = FALSE]; mc <- s[, sprintf("MCMT_effect[%d]", cl$cell), drop = FALSE]
  lam <- matrix(NA_real_, nrow(s), n)
  for (d in seq_len(nrow(s))) {
    tm <- cbind(li[d, cl$cell], cl$MWMT * me[d, ], cl$MCMT * mc[d, ], sweep(X, 2, ob[d, ], `*`), s[d, "year_beta"] * cl$year_occ)
    contrib <- contrib + tm; lam[d, ] <- exp(rowSums(tm)); li_mean <- li_mean + mean(li[d, ]); nd <- nd + 1 }
  L[[length(L) + 1]] <- lam; rm(s, me, mc); gc(FALSE); cat("chain", k, "draws so far", nd, "\n")
}
contrib <- contrib / nd; li_mean <- li_mean / nd; lam <- do.call(rbind, L)
lm_ <- colMeans(lam); lq <- apply(lam, 2, quantile, c(.025, .5, .975))
all <- data.frame(row = seq_len(n), longitude = oc$longitude, latitude = oc$latitude, year = oc$year, cell = cl$cell,
                  lambda_mean = lm_, lambda_q025 = lq[1, ], lambda_median = lq[2, ], lambda_q975 = lq[3, ])
write.csv(all, o2, row.names = FALSE)
k <- which(lm_ > THR); cat(length(k), "of", n, "site-years with posterior-mean lambda >", THR, "\n")
cv <- X[k, , drop = FALSE]; colnames(cv) <- paste0("sd_", colnames(X))
ct <- contrib[k, , drop = FALSE]; colnames(ct) <- paste0("eta_", terms)
ct_rel <- ct; ct_rel[, "eta_cell_intercept"] <- ct_rel[, "eta_cell_intercept"] - li_mean
top <- apply(ct_rel, 1, function(r) { j <- which.max(abs(r)); sprintf("%s (%+.2f)", sub("^eta_", "", names(r)[j]), r[j]) })
res <- data.frame(all[k, ], sd_MWMT = cl$MWMT[k], sd_MCMT = cl$MCMT[k], year_occ = cl$year_occ[k], cv,
                  eta_total = rowSums(ct), ct, mean_cell_intercept_all_cells = li_mean,
                  eta_cell_intercept_minus_mean = ct_rel[, "eta_cell_intercept"], largest_term = top, row.names = NULL)
res <- res[order(-res$lambda_mean), ]
write.csv(res, o1, row.names = FALSE)
print(res[, c("longitude", "latitude", "year", "cell", "lambda_mean", "lambda_median", "eta_total", "largest_term")], row.names = FALSE)
cat("same cell for all?", length(unique(res$cell)), "distinct cells\n")
