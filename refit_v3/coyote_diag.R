#!/usr/bin/env Rscript
# =============================================================================
# coyote_diag.R -- REFIT v3 pilot, coyote diagnostics requested by Roland 2026-12-02 (before the fleet).
# Reads the existing chains and bundles (read-only); writes /share/rwkays/rwkays/refit_v3/coyote_diag/ (refused if it exists).
#  D1 site quality by year: for each deployment year 2021-2025, the mean over that year's deployments of
#     cloglog^-1(linear predictor WITHOUT the year term) = 1 - exp(-exp(eta - year_beta*year_occ)),
#     eta = link_occ_intercept[cell] + MWMT*MWMT_effect[cell] + MCMT*MCMT_effect[cell] + occ_covars %*% occ_beta.
#     Per posterior draw, then mean and 95% interval; version c and camonly; their difference per draw cannot be
#     formed (independent fits), so the c - camonly difference is reported from the two posteriors' means and the
#     interval of the difference of independent draws (paired by index; the two fits are independent).
#     Draws: every 100th of each chain (1,500 x 12 = 18,000).
#  D2 year_var and total_var_beta for version c in %/yr (full draws), with year_beta for reference.
#  D3 posterior correlations among occ_beta[log_pop], occ_beta[log_pop_sq], inat_b1, inat_b2 (version c, full draws);
#     plus theta0/theta0c vs theta1 (centring check).
#  D4 iNat pixel-sum geometry: sub-cells per cell50 (a full 50 km cell holds 100 5-km sub-cells) and the in_l48 report.
# The urban-rural screen is a separate script (coyote_urban_screen.R).
# =============================================================================
R3 <- "/share/rwkays/rwkays/refit_v3"; HR <- file.path(R3, "HPC_r2"); OD <- file.path(R3, "coyote_diag")
if (file.exists(OD)) stop("exists, refusing to reuse: ", OD); dir.create(OD)
run <- function(v) paste0("coyote_v2u_v3_win5_", v)
bun <- function(v) readRDS(file.path(HR, run(v), paste0("input_data_", run(v), ".RDS")))
bc <- bun("c"); bo <- bun("camonly"); clc <- bc$constants_list; clo <- bo$constants_list
for (n in c("occ_covars", "MWMT", "MCMT", "cell", "year_occ")) stopifnot(isTRUE(all.equal(clc[[n]], clo[[n]])))
stopifnot(isTRUE(clc$has_SVC), isTRUE(clo$has_SVC))
ysd <- unname(bc$scales$year$cam[2]); yc <- unname(bc$scales$year$cam[1])
stopifnot(isTRUE(all.equal(ysd, unname(bc$scales$year$inat[2]))), isTRUE(all.equal(ysd, unname(bo$scales$year$cam[2]))))
cal <- clc$year_occ * ysd + yc; stopifnot(max(abs(cal - round(cal))) < 1e-6); cal <- round(cal)
cat("deployments per year:\n"); print(table(cal))
X <- clc$occ_covars; cell <- clc$cell; MW <- clc$MWMT; MC <- clc$MCMT; P <- ncol(X); cn_X <- colnames(X)
cat("occ covariates:", cn_X, "\n")
pc <- function(b) 100 * (exp(b / ysd) - 1)
q <- function(x) c(mean = mean(x), q025 = unname(quantile(x, .025)), q975 = unname(quantile(x, .975)))

site_quality <- function(v) {
  yrs <- sort(unique(cal)); out <- list(); full <- list()
  for (k in 1:12) {
    s <- readRDS(file.path(HR, run(v), sprintf("chain_%s_%d_single.RDS", run(v), k)))$samples
    keep <- intersect(c("year_beta", "year_var", "total_var_beta", "theta0", "theta0c", "theta1", "inat_b1", "inat_b2",
                        paste0("occ_beta[", 1:P, "]")), colnames(s))
    full[[k]] <- s[, keep, drop = FALSE]
    s <- s[seq(100, nrow(s), by = 100), , drop = FALSE]
    B <- s[, paste0("occ_beta[", 1:P, "]"), drop = FALSE]
    L <- s[, grep("^link_occ_intercept\\[", colnames(s)), drop = FALSE]
    W <- s[, grep("^MWMT_effect\\[", colnames(s)), drop = FALSE]; C <- s[, grep("^MCMT_effect\\[", colnames(s)), drop = FALSE]
    stopifnot(ncol(L) == clc$ncell100, ncol(W) == clc$ncell100, ncol(C) == clc$ncell100)
    # eta without year: sites x draws
    eta <- t(L[, cell, drop = FALSE]) + MW * t(W[, cell, drop = FALSE]) + MC * t(C[, cell, drop = FALSE]) + X %*% t(B)
    psi0 <- 1 - exp(-exp(eta))
    psiY <- 1 - exp(-exp(eta + outer(clc$year_occ, s[, "year_beta"])))
    out[[k]] <- cbind(sapply(yrs, function(y) colMeans(psi0[cal == y, , drop = FALSE])),
                      sapply(yrs, function(y) colMeans(psiY[cal == y, , drop = FALSE])))
    rm(s, eta, psi0, psiY, L, W, C); gc(FALSE); cat(v, "chain", k, format(Sys.time()), "\n")
  }
  M <- do.call(rbind, out); ny <- length(yrs)
  list(years = yrs, noyear = M[, 1:ny, drop = FALSE], withyear = M[, ny + 1:ny, drop = FALSE], full = do.call(rbind, full))
}
SQ <- list(c = site_quality("c"), camonly = site_quality("camonly"))
yrs <- SQ$c$years; n <- min(nrow(SQ$c$noyear), nrow(SQ$camonly$noyear))
tab <- do.call(rbind, lapply(seq_along(yrs), function(j) {
  a <- SQ$c$noyear[, j]; o <- SQ$camonly$noyear[, j]; d <- a[1:n] - o[1:n]
  data.frame(year = yrs[j], n_deployments = sum(cal == yrs[j]), naive_detected_share = NA,
             c_mean = mean(a), c_lo = quantile(a, .025), c_hi = quantile(a, .975),
             camonly_mean = mean(o), camonly_lo = quantile(o, .025), camonly_hi = quantile(o, .975),
             diff_mean = mean(d), diff_lo = quantile(d, .025), diff_hi = quantile(d, .975),
             c_withyear = mean(SQ$c$withyear[, j]), camonly_withyear = mean(SQ$camonly$withyear[, j]), row.names = NULL)
}))
y <- bc$real_data$y; stopifnot(nrow(y) == length(cal))
tab$naive_detected_share <- sapply(yrs, function(yy) mean(rowSums(y[cal == yy, , drop = FALSE] > 0, na.rm = TRUE) > 0))
# change in site quality across the window: log-linear slope of the yearly mean per draw, in %/yr of calendar time
slope <- function(M) apply(M, 1, function(r) 100 * (exp(coef(lm(log(r) ~ yrs))[2]) - 1))
sq_trend <- rbind(c = q(slope(SQ$c$noyear)), camonly = q(slope(SQ$camonly$noyear)),
                  diff = q(slope(SQ$c$noyear[1:n, ]) - slope(SQ$camonly$noyear[1:n, ])))
write.csv(tab, file.path(OD, "D1_site_quality_by_year.csv"), row.names = FALSE)
write.csv(sq_trend, file.path(OD, "D1_site_quality_trend.csv"))
cat("\nD1 site quality by year (year term removed):\n"); print(tab, digits = 3); print(sq_trend, digits = 3)

F <- SQ$c$full
D2 <- rbind(year_beta = q(pc(F[, "year_beta"])), year_var = q(pc(F[, "year_var"])), total_var_beta = q(pc(F[, "total_var_beta"])),
            camonly_year_beta = q(pc(SQ$camonly$full[, "year_beta"])))
D2 <- cbind(D2, p_pos = c(mean(F[, "year_beta"] > 0), mean(F[, "year_var"] > 0), mean(F[, "total_var_beta"] > 0),
                          mean(SQ$camonly$full[, "year_beta"] > 0)))
write.csv(D2, file.path(OD, "D2_trends_pct.csv")); cat("\nD2 %/yr:\n"); print(D2, digits = 3)

ilp <- match(c("log_pop", "log_pop_sq"), cn_X); stopifnot(!anyNA(ilp))
cols <- c(paste0("occ_beta[", ilp, "]"), "inat_b1", "inat_b2"); stopifnot(all(cols %in% colnames(F)))
R4 <- cor(F[, cols]); dimnames(R4) <- rep(list(c("occ_beta[log_pop]", "occ_beta[log_pop_sq]", "inat_b1", "inat_b2")), 2)
ext <- c(cols, "year_beta", "year_var", "theta1"); Rx <- cor(F[, ext]); dimnames(Rx) <- rep(list(c(rownames(R4), "year_beta", "year_var", "theta1")), 2)
write.csv(R4, file.path(OD, "D3_pop_correlations.csv")); write.csv(Rx, file.path(OD, "D3_pop_correlations_extended.csv"))
cat("\nD3 posterior correlations:\n"); print(round(R4, 3)); print(round(Rx, 3))
cat("\npop term posteriors:\n"); print(t(sapply(cols, function(cc) q(F[, cc]))), digits = 3)
ctr <- c(C_ctr = clc$C_ctr, cor_theta0c_theta1 = cor(F[, "theta0c"], F[, "theta1"]),
         cor_theta0_theta1 = if ("theta0" %in% colnames(F)) cor(F[, "theta0"], F[, "theta1"]) else NA,
         ridge_slope_theta0_on_theta1 = if ("theta0" %in% colnames(F)) cov(F[, "theta0"], F[, "theta1"]) / var(F[, "theta1"]) else NA)
cat("\ncentring check:\n"); print(ctr, digits = 4); write.csv(t(ctr), file.path(OD, "D3_centring_check.csv"), row.names = FALSE)

nsub <- clc$inat_cell50_end - clc$inat_cell50_start + 1
D4 <- c(ncell50 = length(nsub), max = max(nsub), median = median(nsub), n_lt_full = sum(nsub < max(nsub)),
        n_lt_half = sum(nsub < max(nsub) / 2), n_lt_10 = sum(nsub < 10))
cat("\nD4 sub-cells per cell50:\n"); print(D4); print(quantile(nsub, c(0, .05, .1, .25, .5)))
print(bc$v3$in_l48_report)
saveRDS(list(tab = tab, sq_trend = sq_trend, D2 = D2, R4 = R4, Rx = Rx, ctr = ctr, nsub = nsub, D4 = D4,
             in_l48 = bc$v3$in_l48_report, made = format(Sys.time())), file.path(OD, "coyote_diag.rds"))
cat("DONE\n")
