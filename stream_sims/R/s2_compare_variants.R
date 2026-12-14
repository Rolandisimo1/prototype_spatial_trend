#!/usr/bin/env Rscript
# s2_compare_variants.R -- coverage of the Stage 2 estimator variants on the SAME simulated data sets (common fits only)
# Usage: Rscript R/s2_compare_variants.R <dir holding cov_* run folders> <run1> [<run2> ...]
suppressPackageStartupMessages(library(data.table))
a <- commandArgs(TRUE); H <- a[1]; runs <- a[-1]; pc <- function(x) 100 * (exp(x) - 1)
rd <- function(d) rbindlist(lapply(list.files(file.path(H, d), pattern = "_rep[0-9]+[.]rds$", full.names = TRUE), function(f) {
  x <- readRDS(f); if (is.null(x$sm)) return(NULL)
  rbindlist(lapply(c("A", "B", "C", "N"), function(k) { s <- x$sm[[k]]
    data.table(run = d, sp = x$sp, fit = paste(x$scen, x$rep), tier = k, c95 = s$true >= s$q025 & s$true <= s$q975, err = pc(s$mean) - pc(s$true),
               sd = 100 * s$sd, t = if (!is.null(x$t_all)) x$t_all else sum(x$t),
               su = if ("log_sigma_u" %in% rownames(x$fixed)) exp(x$fixed["log_sigma_u", 1]) else NA_real_) })) }))
r <- rbindlist(lapply(runs, rd))
for (s in unique(r$sp)) {
  z <- r[sp == s]; common <- Reduce(intersect, split(z$fit, z$run))
  cat("\n==", s, ": fits common to all runs:", length(common), "\n")
  print(dcast(z[fit %in% common, .(cov95 = round(mean(c95), 3)), by = .(run, tier)], run ~ tier, value.var = "cov95"))
  print(z[fit %in% common & tier == "A", .(rmse_A = round(sqrt(mean(err^2)), 2), mean_sd_A = round(mean(sd), 2),
                                           median_sigma_u = round(median(su), 4), median_fit_s = round(median(t))), by = run])
}
