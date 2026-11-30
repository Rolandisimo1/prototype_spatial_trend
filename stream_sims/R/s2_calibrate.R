#!/usr/bin/env Rscript
# s2_calibrate.R -- per-tier interval calibration factor from the recovery simulations.
# z = (posterior mean - truth) / posterior SD for every unit and fit. The factor k is the value that makes
# mean +/- 1.96 k SD cover 95% of truths: k = quantile(|z|, 0.95) / 1.96. A bootstrap over FITS (not units, which are
# correlated within a fit) gives its 90% interval. Coverage of the widened interval is reported as a check.
# Usage: Rscript R/s2_calibrate.R <out.csv> <dir1> [<dir2> ...]
suppressPackageStartupMessages(library(data.table))
a <- commandArgs(TRUE); out <- a[1]; dirs <- a[-1]
z <- rbindlist(lapply(dirs, function(d) rbindlist(lapply(list.files(d, pattern = "_rep[0-9]+\\.rds$", full.names = TRUE), function(f) {
  x <- readRDS(f); if (is.null(x$sm)) return(NULL)
  rbindlist(lapply(c("A", "B", "C", "N"), function(k) data.table(run = basename(d), sp = x$sp, fit = paste(x$scen, x$rep), tier = k,
    z = (x$sm[[k]]$mean - x$sm[[k]]$true) / x$sm[[k]]$sd)))
})))))
set.seed(1)
res <- z[, {
  k <- quantile(abs(z), 0.95) / 1.96; fits <- unique(fit)
  bt <- replicate(200, { s <- sample(fits, replace = TRUE); zz <- unlist(lapply(s, function(f) z[fit == f])); quantile(abs(zz), 0.95) / 1.96 })
  .(fits = length(fits), cover95_raw = mean(abs(z) < 1.96), factor = k, factor_lo = quantile(bt, 0.05), factor_hi = quantile(bt, 0.95),
    cover95_widened = mean(abs(z) < 1.96 * k))
}, by = .(run, sp, tier)]
fwrite(res, out); print(res, digits = 3)
