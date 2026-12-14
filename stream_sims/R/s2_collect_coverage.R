#!/usr/bin/env Rscript
# s2_collect_coverage.R -- pool the Stage 2 recovery fits (tests/t02_coverage.R outputs) into one table per tier and
# scenario: 95% and 90% interval coverage, bias and RMSE in %/yr, mean posterior SD in %/yr, fit failures.
# Usage: Rscript R/s2_collect_coverage.R <dir with <sp>_<scen>_repNNN.rds> <out.csv>
suppressPackageStartupMessages(library(data.table))
a <- commandArgs(TRUE); fs <- list.files(a[1], pattern = "_rep[0-9]+\\.rds$", full.names = TRUE)
pc <- function(x) 100 * (exp(x) - 1)
rows <- list(); fail <- list()
for (f in fs) {
  x <- readRDS(f)
  if (!is.null(x$error) || is.null(x$sm)) { fail[[f]] <- data.table(file = basename(f), why = if (!is.null(x$error)) x$error else "no draws"); next }
  for (k in c("A", "B", "C", "N")) {
    d <- x$sm[[k]]
    rows[[length(rows) + 1]] <- data.table(species = x$sp, scen = x$scen, rep = x$rep, tier = k, unit = d$unit, n_cells = d$n_cells,
      true = pc(d$true), est = pc(d$mean), sd = 100 * d$sd, cov95 = d$true >= d$q025 & d$true <= d$q975,
      cov90 = d$true >= d$q05 & d$true <= d$q95, conv = x$conv, pdHess = x$pdHess, t_fit = if (!is.null(x$t_all)) x$t_all else sum(x$t))
  }
}
r <- rbindlist(rows)
s <- r[, .(fits = uniqueN(rep), units = .N, cover95 = mean(cov95), cover90 = mean(cov90), bias = mean(est - true),
           rmse = sqrt(mean((est - true)^2)), mean_sd = mean(sd), not_conv = sum(conv != 0) / max(1, uniqueN(tier)),
           mean_fit_s = mean(t_fit)), by = .(species, tier, scen)]
s_all <- r[, .(scen = "all", fits = uniqueN(paste(scen, rep)), units = .N, cover95 = mean(cov95), cover90 = mean(cov90),
               bias = mean(est - true), rmse = sqrt(mean((est - true)^2)), mean_sd = mean(sd), not_conv = NA_real_, mean_fit_s = mean(t_fit)),
           by = .(species, tier)]
out <- rbind(s, s_all)[order(species, tier, scen)]
fwrite(out, a[2]); fwrite(r, sub("\\.csv$", "_units.csv", a[2]))
if (length(fail)) { ff <- rbindlist(fail); fwrite(ff, sub("\\.csv$", "_failures.csv", a[2])); cat(nrow(ff), "failed fits\n") }
print(out, digits = 3)
