#!/usr/bin/env Rscript
# truth_tail_l48.R -- simulated camera site-year abundance (true lambda) percentiles for the Stage 2 generator
# (Roland 2026-12-07: keep the generator; log 50/99/99.9/max against the per-site abundance fitted in the v3 pilot).
# 40 truths per scenario (Stage 2 seeds: SEED0 20261128 + 1000 * scenario index + rep), inputs_v4 + v4 camera moments.
# No fitting. Writes design/truth_tail_l48_v4.csv (one row per species x scenario x rep) -- refuses to overwrite.
suppressMessages(library(data.table)); SS_DIR <- getwd(); source("R/sim_core.R")
OUT <- "design/truth_tail_l48_v4.csv"; if (file.exists(OUT)) stop("exists: ", OUT)
ALL_SCEN <- c(names(SCEN_PCT), "random"); res <- list()
for (sp in c("coyote", "white-tailed_deer")) {
  inp <- readRDS(file.path("inputs_v4", paste0(sp, "_l48.rds"))); mom <- fread("design/cam_moments_l48_v4.csv")[species == sp]
  for (sc in ALL_SCEN) for (k in 1:40) { set.seed(20261128 + 1000 * match(sc, ALL_SCEN) + k); tr <- make_truth(inp, sc, mom)
    lam <- exp(tr$loglam[cbind(inp$cam$i, inp$cam$t)]); q <- quantile(lam, c(.5, .99, .999, 1))
    res[[length(res) + 1]] <- data.table(species = sp, scen = sc, rep = k, site_years = length(lam), p50 = q[1], p99 = q[2], p999 = q[3], max = q[4], Nmax = tr$Nmax) }
}
R <- rbindlist(res); fwrite(R, OUT)
print(R[, .(reps = .N, p50 = median(p50), p99 = median(p99), p99_hi = max(p99), p999 = median(p999), max_med = median(max), max_max = max(max)), by = species])
