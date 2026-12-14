#!/usr/bin/env Rscript
# inat_bpop_l48.R -- empirical population exponent of iNat records beyond the effort offset, per species:
# quasi-Poisson GLM of real 2016-2025 records per cell on log_pop (= log1p people/km2), offset log(all-mammal records).
# Used as the truth's b_pop (SIM_LOG 2026-11-28: the literal "x human population" exponent 1 puts 56-76% of records in
# 10 cells against 18-47% in the real data). Pending Roland's confirmation.
suppressPackageStartupMessages(library(data.table)); SS <- "/Users/rwkays/claude_code/data_integration_arielle/stream_sims_wt/stream_sims"
top <- function(w) sum(sort(w, decreasing = TRUE)[1:10]) / sum(w)
res <- rbindlist(lapply(c("coyote", "white-tailed_deer", "eastern_gray_squirrel", "bobcat", "fisher"), function(sp) {
  inp <- readRDS(file.path(SS, "inputs", paste0(sp, "_l48.rds"))); E <- rowSums(inp$inat_E); o <- rowSums(inp$inat_obs); lp <- inp$cells$log_pop
  g <- glm(o ~ offset(log(pmax(E, 1))) + lp, family = quasipoisson, subset = E > 0)
  data.table(species = sp, b_pop = unname(coef(g)[2]), se = unname(sqrt(diag(vcov(g)))[2]),
             top10_real = top(o), top10_effort = top(E), top10_effort_x_pop = top(E * exp(lp)))
}))
print(res); fwrite(res, file.path(SS, "design/inat_bpop_l48.csv"))
