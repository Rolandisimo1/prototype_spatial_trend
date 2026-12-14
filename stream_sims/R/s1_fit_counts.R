#!/usr/bin/env Rscript
# s1_fit_counts.R -- fit-count estimate for Sim 1 and Sim 2 from the applicability matrix (Stage 1).
# Assumptions (logged in SIM_LOG.md, 2026-11-28):
#   scenarios: 1 random-mean (species mean U(-10,+10)%/yr) + 4 fixed means (-3, -3.5, 0, +3 %/yr) = 5; R = 100 reps
#   Sim 1 Actual: every non-empty subset of the species' applicable streams, minus iNat alone (no unbiased stream,
#                 so the trend is not identified); all 5 scenarios
#   Sim 1 Parity: baseline (camera+iNat) + baseline plus each other stream; all 5 scenarios
#   Break-even  : each added stream at V = 6 volumes + 1 reference fit (baseline + one more Snapshot-sized camera year);
#                 scenarios -3%/yr (power) and 0 (false trend) only
#   Sim 2       : M = 6 magnitudes per bias; drifts as linear and as step (classifier: step at year 5 only);
#                 scenarios 0 (false-trend rate) and -3%/yr (missed-trend rate); fitted on baseline (+ the biased stream)
suppressPackageStartupMessages(library(data.table))
SS <- "/Users/rwkays/claude_code/data_integration_arielle/stream_sims_wt/stream_sims"
am <- fread(file.path(SS, "design/applicability_matrix.csv"))
S <- 5; R <- 100; V <- 6; M <- 6; S_be <- 2; S_b <- 2
# eDNA DROPPED 2026-11-30 (Roland: simplify Stage 3). The matrix keeps its edna column as the Stage 1 assessment.
st <- c("camera", "inat", "acoustic", "harvest")
rows <- lapply(seq_len(nrow(am)), function(i) {
  a <- unlist(am[i, ..st]) == "Y"; k <- sum(a)
  combos <- 2^k - 1 - 1                       # minus iNat alone
  parity <- 1 + (k - 2)
  be <- (k - 2) * V + 1
  bias <- 6 + 6 + 2 * M + 2 * M + M +           # iNat static, camera trail, iNat adoption, camera trigger, classifier (camera)
          a[["acoustic"]] * M +                 # classifier (acoustic)
          a[["harvest"]] * (M + 2 * M)          # harvest effort by state (static), regulation change
  data.table(region = am$region[i], species = am$species[i], streams = k, combos_actual = combos,
             sim1_actual = combos * S * R, sim1_parity = parity * S * R, breakeven = be * S_be * R,
             sim2_settings = bias, sim2 = bias * S_b * R)
})
fc <- rbindlist(rows)
fc[, total := sim1_actual + sim1_parity + breakeven + sim2]
tot <- fc[, lapply(.SD, sum), by = region, .SDcols = c("sim1_actual", "sim1_parity", "breakeven", "sim2", "total")]
extra <- data.table(stage = c("Stage 2 validation (recovery 100 reps x 5 scenarios + NIMBLE pair + 2 regional cells x 20 reps)",
                              "Stage 3 coyote pilot (baseline + each single stream = 3 combos x 5 scenarios x 20 reps)"),
                    fits = c(100 * 5 + 1 + 2 * 20, 3 * 5 * 20))
fwrite(fc, file.path(SS, "design/fit_counts_by_species.csv"))
print(fc); print(tot); print(extra)
gt <- sum(fc$total) + sum(extra$fits)
ch <- data.table(min_per_fit = c(1, 3, 10), core_hours = round(gt * c(1, 3, 10) / 60),
                 wall_hours_at_200_jobs = round(gt * c(1, 3, 10) / 60 / 200, 1))
cat("\ngrand total fits:", gt, "\n"); print(ch)
fwrite(ch, file.path(SS, "design/core_hours_by_fit_time.csv"))
