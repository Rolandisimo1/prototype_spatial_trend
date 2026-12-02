#!/usr/bin/env Rscript
# c_v3_ridge.R -- centring constant for the fleet from the v3 pilot fits (Roland 2026-12-02: keep the current C, except
# the pilot species use the ridge slope of their v3 fit). C = -cov(theta0, theta1) / var(theta1) over all draws of the
# version-c chains (the fleet version), the same estimator as ctr_fleet/fleet_win5/c_weak4.R.
# Writes /share/rwkays/rwkays/refit_v3/C_v3_ridge.csv (refused if it exists).
R3 <- "/share/rwkays/rwkays/refit_v3"; out <- file.path(R3, "C_v3_ridge.csv"); if (file.exists(out)) stop("exists: ", out)
res <- NULL
for (sp in c("white-tailed_deer", "coyote", "moose", "eastern_chipmunk")) {
  run <- paste0(sp, "_v2u_v3_win5_c"); L <- list()
  for (k in 1:12) { s <- readRDS(file.path(R3, "HPC_r2", run, sprintf("chain_%s_%d_single.RDS", run, k)))$samples
    L[[k]] <- s[, c("theta0", "theta1")]; rm(s); gc(FALSE) }
  a <- do.call(rbind, L); C_old <- readRDS(file.path(R3, "HPC_r2", run, paste0("input_data_", run, ".RDS")))$constants_list$C_ctr
  res <- rbind(res, data.frame(species = sp, run = run, n = nrow(a), C_v3 = -cov(a)[1, 2] / var(a[, 2]), C_old = C_old,
                               cor_theta0_theta1 = cor(a)[1, 2], C_chain_min = min(sapply(L, function(m) -cov(m)[1, 2] / var(m[, 2]))),
                               C_chain_max = max(sapply(L, function(m) -cov(m)[1, 2] / var(m[, 2])))))
  print(tail(res, 1))
}
write.csv(res, out, row.names = FALSE); cat("DONE\n")
