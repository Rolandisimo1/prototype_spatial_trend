# Which nodes give a non-finite initial logProb? Read-only on the run dir. Arg: run token.
suppressPackageStartupMessages({ library(nimbleEcology) })
tok <- commandArgs(TRUE)[1]; setwd(file.path("/share/rwkays/rwkays/refit_v3/HPC", tok))
source("integration_helper_v3.R"); source("model_code_v3_national_scalar_ctr.R")
b <- readRDS(paste0("input_data_", tok, ".RDS")); cl <- b$constants_list
cat("NA in constants:\n"); for (n in names(cl)) if (is.numeric(cl[[n]]) && anyNA(cl[[n]])) cat("  ", n, sum(is.na(cl[[n]])), "of", length(cl[[n]]), "\n")
cat("NA in inits:\n"); for (n in names(b$inits_list)) if (anyNA(b$inits_list[[n]])) cat("  ", n, sum(is.na(b$inits_list[[n]])), "\n")
cat("inits names:", paste(names(b$inits_list), collapse = ", "), "\n")
dat <- list(y = b$real_data$y)
if (cl$inat_on == 1) { dat$y_inat <- b$inat_y; dat$inat_effort <- b$inat_effort }
m <- nimbleModel(model_code_v3_national_scalar_ctr, constants = cl, data = dat, inits = b$inits_list, calculate = FALSE)
for (v in m$getVarNames()) {
  nd <- m$expandNodeNames(v); if (!length(nd)) next
  lp <- tryCatch(m$calculate(nd), error = function(e) NA)
  vals <- m[[v]]
  cat(sprintf("%-26s nodes %7d  logProb %-14s  NA values %d\n", v, length(nd), format(lp), sum(is.na(vals))))
}
