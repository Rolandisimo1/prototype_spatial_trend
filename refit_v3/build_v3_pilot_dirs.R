#!/usr/bin/env Rscript
# =============================================================================
# build_v3_pilot_dirs.R -- REFIT v3 Step 7: one run dir per species x version
# under /share/rwkays/rwkays/refit_v3/HPC/ (refused if it exists), from the
# signed-off v3 bundle (refit_v3/bundles/<sp>_v2u_v3_win5/). Versions:
#   a       new covariates, log_pop linear only (log_pop_sq dropped), use_inat_pop_bias = FALSE
#   b       as a plus log_pop_sq
#   c       as b plus use_inat_pop_bias = TRUE (inat_b1, inat_b2)
#   camonly camera-only reference (inat_on = 0) on the b covariates
# Every version re-runs assert_shared_scales() on its own constants.
# Centring constant C_ctr: the species' win5 value in ctr_fleet/fleet_win5/C_win5_used.csv (centring is an exact
# reparameterisation; C affects mixing only). Coyote: decision M2 campaign exclusion applied to the iNat stream
# (cells from table_campaign_strong_effects.csv: inat_y NA, effort 0, n_cells_year / inat_cells_by_year rebuilt),
# exactly as apply_campaign_exclusion.R does it.
# Usage: Rscript build_v3_pilot_dirs.R <species> [<species> ...]
# =============================================================================
suppressPackageStartupMessages(library(dplyr))
source("/home/rwkays/isdm/v2_prep/v3_covariate_functions.R")
R3 <- "/share/rwkays/rwkays/refit_v3"; RUN_ROOT <- Sys.getenv("RUN_ROOT", file.path(R3, "HPC_r2")); CF <- "/share/rwkays/rwkays/ctr_fleet"
Cw <- read.csv(file.path(CF, "fleet_win5/C_win5_used.csv"), header = FALSE, col.names = c("run", "C"))
camp <- read.csv(file.path(CF, "campaign_excl_run/table_campaign_strong_effects.csv"), check.names = FALSE, stringsAsFactors = FALSE)
CAMP_LABEL <- c(coyote = "Coyote", bobcat = "Bobcat", northern_raccoon = "Northern raccoon",
                california_ground_squirrel = "California ground squirrel")
files <- c("/home/rwkays/isdm/v2_prep/integration_helper_v3.R", "/home/rwkays/isdm/v2_prep/v3_covariate_functions.R",
           "/home/rwkays/isdm/v2_prep/model_code_v3_national_scalar_ctr.R", "/home/rwkays/isdm/v2_prep/pipeline_helper_v3.R",
           "/home/rwkays/isdm/refit_v3/HPC_run_model_single_v3.R")

rebuild_cells_by_year <- function(eff) {
  idx <- lapply(seq_len(ncol(eff)), function(t) which(eff[, t] > 0))
  m <- matrix(NA, max(lengths(idx)), ncol(eff))
  for (t in seq_along(idx)) if (length(idx[[t]])) m[seq_along(idx[[t]]), t] <- idx[[t]]
  list(n = lengths(idx), m = m)
}

for (sp in commandArgs(TRUE)) {
  src <- file.path(R3, "bundles", paste0(sp, "_v2u_v3_win5"), paste0("input_data_", sp, "_v2u.RDS"))
  if (!file.exists(src)) stop("no v3 bundle for ", sp, ": ", src)
  if (file.exists(file.path(dirname(src), "BUNDLE_REVIEW_REQUIRED"))) stop(sp, ": bundle carries BUNDLE_REVIEW_REQUIRED")
  b0 <- readRDS(src)
  stopifnot(identical(b0$covset, "v3")); assert_shared_scales(b0)
  crun <- Cw$run[grepl(paste0("^", sp, "_v2u_national_scalar_win5_ctr"), Cw$run)]
  stopifnot(length(crun) == 1); C <- as.numeric(Cw$C[Cw$run == crun]); stopifnot(is.finite(C))
  excl_note <- "none"
  if (sp %in% names(CAMP_LABEL)) {
    cells <- sort(unique(as.integer(unlist(strsplit(camp$cell50_list[camp$species == CAMP_LABEL[[sp]]], ";", fixed = TRUE)))))
    hit <- match(cells, as.integer(rownames(b0$inat_y)))
    if (anyNA(hit)) stop(sp, ": campaign cell50 not in the v3 bundle: ", paste(cells[is.na(hit)], collapse = ","))
    rec <- sum(b0$inat_y[hit, ], na.rm = TRUE)
    b0$inat_y[hit, ] <- NA; b0$inat_effort[hit, ] <- 0
    cb <- rebuild_cells_by_year(b0$inat_effort)
    b0$constants_list$n_cells_year <- cb$n; b0$constants_list$inat_cells_by_year <- cb$m
    excl_note <- sprintf("decision M2: %d campaign cell50s excluded from the iNat stream (%d records removed)", length(cells), rec)
    cat(sp, ":", excl_note, "\n")
  }
  for (v in strsplit(Sys.getenv("VERSIONS", "a b c camonly"), " ")[[1]]) {   # VERSIONS env: subset, e.g. "c camonly" (CGS 2026-12-02)
    stopifnot(v %in% c("a", "b", "c", "camonly"))
    tok <- paste0(sp, "_v2u_v3_win5_", v); dst <- file.path(RUN_ROOT, tok)
    if (file.exists(dst)) stop("refusing to reuse ", dst)
    b <- b0; cl <- b$constants_list
    if (v == "a") {
      k <- which(colnames(cl$occ_covars) != "log_pop_sq")
      cl$occ_covars <- cl$occ_covars[, k, drop = FALSE]
      cl$xdat_inat  <- cl$xdat_inat[, k, , drop = FALSE]
      cl$numOccCovars <- length(k); cl$occ_beta_sd <- cl$occ_beta_sd[k]
      cl$interaction_group <- cl$interaction_group[k]
      b$scales$log_pop_sq <- NULL
    }
    cl$use_inat_pop_bias <- v == "c"
    cl$inat_on <- if (v == "camonly") 0 else 1
    cl$C_ctr <- C
    il <- b$inits_list
    il$occ_beta <- rep(0, cl$numOccCovars)
    il$theta0c <- il$theta0 + il$theta1 * C; il$theta0 <- NULL
    if (v == "c") { il$inat_b1 <- 0; il$inat_b2 <- 0 }
    # 2026-11-26: the bundle inits carry no sigma_year_beta / sigma_year_var, so the initial logProb was NA in every
    # smoke test (HPC/ dirs, round 1). Start both hyper-SDs at 1 (inside their dunif(0, 2) priors), as the sims do.
    for (nm in c("sigma_year_beta", "sigma_year_var")) if (is.null(il[[nm]]) || anyNA(il[[nm]])) il[[nm]] <- 1
    for (nm in c("year_beta", "year_var")) if (is.null(il[[nm]]) || anyNA(il[[nm]])) il[[nm]] <- 0
    b$constants_list <- cl; b$inits_list <- il
    b$occ_cov_names <- colnames(cl$occ_covars)
    b$v3_version <- v; b$campaign_exclusion <- excl_note
    b$pilot_note <- sprintf("REFIT v3 pilot %s, version %s, built %s from %s; C_ctr %.10g (%s)", sp, v, format(Sys.time()), src, C, crun)
    assert_shared_scales(b)
    stopifnot(length(cl$occ_beta_sd) == cl$numOccCovars, length(il$occ_beta) == cl$numOccCovars,
              identical(colnames(cl$occ_covars), dimnames(cl$xdat_inat)[[2]]))
    dir.create(dst, recursive = TRUE)
    saveRDS(b, file.path(dst, paste0("input_data_", tok, ".RDS")))
    file.copy(files, dst)
    writeLines(c(b$pilot_note, paste("occ_covars:", paste(colnames(cl$occ_covars), collapse = ", ")),
                 paste("occ_beta prior sd:", paste(cl$occ_beta_sd, collapse = ", ")),
                 paste("use_inat_pop_bias:", cl$use_inat_pop_bias, " inat_on:", cl$inat_on), paste("campaign:", excl_note)),
               file.path(dst, "V3_README.txt"))
    cat("built", dst, "\n")
  }
}
