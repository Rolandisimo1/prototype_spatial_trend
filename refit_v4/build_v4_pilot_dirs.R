#!/usr/bin/env Rscript
# =============================================================================
# build_v4_pilot_dirs.R -- v4 fork of refit_v3/build_v3_pilot_dirs.R (Roland 2026-12-03, item 4). Differences:
#   * bundle = refit_v4/bundles/<sp>_v4_v3_win5/input_data_<sp>_v4u.RDS (camera side from the v4 record);
#   * feature type from the v4 deployments' feature_class (trail_or_road / none / unknown_other), joined by
#     coordinates (5 dp) + year as before; NEVER reads combined_deployments_all.csv;
#   * no bait guard: v4 removed baited deployments upstream (qc_filter_log.csv);
#   * run dirs <sp>_v4_v3_win5_<version> under RUN_ROOT (default refit_v4/HPC_v4).
#   * 2026-12-08: env BTAG (default v4) and MASK (default v4u) select the bundle bundles/<sp>_<BTAG>_v3_win5/
#     input_data_<sp>_<MASK>.RDS and name the run dirs <sp>_<BTAG>_v3_win5_<version>; hibernation-windowed bundles use
#     BTAG=v4h MASK=v4h (Roland 2026-12-07). Defaults reproduce the original behaviour exactly.
# ---- original header ----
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
R3 <- "/share/rwkays/rwkays/refit_v3"; R4 <- "/share/rwkays/rwkays/refit_v4"; RUN_ROOT <- Sys.getenv("RUN_ROOT", file.path(R4, "HPC_v4")); dir.create(RUN_ROOT, showWarnings = FALSE); CF <- "/share/rwkays/rwkays/ctr_fleet"
Cw <- read.csv(file.path(CF, "fleet_win5/C_win5_used.csv"), header = FALSE, col.names = c("run", "C"))
camp <- read.csv(file.path(CF, "campaign_excl_run/table_campaign_strong_effects.csv"), check.names = FALSE, stringsAsFactors = FALSE)
CAMP_LABEL <- c(coyote = "Coyote", bobcat = "Bobcat", northern_raccoon = "Northern raccoon",
                california_ground_squirrel = "California ground squirrel")
files <- c("/home/rwkays/isdm/v2_prep/integration_helper_v3.R", "/home/rwkays/isdm/v2_prep/v3_covariate_functions.R",
           "/home/rwkays/isdm/v2_prep/model_code_v3_national_scalar_ctr.R", "/home/rwkays/isdm/v2_prep/pipeline_helper_v3.R",
           "/home/rwkays/isdm/refit_v3/HPC_run_model_single_v3.R")

# ---- FEATURE TYPE (Roland 2026-12-02) -------------------------------------------------------------------------
# Detection covariate with three levels, joined to each camera deployment of the bundle from the raw deployment table
# (combined_deployments_all.csv, feature_type) by longitude, latitude (5 dp) and year -- the camera cache carries only
# integer-coded project/deployment ids, and coordinates + year match every cached deployment. Levels:
#   trail_road     any value containing "trail" or "road", any case (incl. combinations such as "water source, road dirt")
#   none           "none" / "None"
#   unknown_other  everything else (Other, water source, burrow, culvert, fruiting tree, nest site, carcass, blank)
# Several raw deployments can share coordinates and year; if they disagree on level the deployment is unknown_other.
# The raw-value -> level mapping and the per-level counts are written next to the run dir (FEATURE_MAP_<sp>.csv).
FEATURE <- Sys.getenv("FEATURE", "1") == "1"
DEPS <- file.path(R4, "combined_deployments_v4.csv")
feat_level <- function(v) { stopifnot(all(v %in% c("trail_or_road", "none", "unknown_other")))
  ifelse(v == "trail_or_road", "trail_road", v) }
feature_for_bundle <- function(b, sp, out_dir) {
  d <- read.csv(DEPS, stringsAsFactors = FALSE)
  d$lvl <- feat_level(d$feature_class); d$key <- paste(round(d$longitude, 5), round(d$latitude, 5), d$year)
  oc <- b$real_data$occ.covs; k <- paste(round(oc$longitude, 5), round(oc$latitude, 5), oc$year)
  hit <- d[d$key %in% k, ]
  if (!all(k %in% hit$key)) stop(sp, ": ", sum(!k %in% hit$key), " deployments have no coordinate+year match in ", DEPS)
  per <- tapply(hit$lvl, hit$key, function(z) if (length(unique(z)) == 1) z[1] else "conflict")
  f <- unname(per[k]); n_conf <- sum(f == "conflict"); f[f == "conflict"] <- "unknown_other"
  map <- aggregate(list(raw_rows = hit$lvl), by = list(raw_value = hit$feature_class, level = hit$lvl), FUN = length)
  map <- map[order(map$level, -map$raw_rows), ]
  write.csv(map, file.path(out_dir, paste0("FEATURE_MAP_", sp, ".csv")), row.names = FALSE)
  cnt <- table(factor(f, levels = c("trail_road", "none", "unknown_other")))
  writeLines(c(sprintf("%s feature type, %d deployments: trail_road %d, none %d, unknown_other %d (of which %d coordinate+year conflicts)",
                       sp, length(f), cnt[["trail_road"]], cnt[["none"]], cnt[["unknown_other"]], n_conf)),
             file.path(out_dir, paste0("FEATURE_COUNTS_", sp, ".txt")))
  cat(sp, "feature type:", paste(names(cnt), cnt, collapse = ", "), " conflicts:", n_conf, "\n")
  list(tr = as.numeric(f == "trail_road"), unk = as.numeric(f == "unknown_other"), counts = cnt, conflicts = n_conf)
}
# ---- BAIT (Roland 2026-12-02): drop baited deployments. Bait status per raw deployment from bait_table.R
# (deployment_bait_20261202.csv: WI bait_type joined on project + deployment name, else coordinates 3 dp + year; Snapshot
# USA and non-WI deployments unbaited). Bundle deployments are matched to raw deployments by coordinates (5 dp) + year,
# as for feature type; baited if any matched raw deployment is baited. In the 2021-2025 window NO deployment is baited,
# so this is a guard: it reports the count and STOPS if any appears (site subsetting of a bundle is not implemented).
BAIT_CSV <- Sys.getenv("BAIT_CSV", file.path(R3, "deployment_bait_20261202.csv"))
bait_check <- function(b, sp, out_dir) {
  bt <- read.csv(BAIT_CSV, stringsAsFactors = FALSE); bt$key <- paste(round(bt$longitude, 5), round(bt$latitude, 5), bt$year)
  oc <- b$real_data$occ.covs; k <- paste(round(oc$longitude, 5), round(oc$latitude, 5), oc$year)
  baited_keys <- unique(bt$key[bt$bait != "unbaited"]); n <- sum(k %in% baited_keys)
  n_alt <- sum(k %in% unique(bt$key[bt$bait_if_no_snapshot_rule != "unbaited"]))
  writeLines(sprintf("%s bait: %d of %d deployments baited (dropped); %d would be without the Snapshot USA protocol rule",
                     sp, n, length(k), n_alt), file.path(out_dir, paste0("BAIT_COUNTS_", sp, ".txt")))
  cat(sp, "bait: baited deployments", n, " (without Snapshot rule:", n_alt, ")\n")
  if (n > 0) stop(sp, ": ", n, " baited deployments -- bundle site subsetting not implemented; stop and implement")
  n
}

# ---- CENTRING (Roland 2026-12-02): keep the current C, except species with a v3 fit use its ridge slope ----------
C_V3 <- file.path(R3, "C_v3_ridge.csv")

rebuild_cells_by_year <- function(eff) {
  idx <- lapply(seq_len(ncol(eff)), function(t) which(eff[, t] > 0))
  m <- matrix(NA, max(lengths(idx)), ncol(eff))
  for (t in seq_along(idx)) if (length(idx[[t]])) m[seq_along(idx[[t]]), t] <- idx[[t]]
  list(n = lengths(idx), m = m)
}

BTAG <- Sys.getenv("BTAG", "v4"); MASK <- Sys.getenv("MASK", "v4u")
for (sp in commandArgs(TRUE)) {
  src <- file.path(R4, "bundles", paste0(sp, "_", BTAG, "_v3_win5"), paste0("input_data_", sp, "_", MASK, ".RDS"))
  if (!file.exists(src)) stop("no v3 bundle for ", sp, ": ", src)
  if (file.exists(file.path(dirname(src), "BUNDLE_REVIEW_REQUIRED"))) stop(sp, ": bundle carries BUNDLE_REVIEW_REQUIRED")
  b0 <- readRDS(src)
  stopifnot(identical(b0$covset, "v3")); assert_shared_scales(b0)
  crun <- Cw$run[grepl(paste0("^", sp, "_v2u_national_scalar_win5_ctr"), Cw$run)]
  stopifnot(length(crun) == 1); C <- as.numeric(Cw$C[Cw$run == crun]); stopifnot(is.finite(C))
  if (file.exists(C_V3)) { cv <- read.csv(C_V3, stringsAsFactors = FALSE)
    if (sp %in% cv$species) { C <- cv$C_v3[cv$species == sp]; crun <- paste0("v3 ridge slope of ", cv$run[cv$species == sp], " (C_v3_ridge.csv)") } }
  stopifnot(is.finite(C))
  FT <- if (FEATURE) feature_for_bundle(b0, sp, RUN_ROOT) else NULL
  NB <- "none in v4 (removed upstream, raw_cam_data_v4/qc_filter_log.csv)"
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
    tok <- paste0(sp, "_", BTAG, "_v3_win5_", v); dst <- file.path(RUN_ROOT, tok)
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
    cl$use_feature <- FEATURE
    if (FEATURE) { cl$feat_tr <- FT$tr; cl$feat_unk <- FT$unk; stopifnot(length(FT$tr) == cl$nsite) }
    il <- b$inits_list
    il$occ_beta <- rep(0, cl$numOccCovars)
    il$theta0c <- il$theta0 + il$theta1 * C; il$theta0 <- NULL
    if (v == "c") { il$inat_b1 <- 0; il$inat_b2 <- 0 }
    if (FEATURE) il$feat_beta <- c(0, 0)
    # 2026-11-26: the bundle inits carry no sigma_year_beta / sigma_year_var, so the initial logProb was NA in every
    # smoke test (HPC/ dirs, round 1). Start both hyper-SDs at 1 (inside their dunif(0, 2) priors), as the sims do.
    for (nm in c("sigma_year_beta", "sigma_year_var")) if (is.null(il[[nm]]) || anyNA(il[[nm]])) il[[nm]] <- 1
    for (nm in c("year_beta", "year_var")) if (is.null(il[[nm]]) || anyNA(il[[nm]])) il[[nm]] <- 0
    b$constants_list <- cl; b$inits_list <- il
    b$occ_cov_names <- colnames(cl$occ_covars)
    b$v3_version <- v; b$campaign_exclusion <- excl_note
    b$pilot_note <- sprintf("v4 pilot (camera record v4, bundle tag %s) %s, version %s, built %s from %s; C_ctr %.10g (%s)", BTAG, sp, v, format(Sys.time()), src, C, crun)
    assert_shared_scales(b)
    stopifnot(length(cl$occ_beta_sd) == cl$numOccCovars, length(il$occ_beta) == cl$numOccCovars,
              identical(colnames(cl$occ_covars), dimnames(cl$xdat_inat)[[2]]))
    dir.create(dst, recursive = TRUE)
    saveRDS(b, file.path(dst, paste0("input_data_", tok, ".RDS")))
    file.copy(files, dst)
    writeLines(c(b$pilot_note, paste("occ_covars:", paste(colnames(cl$occ_covars), collapse = ", ")),
                 paste("occ_beta prior sd:", paste(cl$occ_beta_sd, collapse = ", ")),
                 paste("use_inat_pop_bias:", cl$use_inat_pop_bias, " inat_on:", cl$inat_on), paste("campaign:", excl_note),
                 paste("baited deployments dropped:", NB),
                 paste("use_feature:", FEATURE, if (FEATURE) paste("levels", paste(names(FT$counts), FT$counts, collapse = ", "), "conflicts", FT$conflicts) else "")),
               file.path(dst, "V3_README.txt"))
    cat("built", dst, "\n")
  }
}
