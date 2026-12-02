#!/usr/bin/env Rscript
# =============================================================================
# coyote_repeat_sites.R -- model-free repeat-site check (Roland 2026-12-02). Camera deployments 2021-2025 of the coyote
# camera cache (the same 14,200 deployments the v3 pilot fitted), restricted to locations sampled in >= 2 of those years:
#   (A) site = identical coordinates (longitude, latitude to 5 dp);
#   (B) site = array = project + subproject (the cache's integer codes, consistent within the cache).
# Model (glmmTMB; lme4 PIRLS fails here): (detected ~ year + offset(log(nights)) + (1 | site), binomial(cloglog)), detected = coyote detected in
#   any occasion of the deployment; nights = survey_nights of the raw deployment (combined_deployments_all.csv, joined
#   by coordinates + year; if several raw deployments share coordinates + year, their mean -- flagged).
#   With cloglog and the log(nights) offset, exp(year coef) is the yearly multiplier of the nightly detection rate;
#   reported as 100 * (exp(b) - 1) %/yr with a Wald 95% interval.
# Usage: Rscript coyote_repeat_sites.R <coyote_4SPO.RDS> <combined_deployments_all.csv> <out dir (must not exist)>
# =============================================================================
suppressMessages({ library(data.table); library(glmmTMB) })
a <- commandArgs(TRUE); OD <- a[3]; if (file.exists(OD)) stop("exists, refusing to reuse: ", OD); dir.create(OD, recursive = TRUE)
x <- readRDS(a[1]); oc <- as.data.table(x$occ.covs); y <- x$y
dep <- data.table(lon = oc$longitude, lat = oc$latitude, year = oc$year, project = oc$project_id, subproject = oc$subproject_name,
                  occasions = rowSums(!is.na(y)), detected = as.integer(rowSums(y > 0, na.rm = TRUE) > 0))
dep <- dep[year %in% 2021:2025]; cat("coyote deployments 2021-2025:", nrow(dep), "\n"); stopifnot(nrow(dep) == 14200)
d <- fread(a[2]); d[, key := paste(round(longitude, 5), round(latitude, 5), year)]
d[, start_yday := as.integer(format(as.Date(substr(start_date, 1, 10)), "%j"))]; d[, rid := .I]
# Several raw deployments can share coordinates + year (repeat seasons). Disambiguate by start date: the scaled yday of
# the first occasion maps linearly to the raw start day; the map is fitted on deployments with a unique key, then each
# ambiguous deployment takes the unused raw deployment in its key with the nearest start day (flagged if > 7 days off).
dep[, key := paste(round(lon, 5), round(lat, 5), year)]; dep[, ys1 := x$det.covs$yday_scaled[which(x$occ.covs$year %in% 2021:2025), 1]]
nk <- d[, .N, by = key]; uk <- nk[N == 1, key]
cal <- merge(dep[key %in% uk & !duplicated(key) & !key %in% dep[duplicated(key), key]], d[key %in% uk, .(key, start_yday)], by = "key")
fm <- lm(start_yday ~ ys1, data = cal); cat(sprintf("start-day map: R^2 %.4f, residual SD %.2f days (n %d)\n", summary(fm)$r.squared, sigma(fm), nrow(cal)))
dep[, pred_start := predict(fm, newdata = dep)]; dep[, rid := NA_integer_]; dep[, day_off := NA_real_]
for (k in unique(dep$key)) {
  ii <- which(dep$key == k); cand <- d[key == k]
  if (nrow(cand) == 1 && length(ii) == 1) { dep$rid[ii] <- cand$rid; dep$day_off[ii] <- abs(cand$start_yday - dep$pred_start[ii]); next }
  used <- integer(0)
  for (i in ii[order(dep$pred_start[ii])]) { cc <- cand[!rid %in% used]; if (!nrow(cc)) break
    j <- which.min(abs(cc$start_yday - dep$pred_start[i])); dep$rid[i] <- cc$rid[j]; dep$day_off[i] <- abs(cc$start_yday[j] - dep$pred_start[i]); used <- c(used, cc$rid[j]) }
}
stopifnot(!anyNA(dep$rid)); dep[, nights := d$survey_nights[rid]]
cat("deployments with >1 raw candidate:", dep[key %in% nk[N > 1, key], .N], "; matched > 7 days off:", dep[day_off > 7, .N], "\n")
dep <- dep[nights > 0]
fmt <- function(e, se) sprintf("%+.2f [%+.2f, %+.2f]", 100 * (exp(e) - 1), 100 * (exp(e - 1.96 * se) - 1), 100 * (exp(e + 1.96 * se) - 1))
fit_set <- function(label, site) {
  dd <- copy(dep)[, site := site]; ny <- dd[, .(ny = uniqueN(year)), by = site]; dd <- dd[site %in% ny[ny >= 2, site]]
  dd[, yr := year - 2023]
  # lme4's PIRLS fails on this cloglog + offset model (step-halvings); glmmTMB fits the same likelihood by Laplace.
  m <- glmmTMB(detected ~ yr + offset(log(nights)) + (1 | site), data = dd, family = binomial(link = "cloglog"))
  b <- fixef(m)$cond[["yr"]]; se <- sqrt(vcov(m)$cond["yr", "yr"]); note <- if (isTRUE(m$sdr$pdHess)) "" else "Hessian not positive definite"
  sd_site <- sqrt(VarCorr(m)$cond$site[1])
  # cross-check (glmmTMB warns of a TMB build mismatch on this laptop): conditional fit with site FIXED effects
  gf <- glm(detected ~ yr + factor(site) + offset(log(nights)), data = dd, family = binomial(link = "cloglog"))
  bf <- coef(gf)[["yr"]]; sef <- sqrt(vcov(gf)["yr", "yr"])
  by_year <- dd[, .(deployments = .N, detecting = sum(detected), nights = sum(nights)), keyby = year]
  cat("\n==", label, "\n"); print(by_year)
  data.table(set = label, sites = uniqueN(dd$site), deployments = nrow(dd), detecting_deployments = sum(dd$detected),
             years_per_site_median = median(dd[, uniqueN(year), by = site]$V1), trend_pct_yr = fmt(b, se), fixed_site_check = fmt(bf, sef),
             est = b, se = se, site_sd = sd_site, note = note)
}
dep[, coord_site := paste(round(lon, 5), round(lat, 5))]
dep[, array_site := paste(project, subproject)]
# Subproject names usually carry the year ("Forest_cibola_25", "..._2022"), so arrays almost never repeat across years.
# B2 (my construction, labelled): raw project + subproject name with a trailing year token removed (_21.._25, 2021..2025).
dep[, raw_proj := d$project_id[rid]]; dep[, raw_sub := d$subproject_name[rid]]
strip_year <- function(z) trimws(gsub("[ _-]*(20)?2[1-5]$", "", gsub("[ _-]*(20)?2[1-5][ _-]*$", "", z)))
dep[, array_site2 := paste(raw_proj, strip_year(raw_sub))]
res <- rbind(fit_set("A identical coordinates", dep$coord_site), fit_set("B array (project + subproject)", dep$array_site),
             fit_set("B2 array, year suffix stripped from subproject name", dep$array_site2), fill = TRUE)
# Each Snapshot USA year is a separate WI project (2003286 2021 ... 2010105 2025) and the 2024-25 subproject names carry
# a "ST_Habitat_Setting_" prefix, so B and B2 cannot link an array across years. B3 (my construction, labelled): arrays
# matched ACROSS projects by normalised subproject name -- drop the state/habitat/setting prefix and the year suffix,
# lowercase, keep letters and digits only (e.g. "CA_Desert_Wild_JoshuaTree_25" and "Joshua Tree" -> "joshuatree").
norm_sub <- function(z) { z <- strip_year(z)
  z <- sub("^[A-Z]{2}_(Forest|Desert|Grassland|Wetland|Shrubland|Agriculture|Urban|Tundra|Other)[A-Za-z]*_(Urban|Suburban|Rural|Wild)_", "", z)
  gsub("[^a-z0-9]", "", tolower(z)) }
dep[, array_site3 := norm_sub(raw_sub)]
res <- rbind(res, fit_set("B3 array, normalised subproject name matched across projects", dep$array_site3), fill = TRUE)
fwrite(unique(dep[, .(raw_proj, raw_sub, array_site2, array_site3)]), file.path(OD, "array_name_map.csv"))
cat("B3 arrays spanning >= 2 years:", dep[, uniqueN(year), by = array_site3][V1 >= 2, .N], "of", uniqueN(dep$array_site3), "\n")
print(dep[array_site3 %in% dep[, uniqueN(year), by = array_site3][V1 >= 2, array_site3], .(years = paste(sort(unique(year)), collapse = ","), names = paste(unique(raw_sub), collapse = " | ")), by = array_site3][1:25])
res[, compare := "camera-only v3 c-covariates +2.50 [-0.23, +5.43]; joint version c +7.65 [+4.71, +10.64]"]
print(res); fwrite(res, file.path(OD, "coyote_repeat_sites.csv"))
cat("arrays spanning >= 2 years: B", dep[, uniqueN(year), by = array_site][V1 >= 2, .N], "of", uniqueN(dep$array_site), "; B2", dep[, uniqueN(year), by = array_site2][V1 >= 2, .N], "of", uniqueN(dep$array_site2), "\n")
