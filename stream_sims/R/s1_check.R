#!/usr/bin/env Rscript
# s1_check.R -- recomputes every number quoted in the Stage 1 report from the result tables, and stops on a mismatch.
suppressPackageStartupMessages({ library(data.table); library(sf) })
SS <- "/Users/rwkays/claude_code/data_integration_arielle/stream_sims_wt/stream_sims"; F <- file.path(SS, "footprints")
ok <- function(label, got, want, tol = 0.5) {
  pass <- isTRUE(all(abs(got - want) <= tol)); cat(sprintf("%-4s %-62s got %s  reported %s\n", if (pass) "OK" else "FAIL", label,
       paste(round(got, 3), collapse = "/"), paste(want, collapse = "/"))); if (!pass) assign("NFAIL", NFAIL + 1, .GlobalEnv) }
NFAIL <- 0

## lower 48
u <- fread(file.path(F, "l48/l48_cell50_units.csv")); ok("L48 grid50 cells", nrow(u), 3322)
us <- fread(file.path(F, "l48/l48_units_by_species.csv"))
ok("Tier A cells coyote/deer/squirrel/bobcat/fisher", us$tierA_cells, c(3305, 2860, 1710, 3184, 445))
ok("Tier B cell100 same order", us$tierB_cell100, c(888, 786, 496, 869, 144))
ok("Tier C Level II units same order", us$tierC_l2_units, c(21, 20, 17, 21, 13))
ok("fisher Level II units with >=10 cells", us[species == "fisher", tierC_units_ge10cells], 6)
cy <- fread(file.path(F, "l48/l48_cam_by_year.csv"))[src == "fleet+wi_open"]
ok("L48 camera sites 2016 / 2025 (all)", cy[year %in% c(2016, 2025), sites], c(2665, 16854))
ok("L48 camera cells 2016 / 2025 (all)", cy[year %in% c(2016, 2025), cells], c(200, 859))
cp <- fread(file.path(F, "l48/l48_cam_by_year.csv"))[src == "fleet+wi_open_public"]; ok("L48 public camera sites 2016 / 2025", cp[year %in% c(2016, 2025), sites], c(2577, 10012))
ss <- fread(file.path(F, "l48/l48_snapshot_sites_by_year.csv")); ok("Snapshot USA mean annual sites 2019-2025", mean(ss$sites_anchor), 2099)
ie <- fread(file.path(F, "l48/l48_inat_effort_cell_year.csv"))[, .(e = sum(effort, na.rm = TRUE)), by = year]
ok("L48 all-mammal iNat records 2016 / 2025", ie[year %in% c(2016, 2025), e], c(23518, 304573))
sf_ <- fread(file.path(F, "l48/l48_species_footprint_by_year.csv"))
ok("fisher iNat records per yr (2016-2025 mean)", sf_[species == "fisher", mean(inat_records)], 147)
ok("fisher camera cells per yr (all deployments)", sf_[species == "fisher", mean(cam_cells, na.rm = TRUE)], 93)

## Atlantic Forest
g <- st_read(file.path(F, "af/af_grid50.gpkg"), quiet = TRUE); ok("AF grid cells", nrow(g), 461)
ac <- fread(file.path(F, "af/af_cam_by_year.csv"))
ok("AF valid deployments, all years", sum(ac$deployments), 6836)
ok("AF embargoed share of valid deployments", sum(ac$deployments_embargoed) / sum(ac$deployments), 0.773, 0.005)
ok("AF deployments/yr 2016-2025 mean", ac[year %in% 2016:2025, mean(deployments)], 566)
ok("AF occupied cells 2025", ac[year == 2025, cells_occupied], 76)
ok("AF non-embargoed deployments 2024 / 2025", ac[year %in% 2024:2025, deployments - deployments_embargoed], c(246, 372))
ai <- fread(file.path(F, "af/af_inat_by_year.csv"))
ok("AF iNat mammal records 2016 / 2024 / 2025", ai[year %in% c(2016, 2024, 2025), records_all_mammals], c(671, 7593, 487))
pk <- fread(file.path(F, "af/af_species_picks.csv"))
ok("AF pick camera deployments fox/peccary/squirrel/puma/jaguar", pk$pick_cam_deps, c(727, 1280, 477, 1252, 254))
bs <- fread(file.path(F, "af/af_brazilian_squirrel_camera.csv")); ok("Brazilian squirrel deployments / cells / detection days", unlist(bs[, .(deps_detecting, cells_detecting, detection_days)]), c(477, 48, 1411))
bl <- fread(file.path(F, "af/af_brazilian_squirrel_by_wi_label.csv")); ok("WI labels G. brasiliensis / S. aestuans deployments", bl$deps, c(429, 54))
hw <- fread(file.path(F, "af/af_cam_species.csv"))[sp == "Alouatta guariba"]; ok("howler camera deployments (replaced)", hw$deps_detecting, 7)
ok("AF pick iNat records same order", pk$pick_inat_records, c(582, 100, 1842, 266, 21))

## borrowed
bd <- fread(file.path(F, "borrowed/borrowed_footprint_densities.csv"))
pick <- function(s, r) bd[stream == s & region == r]
ok("BirdWeather active stations L48 / per 50 km cell", unlist(pick("BirdWeather fixed, detection in last 12 mo", "L48")[, .(n_sites, sites_per_50km_cell)]), c(10872, 3.47), 0.01)
hv <- fread(file.path(F, "borrowed/harvest_footprint_summary_by_species.csv"))
ok("harvest states reporting by county bob/coy/squ/fis/deer", hv$states_county, c(13, 4, 0, 2, 23))

## fit counts
fc <- fread(file.path(SS, "design/fit_counts_by_species.csv"))
ok("fit total L48 / AF", fc[, sum(total), by = region]$V1, c(91500, 55400))   # eDNA dropped 2026-11-30 (was 124000, 75900)
ok("grand total incl. validation + pilot", sum(fc$total) + 541 + 300, 147741)   # was 200841 with eDNA
cat(if (NFAIL) sprintf("\n%d FAIL\n", NFAIL) else "\nall checks pass\n"); if (NFAIL) quit(status = 1)
