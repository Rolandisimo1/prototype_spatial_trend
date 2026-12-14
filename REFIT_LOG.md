# REFIT_LOG — covariate update v3 (pilot only)

Branch `refit-covariates-v3`, created 2026-11-25 from `main` at 55600a9.
Working-tree changes already uncommitted on main (deck, figures) are not part of this branch's commits.

## 2026-11-25 — state before starting

- The camera-anchored regional grid (arrays 2069261/2069262/2069263, 240 tasks, 720 fits) had COMPLETED, with 0 failures.
  - All 720 rows were pulled to `sim_results/camanch_out_900w5/` (2.9 MB).
- Under Roland's 11/24 rule ("release the 179 after the grid tasks are running"), I released the 179 held win5 fleet chains by hand with `scontrol release`, at about 2026-11-25 14:00.
  - This happened BEFORE the queue-cleanup instruction arrived.
  - Five rock squirrel chains (1907375–1907379) started within minutes of the release.

## Addition 1 — queue cleanup (awaiting Roland's confirmation, nothing cancelled)

`squeue -u rwkays` showed 191 jobs.
- Every one has working directory `/share/rwkays/rwkays/ctr_fleet` and script `ctr_fleet/run_ctr_sbatch.sh`.
- No job matches the simulation rules: no `~/isdm/sim_*`, no `isdm_sim_codebase/`, no `01*_run_*_sbatch.sh`, no `tier1_*`, no `*sim*`.
- Simulation group: EMPTY.
- Unclassifiable: none.

| Run | State | Jobs | Job IDs | Run time | Working dir |
|---|---|---|---|---|---|
| white-tailed_deer win5_early_ctr | RUNNING | 12 | 2049557–2049568 | 1-03:22 | ctr_fleet |
| rock_squirrel win5_ctr | RUNNING | 5 | 1907375–1907379 | 0:59 | ctr_fleet |
| rock_squirrel win5_ctr | PENDING | 7 | 1907380–1907386 | – | ctr_fleet |
| american_badger, american_black_bear (11), bobcat_excl, eastern_fox_squirrel, golden_mantled_ground_squirrel, north_american_porcupine, pronghorn, puma, red_fox_excl, red_squirrel, snowshoe_hare, striped_skunk, western_gray_squirrel, white-tailed_antelope_squirrel (all win5_ctr) | PENDING | 167 | 1907087–1907497 | – | ctr_fleet |

Raw listing: scratchpad `squeue_20261125.txt` (191 rows).

### Cleanup done 2026-11-25

- Roland approved cancelling all 191 ctr_fleet jobs, including the deer early-window chains 2049557–2049568 ("They run on the pre-fix code and will be redone after the refit").
- Ran `scancel` on the 191 IDs; afterwards `squeue -u rwkays` is empty.
- There were no simulation jobs to keep: the camanch grid had already completed.
- The cancelled ID list is saved on Hazel at `ctr_fleet/cancelled_20261125.txt`.
- No output files were deleted.
- Stopped the local failure watcher (brzcvk8d6), so the cancellations do not raise false failure alerts.

## Addition 2 — new raster

- The raster is at `/share/rwkays/rwkays/covariates_v3/covariates_5km_epsg5070.tif`; md5 c9762af5f0c28ab806c164139c8bbd5d matches the laptop copy.
- Header read on the laptop (terra):
  - 630 rows x 1180 cols x 14 layers, resolution 5000 m, EPSG:5070.
  - Extent x -2925000 to 2975000, y 110000 to 3260000; origin (0, 0).
  - in_l48: 317,680 cells = 1, 425,720 cells = 0.

## Follow-up 2, Part A — simulation audit (findings; no code changed yet)

### Year scale: the bug IS present in the simulation path

- **Tier 1** (`sim_helpers_tier1.R::build_tier1_constants`):
  - `year_occ = scale(site_cal_year)` uses the mean and SD over camera site-years.
  - `year_vals = cl$year_vals` is the real bobcat bundle's 18-year calendar z-score, with step about 0.187.
  - The two constants differ. The truth is then set per stream (`year_beta = log(1+r)/s_occ`, `total_var_beta = log(1+r)/s_vals`), so the "true" year_var is nonzero by construction: it is a pure units correction.
- **Camera-anchored grid** (`01l_run_camanch_regional.R::cut_inat_window`):
  - `year_vals = scale(keep_years)` uses the sample SD of 5 calendar years, 1.58, giving s_vals = 0.632.
  - `year_occ` is still `scale(site_cal_year)`, the SD over balanced site-years, 1.41, giving s_occ = 0.707.
  - The grid draws a regional truth as one coefficient shared by both streams. For the same region, the iNat stream therefore saw 0.632/0.707 = 0.89 of the camera stream's change per calendar year.
  - The fit uses the same constants, so the recovery numbers are internally consistent. But the data-generating process is not "both streams see the same population change".
  - This explains the 0.3–0.7 percentage-point stream gap seen in REAL smoke rows.
  - Under Part C this triggers a full rerun of the grid.
- `00z_make_synthetic_inputs.R` (synthetic smoke inputs): `year_occ` is drawn from `year_vals` itself, so it is already on one scale. Only used for smoke tests.

### Covariates: the simulations use REAL covariates at real sites/cells

- `00_prep_sim_inputs.R` reads the real bobcat full-record bundle (`HPC/bobcat/input_data_bobcat.RDS`).
- Tier 1 and the camanch grid take `occ_covars` and `xdat_inat` (the old 10-name KEEP list including soil_clay/silt/sand, Human_pop and NDVI_mean) from it, at real bobcat camera sites and iNat sub-cells.
- So, per Part A, the simulation inputs must be rebuilt from the v3 raster with the v3 set and Step 3 scaling.
  - This depends on the Step 2–3 builder.
  - Plan: build a v3 bobcat bundle with the same v3 prep (a bundle, not a fit) and re-run `00_prep_sim_inputs.R` against it, writing to a new file.

### Consequence for sequencing

1. Step 0 (Hazel helpers), then commit.
2. Steps 1–3 (grid check, v3 covariate builder).
3. Rebuild the v3 sim inputs (bobcat).
4. Apply the year-scale fix in `sim_helpers_tier1.R` and `01l`, and call `assert_shared_scales()` on each simulated bundle.
5. Run the Tier 1 smoke rows and the SMALL smoke, then reset memory and walltime from them.
6. Launch Tier 1 (RW, VOL, SMALL), the camanch full rerun, and the 20k-iteration camanch convergence reruns. Each goes in a new output directory.

Nothing is launched before Roland sees this audit.

Note: follow-up 2 refers to "the year-scale check in the camera-anchored grid (my previous message)". No such message was received; this audit covers that check.

## Step 0 — bug fixes (2026-11-26)

The fleet bundles are built by `~/isdm/fleet_v2u/run_fleet_prep.R`, which sources `~/isdm/v2_prep/{prep_data_for_spoccupancy,pipeline_helper,integration_helper_v2}.R`. Chains run with the centred runner `ctr_fleet/HPC_run_model_single_ctr.R`: 12 chains of 150,000 samples after 10,000 burn-in.

So that every earlier bundle and fit stays reproducible, the fixes are NEW files written beside the originals; no existing file is edited.
- The originals are mirrored, unchanged, in `refit_v3/orig/`.
- The new files are deployed to `~/isdm/v2_prep/`.

| File (repo `refit_v3/` → Hazel) | What changed |
|---|---|
| `integration_helper_v3.R` → `~/isdm/v2_prep/` | Fork of `integration_helper_v2.R` plus the centring functions. See the list below the table. |
| `run_fleet_prep_v3.R` → `~/isdm/v2_prep/` | Fork of `run_fleet_prep.R`. See the list below the table. |
| `model_code_v3_national_scalar_ctr.R` → `~/isdm/v2_prep/` | Fork of the centred production model block. See the list below the table. |

**`integration_helper_v3.R`:**
- Soil is dropped from the covariate vectors.
- The soil exclusion in `make_inat_xdat` (old line 207) is removed. That exclusion left soil UNSCALED on the iNat side while the camera side was z-scored: a second shared-coefficient scale bug in the current fleet, although `make_reduced_input_v2.R` had already dropped soil_sand.
- The land-mask layer changes from soil_clay to elevation (same brick, static).
- The soil-built grid50 recipe functions `prep_inat_data_grid*` are removed. They are never called by the fleet prep and remain in v2.
- `make_inat_xdat` returns the scaling constants it applied.
- New `assert_shared_scales()`.
- Every `calcIntensity_*` takes `pop_term`, used in Step 5.

**`run_fleet_prep_v3.R`:**
- Year scaling uses ONE centre and SD from the window's calendar years, for both `year_vals` and `year_occ`. The old code z-scored `year_occ` over deployment rows.
- KEEP list without soil.
- `hasSVC` removed from the constants.
- The `$scales` record covers the year, every occ_covars/xdat_inat column, MWMT and MCMT.
- `assert_shared_scales()` runs before the bundle is written.
- OUT_DIR is mandatory and must be empty or new.

**`model_code_v3_national_scalar_ctr.R`:**
- One flag, `has_SVC`.
- The Step 5 population term behind `use_inat_pop_bias`.
- Step 6 priors, via the constant vector `occ_beta_sd` and the inat_b1/inat_b2 priors.
- `inat_on` for the camera-only reference.

What `assert_shared_scales()` checks:
- Every term has a camera and an iNat (centre, SD) pair, and the two pairs are identical.
- occ_covars and xdat_inat have the same column names in the same order.
- Derived columns are built only from registered terms.
- `year_occ` and `year_vals` map back to whole calendar years with the registered constants.

The fleet's current units mismatch, for the record: in a 5-year window, deployment-row SD is about 1.41 years against calendar-year SD 1.58, so one calendar year was 0.707 camera units against 0.632 iNat units.

## Step 1 — grid check: PASS (job 2110240, 2026-11-26)

| Raster | CRS | Res (m) | x range | y range | cols x rows |
|---|---|---|---|---|---|
| covar_raster_brick.tif | EPSG:5070 | 5000 | -2925000 to 2950000 | 150000 to 3260000 | 1175 x 622 (25 layers) |
| covariates_5km_epsg5070.tif (v3) | EPSG:5070 | 5000 | -2925000 to 2975000 | 110000 to 3260000 | 1180 x 630 (14 layers) |
| grid50.tif | EPSG:5070 | 50000 | -2925000 to 2975000 | 110000 to 3260000 | 118 x 63 |
| grid100.tif | EPSG:5070 | 100000 | -2925000 to 2975000 | 60000 to 3260000 | 59 x 32 |

- **Brick vs v3:** same CRS, both at 5 km, on the same 5000 m lattice.
  - The brick's top-left corner equals the v3 corner. The brick is 5 columns and 8 rows smaller.
  - All 323,486 non-NA brick cells fall inside the v3 extent, and their cell centres coincide with v3 cell centres (maximum offset 0 m).
- **grid50:** identical in geometry to aggregate(brick, 10).
  - Its cell IDs are reproduced exactly by the `prep_inat_data_grid` recipe: 3,364 non-NA cells.
- **grid100:** identical in geometry to aggregate(brick, 20).
- **Flag for Step 2:** 5,859 non-NA brick cells (1.8%) fall on in_l48 = 0, at borders and coasts. The iNat sub-cell geometry is the set of brick land cells, so the in_l48 stop rule can trigger. Counts per species are reported by the bundle builds.

## Steps 2–4 — v3 covariate builder and pilot bundles

**Code:** `integration_helper_v3.R` (`v3_*` functions) and `run_fleet_prep_v3.R` (`COVSET=v3`, the default; `COVSET=legacy` is the Step 0 path).
- **Camera:** each deployment takes the v3 values of the 5 km cell containing its longitude/latitude. The build stops if any deployment lies on in_l48 = 0.
- **iNat sub-cells:**
  - The sub-cells are the brick land cells (elevation non-NA) in the species' active cell50s, assigned to cell50 by mode resample, as in make_inat_xdat.
  - The annual-NDVI requirement is dropped, because NDVI is no longer a covariate.
  - Values are looked up in the v3 raster at the coinciding cell.
  - The build stops if any sub-cell lies on in_l48 = 0, or if any active cell50 is left without a sub-cell.
- **Step 3, in order:**
  1. Transform.
  2. Clamp the iNat values to the camera 1–99% range, per covariate. This covers MWMT, MCMT and forest_total too.
  3. Standardise with one camera-site mean and SD, applied to both streams. The camera sites are the deployment rows inside the window.
  4. Build the derived columns from the z-scores: `log_pop_sq = (z - mean_cam z)^2`, `water_x_cwd`, `forest_x_mwmt`.
  5. Register everything in `$scales`, then run `assert_shared_scales()`.
- **Covariate structure:**
  - Covariates are static: every iNat year layer is identical.
  - MWMT and MCMT stay in their SVC fields; the 13 occ_covars follow the spec order.
- **Step 5 inputs:** `pop50` and `pop50_sq` are stored in the constants, with `use_inat_pop_bias = FALSE` as the default. `occ_beta_sd` is 1 for log_pop_sq, water_x_cwd and forest_x_mwmt, and 5 otherwise.
- **Tests:**
  - `test_assert_shared_scales.R`: the assertion passes a correct bundle.
  - It catches each failure case: a different iNat SD; year_occ z-scored over deployment rows (the old bug); an unregistered MWMT; reordered columns.

**Bundle jobs** (`refit_v3/v3_bundle_sbatch.sh`, 24G/6h on long), one per pilot species: 2110272 white-tailed deer, 2110273 coyote, 2110274 moose, 2110275 eastern chipmunk.
- **Inputs:** the same union iNat grid, union camera cache and union pins as the fitted win5 bundles, with window 2021–2025.
- **Outputs:**
  - `/share/rwkays/rwkays/refit_v3/bundles/<sp>_v2u_v3_win5/`;
  - cell maps in `refit_v3/cellmaps/`;
  - `refit_v3/diagnostics/collinearity_<sp>.csv` (Step 4).

## Bundle builds 2110272–2110275: all STOPPED on the in_l48 rule; diagnosis runs 2110437–2110440

On the first pass, every build stopped at the first in_l48 check it met. The diagnose-only runs (`V3_DIAG_ONLY=1`, throwaway dirs under `refit_v3/diag_runs/`) report both streams:

| Species (win5 2021–2025) | Camera deployments on in_l48 = 0 | iNat sub-cells on in_l48 = 0 |
|---|---|---|
| white-tailed deer | 15 of 12,152, in 3 cells (e.g. Inwood Hill, Manhattan −73.926/40.876) | 7,878 of 274,882 (2.9%), in 319 cell50s |
| coyote | 22 of 14,200, in 5 cells (Manhattan; Elkhorn Slough, CA −121.758/36.708) | 8,167 of 318,361 (2.6%), in 345 cell50s |
| moose | 0 | 3,792 of 51,806 (7.3%), in 89 cell50s |
| eastern chipmunk | 13, in 1 cell (Manhattan), from the first pass | diagnosis run pending |

**Roland 2026-11-26:**
- iNat sub-cells that are land in Ben's brick are KEPT even when in_l48 = 0. Report the sub-cells and records per species.
- Land cells in Canada and Mexico carry real values in every band except pa_strict (US-only, so 0 there); only ocean pixels hold 0.
- Cameras on in_l48 = 0 still stop the build.
- Implemented:
  - `v3_inat_subcells()` keeps these sub-cells and writes `bundle$v3$in_l48_report`: sub-cells; cell50s touched; records in the touched cell50s, raw and weighted by sub-cell share; sub-cells with all-zero bands, i.e. ocean pixels.
  - The camera stop is unchanged.
- Consequence: the deer, coyote and chipmunk builds will still stop on their 13–22 coastal camera deployments. A decision is requested from Roland.

## Abundance map (Roland 2026-11-26) — `refit_v3/pipeline_helper_v3.R` → `~/isdm/v2_prep/`

This is a fork; `pipeline_helper.R` is not edited.
- **New `predict_abundance_v3()`:** relative abundance per 5 km cell, `exp(eta + year_beta * year)`.
  - eta = CAR intercept + v3 static covariates + the MWMT and MCMT SVC fields.
  - year_beta is the camera-anchored trend; no theta0/theta1 and no year_var.
  - Year is on the bundle's shared scale.
  - Layers: abundance per requested year, absolute change, and percent change. Each comes as LB, median and UB.
  - This is the function for all trend and change maps.
- **`predict_no_futures()`, the iNat intensity map:** kept, but its layers are relabelled `expected_inat_records_<year>_*` and its file `*_expected_inat_records_yearly.tif`.
- **New `predict_expected_inat_records_v3()`:** the intensity map for v3 bundles, under the same label.

## Simulations, Part A implementation (Roland 2026-11-26: keep bobcat sites, cells, effort, spatial field and intercepts; v3 effects from the camera GLM)

- **Year scale:**
  - `sim_helpers_tier1.R::build_tier1_constants(shared_year_scale = TRUE)` sets `year_occ` and `year_vals` with the iNat calendar years' centre and SD (2008–2025, SD 5.34), so s_occ = s_vals.
  - `01l::cut_inat_window` re-centres both streams on the window's years.
  - `SIM_YEAR_SCALE=legacy` reproduces the pre-fix runs.
- **Covariates:** `00v3_prep_sim_inputs.R` writes `prepped_sim_inputs_v3.RDS` next to the old inputs, which are left as they were.
  - It rebuilds the old bundle's iNat sub-cell rows exactly. It checks block sizes per cell50 and the scaled MWMT row by row against the bundle.
  - It attaches v3 values and applies the Step 3 rules via the shared `v3_design()`.
  - True occ_beta comes from `bobcat_v3_camera_glm_coefficients.csv`, multiplied by (camera-site SD / pooled SD).
  - The log_pop_sq, water_x_cwd and forest_x_mwmt effects are approximate: they are scaled by the product of their parents' SD ratios, ignoring the cross terms from the different centring.
  - The GLM's MWMT and MCMT main effects are not used, because climate stays in the kept SVC fields.
  - The converted table is written to `prepped_sim_inputs_v3_occ_beta_conversion.csv` and will be logged here.
- **Runners:** `01k` and `01l` default to `SIM_INPUTS=prepped_sim_inputs_v3.RDS` and call `sim_assert_shared_scales()`, which wraps `assert_shared_scales()`, on every replicate's constants.
  - `assert_shared_scales()` and the `v3_*` functions moved to the nimble-free `v3_covariate_functions.R`.
  - The frozen `model_code_national_scalar.R` still reads `hasSVC`, so the simulated constants keep both flags; that file is not edited.
- **Job:** sim-input build 2110482 (48G/4h).

## Bundles 2111046–2111049 (2026-11-26): built; Step 4 STOP for eastern chipmunk

All four pilot bundles were built.
- Year scale: centre 2023, SD 1.581, so one calendar year = 0.6325 units in both streams.
- `assert_shared_scales` PASSED on each bundle: 16 terms, of which 3 are derived.
- Cameras on in_l48 = 0 were kept with land values (there were no ocean pixels):
  - deer: 3 cells (Inwood Hill NY; Aransas coast TX ×2);
  - coyote: 5 cells (the same three plus Elkhorn Slough CA and Seattle WA);
  - chipmunk: 1 cell (Inwood Hill);
  - moose: 0.

**in_l48 = 0 iNat sub-cells, kept:**

| Species | Sub-cells on in_l48 = 0 | cell50s touched | iNat records in those cell50s | Records, weighted by sub-cell share | All iNat records (window) |
|---|---|---|---|---|---|
| white-tailed deer | 7,878 of 274,882 (2.87%) | 319 | 30,414 | 3,709 | 140,269 |
| coyote | 8,167 of 318,361 (2.57%) | 345 | 12,799 | 1,936 | 42,514 |
| moose | 3,792 of 51,806 (7.32%) | 89 | 921 | 357 | 8,003 |
| eastern chipmunk | 3,444 of 131,191 (2.63%) | 139 | 8,436 | 1,379 | 33,127 |

No sub-cell had all-zero bands, so none is an ocean pixel.

**Clamping** (iNat values set to the camera 1–99% bounds): the full per-covariate tables are in the bundle logs `~/isdm/refit_v3/logs/bundle_v3b_<sp>_21110xx.log`.
- The largest effects are on log_dist_water, CWD, rugged and MWMT/MCMT: thousands to tens of thousands of sub-cells per species.
- log_pop is clamped in at most 217 sub-cells.

**Step 4, collinearity of all 15 terms** (`diagnostics/collinearity_<sp>.csv`):

| Species | Camera max abs(r) | Camera max VIF | iNat max abs(r) | iNat max VIF | Result |
|---|---|---|---|---|---|
| white-tailed deer | 0.793 (MCMT–MWMT) | 5.33 (MWMT) | 0.790 (water_x_cwd–CWD) | 5.86 (MWMT) | pass |
| coyote | 0.614 (MCMT–MWMT) | 3.45 (MWMT) | 0.770 (water_x_cwd–CWD) | 5.01 (MWMT) | pass |
| moose | 0.724 (MWMT–log_pop) | 6.87 (MWMT) | 0.796 (MWMT–forest_x_mwmt) | 7.97 (MWMT) | pass |
| eastern chipmunk | **0.859 (MCMT–MWMT)** | **11.00 (MWMT)** | **0.865 (MCMT–MWMT)** | **10.67 (MWMT)** | **STOP** |

- Chipmunk: the next-highest pairs are rugged–deciduous 0.67 and MWMT–CWD 0.60. The VIFs above 5 are MWMT and MCMT only.
- The spec expected max abs(r) of about 0.72 and every VIF below 5. Deer, coyote and moose pass the stopping thresholds, but their max VIFs (5.0–8.0, always MWMT) exceed that expectation.
- Note: MWMT and MCMT enter the model through their spatially varying CAR fields, not as fixed effects. The VIF treats them as fixed columns, as the spec asks.
- Per the stopping rule, the chipmunk pilot is halted pending Roland.

**Step 7 preparation, for the three passing species only:** job 2111163 builds their run directories (versions a, b, c and camonly) and submits one 300-iteration SMOKE chain per run (12 jobs). The smoke output goes to `refit_v3/smoke/`.
- No full pilot chain is submitted yet.
- The simulation-input build 2111051 is still pending.

### Roland 2026-11-26: chipmunk runs as is (option 1)

- The VIF stop rule is meant for ordinary coefficients. For the spatially varying MWMT and MCMT fields, collinearity is checked in the fits instead.
- The chipmunk pilot gets the same four versions as the other three species (dirs and smoke via job submitted 2026-11-26 ~09:30). Its report adds:
  - the posterior correlation between MWMT_effect and MCMT_effect, overall and per 100 km cell;
  - R-hat and ESS for both fields and for link_occ_intercept;
  - whether year_beta in versions a/b/c matches the camera-only version.
- If the two fields fail to mix (R-hat > 1.05 or ESS < 100 in many cells), a FLEET-WIDE rule follows for species whose range has MWMT–MCMT correlation above 0.85. There will be no chipmunk-only fix.
- The range-subset VIFs of 5.3–8.0 for deer, coyote and moose (MWMT highest) are EXPECTED, not a spec failure. Over the whole lower 48 the maximum VIF is 4.2; restricting to a species' range raises it.

## Smoke round 1 (2026-11-26): every version failed on a non-finite initial logProb

- **Cause** (diag_na_logprob.R, job 2111320): the bundle inits carry no `sigma_year_beta` or `sigma_year_var`, so the prior on year_beta and year_var cannot be evaluated.
- **Fix:** `build_v3_pilot_dirs.R` now starts both hyper-SDs at 1 (inside their dunif(0, 2) priors, as in the simulations) and year_beta and year_var at 0 when missing.
- The round-1 run directories under `refit_v3/HPC/` are left untouched. Nothing ran in them: the smoke runs wrote to `smoke/` and failed before writing anything.
- The rebuilt directories go to `refit_v3/HPC_r2/`, with smoke output in `smoke_r2/`.
- The runner now names any variable with a non-finite logProb before it stops.
- I cancelled the 9 round-1 smoke chains still compiling or pending (my own smoke jobs; they would have hit the same stop).
- Resubmitted: run directories plus 16 smoke chains for all four species (job 2111424).

## Simulation inputs: the old bobcat sub-cell rows were scrambled (job 2111328)

- The first v3 simulation-input build (2111051) stopped on its own row check: the rebuilt sub-cells did not match the stored MWMT_inat.
- `diag_subcell_order.R` shows the stored rows are in **raster order**: the raster-order rebuild matches exactly, the cell50-sorted one does not (median gap 0.45 SD).
- **Cause:** the ORIGINAL bobcat helper (`HPC/bobcat/integration_helper.R`) sorted only its index table by cell50. The covariate array stayed in raster order, so `inat_cell50_start/end` pick the wrong rows.
- **Only 1.9% of sub-cell rows feed their own cell50, and 3.7% feed their own cell100.**
- `prepped_sim_inputs_with_array.RDS` inherits this, so every simulation built on it simulated AND fitted iNat intensity with a near-random sub-cell to cell50 mapping. This covers the earlier Tier 1 runs and the 720-fit camera-anchored grid.
- Those fits are internally consistent, since truth and fit use the same mapping. But the within-cell covariate signal in the iNat intensity was averaged over sub-cells from elsewhere in the range.
- **The production v2/v2u fleet is NOT affected:** `integration_helper_v2.R` carries the "ROW ORDER FIX" that sorts the array before computing start/end.
- **v3 simulation inputs:** `00v3_prep_sim_inputs.R` now verifies the row set in raster order (max gap < 1e-6 required), then re-orders the rows by cell50 so every v3 value lands in its own cell.
- A guard stops the build if any object other than xdat_inat, MWMT_inat or MCMT_inat has one row per sub-cell.
- Resubmitted as job 2111423.

## Smoke round 2 (HPC_r2): all 16 PASSED; 192 pilot chains submitted (2026-11-26)

Every smoke run had a finite initial logProb and finished 500 iterations (200 burn-in + 300).

Seconds per iteration, measured from the smoke runs:

| Species | a | b | c | camonly |
|---|---|---|---|---|
| white-tailed deer | 1.82 | 1.89 | 1.96 | 0.21 |
| coyote | 1.78 | 1.97 | 2.19 | 0.16 |
| moose | 0.29 | 0.30 | 0.37 | 0.06 |
| eastern chipmunk | 0.62 | 0.86 | 0.93 | 0.14 |

- **Build and compile time:** about 1 h for deer and coyote, 10–13 min for chipmunk, 4 min for moose.
- **Projected time for 160,000 iterations:**
  - deer c: 3.6 d;
  - coyote c: 4.1 d (old ctr fleet coyote: 2.8–3.2 d);
  - chipmunk c: 1.7 d;
  - moose c: 0.7 d.
- **Peak RSS in the smoke runs:** 2–14 GB. The stored samples add about 7 GB: roughly 2,750 monitored columns × 150,000 rows.
- **Requests:**

  | Runs | Memory | Walltime |
  |---|---|---|
  | deer a/b/c | 32G | 5-12:00 |
  | coyote a/b/c | 32G | 6-00:00 |
  | chipmunk a/b/c | 24G | 2-12:00 |
  | moose a/b/c | 24G | 1-06:00 |
  | all camonly | 16G | 1-00:00 |

  These are within the long QOS limit (MaxWall 10 days).
- **Submitted:** 192 chains, jobs 2115440–2115631. The list is in `refit_v3/pilot_submitted.txt`, and logs and chains are in each `HPC_r2/<run>/`.

## v3 simulation inputs built (job 2111423)

- `prepped_sim_inputs_v3.RDS` was written.
- Row check in raster order: max gap 0. The old inputs had 1.9% of sub-cells feeding their own cell50.
- The rows are now in cell50 order, and the assert passed: every row's cell50 matches the block it feeds.
- No other object is indexed by sub-cell row.

## Sub-cell order audit of every bundle

- The first pass (job 2111456, MWMT within-block SD ratio) does NOT discriminate. The known-scrambled bobcat bundle scored 0.379 and the known-sorted v3 moose bundle 0.389, because raster order keeps neighbours along each raster row. Its verdicts are discarded.
- The exact audit (job 2115432) rebuilds the rows per bundle and matches the stored MWMT in raster versus sorted order.

### Exact sub-cell order audit (job 2115432) — RESULT

- The exact test covered every Arielle-era bundle under `HPC/`, meaning the non-v2 bundles (`diagnostics/subcell_order_audit_exact.csv` on /share). For each one it rebuilt the rows and matched the stored MWMT exactly in either raster order or cell50-sorted order. All 70 bundles resolved; none came back unverified.
- **SCRAMBLED (raster order): all 28 bundles dated 2026-04-28 to 2026-06-08.** These are Arielle's original single-species fits:
  - `HPC/Converged/` (19): American badger, collared peccary, coyote, eastern chipmunk, eastern fox squirrel, eastern gray squirrel, elk, fisher, groundhog, kit fox, moose, northern raccoon, red fox, red squirrel, rock squirrel, snowshoe hare, striped skunk, Virginia opossum, white-tailed deer;
  - `Poor_mixing/`: grey fox, grey wolf;
  - other top-level folders: bobcat (+ `_reduced`), American black bear, brown bear, mule deer, North American porcupine.
  - Share of sub-cells feeding their own cell50: 1.8–9.1%, except brown bear at 24%.
  - The bobcat copies made later are also scrambled: `test_bobcat` (07-06), `_diag_test_bobcat_repro` (07-29) and `_repro_lowload_test_bobcat` (08-02).
- **Sorted:** every bundle from 2026-07-09 onward:
  - the deer bundles of 07-09;
  - `wtd_ecoregion` and `wtd_national_scalar` (07-18);
  - `moose`, `moose_ecoregion` and `moose_national_scalar` (07-21);
  - all `*_v1fix*` bundles.
  - The first-pass ratio audit already showed the v2/v2u/ctr fleet bundles as sorted (ratio 0.08–0.4).
- **Affected outputs:** Arielle's original single-species fits and any maps or trends drawn from them.

## Simulations: launch approved by Roland (2026-11-26)

- Code deployed to rsstu `prototype_spatial_trend/`: 01k, 01l, sim_helpers_tier1, 02l, and the SMALL design. The Hazel copies were the pre-fix versions.
- **v3 smoke tests:**
  - Tier 1: 33 rows (22 RW/VOL plus 11 SMALL), job 2118426, written to `tier1_smoke_v3_*`.
  - Camera-anchored grid: 9 rows at 8,000 iterations, job 2118427, written to `camanch_smoke_v3_900w5`.
- **Full launches** (scripts `01k_tier1_v3_sbatch.sh` and `01l_camanch_v3_sbatch.sh`) are sized from these smoke tests and write to NEW directories:
  - `tier1_out_v3_{RW,VOL,SMALL}`;
  - `camanch_out_v3_900w5` (8,000 iterations);
  - `camanch_out_v3_900w5_it20k` (20,000 iterations; 320 rows in `camanch_rows_it20k.txt`, same row ids and so the same seeds).

### v3 simulation smoke tests PASSED; full simulations LAUNCHED (2026-11-27)

**Smoke tests:** all 33 Tier 1 rows (job 2118426) and all 9 camera-anchored rows (job 2118427) finished with status OK.
- Realised iNat volumes matched their targets: for example 852 / 3,702 / 16,593 / 86,719 records for targets of 1k / 5k / 20k / 100k.
- Peak RSS was at most 5.0 GB for Tier 1 and 4.1 GB for the camera-anchored grid.

**Time per fit at 2,000 + 8,000 iterations:**

| Run | Design cell | Time per fit |
|---|---|---|
| Tier 1 | SMALL | about 18 min |
| Tier 1 | VOL, 1,000 cameras | about 21 min |
| Tier 1 | RW range 900 | about 63 min (build 13 min, 0.30 s/iter) |
| Tier 1 | VOL, 25,000 cameras | about 88 min |
| Camera-anchored grid | 1,000 cameras | 12–32 min |
| Camera-anchored grid | 3,000 cameras | 25–45 min |
| Camera-anchored grid | 9,000 cameras | 52–61 min (the pre-fix smoke tests took up to 92 min) |

**Submitted arrays** (`/share/rwkays/rwkays/refit_v3/sims_v3_submitted.txt`):

| Array | Job | Tasks | Rows per task | Walltime | Memory |
|---|---|---|---|---|---|
| Tier 1 RW | 2126425 | 1-240 | 8 | 9 h | 10G |
| Tier 1 RW, range 900 | 2126426 | 241-300 | 8 | 14 h | 10G |
| Tier 1 VOL | 2126427 | 1-180 | 8 | 9 h | 10G |
| Tier 1 VOL, 25,000 cameras | 2126428 | 181-240 | 8 | 20 h | 10G |
| Tier 1 SMALL | 2126429 | 1-54 | 15 | 8 h | 10G |
| Camera-anchored, 1,000 cameras | 2126430 | 1-40 | 6 | 6 h | 8G |
| Camera-anchored, 3,000 cameras | 2126431 | 41-80 | 6 | 8 h | 8G |
| Camera-anchored, 9,000 cameras | 2126432 | 81-120 | 6 | 11 h | 8G |
| Camera-anchored, 20,000 iterations | 2126433 | 1-64 | 5 | 12 h | 8G |

- The 20,000-iteration array covers the 320 rows in `camanch_rows_it20k.txt`.
- **Output dirs, all new:** `tier1_out_v3_{RW,VOL,SMALL}`, `camanch_out_v3_900w5` and `camanch_out_v3_900w5_it20k`.
- **Pilot status:** 84 of 192 chains have COMPLETED, with no failures. That covers all of moose a/b/c/camonly and the camonly runs for deer, coyote and chipmunk. The other 108 chains are running.

## 2026-11-28 check-in
- Pilot: 109/192 chains COMPLETED, 83 running, 0 failed.
- Tier 1 RW 2126425: 230 tasks COMPLETED, 10 TIMEOUT at 9 h (tasks 185,188,199,200,206,210,214,215,223,234). Each timeout finished 7 of its 8 rows; the missing rows are 1480,1504,1592,1600,1648,1680,1712,1720,1784,1872, all range 300 / 9,000 cameras / 20,000 iNat records. 1,910 of 1,920 RW rows were written.
- Refill: job 2137820 resubmits those 10 tasks (K=8, 5 h, 10G). The driver skips the rows already written, so only the 10 missing rows run. Same output dir; nothing is overwritten. Recorded in sims_v3_submitted.txt.
- Other arrays: RW900 60 running; VOL 74 done, 98 running; SMALL 32 done, 8 running; camanch c1k 40/40 done; c3k 2 done, rest running or queued; VOL25k, c9k and it20k still pending. No failures.

## 2026-12-01 — pilot chains all COMPLETED; summary array 2195473
- All 192 pilot chains (2115440–2115631) COMPLETED; every run dir holds 12 chain files.
- Summary (Roland 2026-12-01): `refit_v3/pilot_summary.R`, one task per run (16), long QOS, 40G/6h, plotting_env
  (posterior package). Writes `/share/rwkays/rwkays/refit_v3/pilot_summary/<run>.rds` (new dir, no overwrite).
  - year_beta to %/yr with the bundle's own shared year SD (`$scales$year`, asserted equal for camera and iNat);
    full 12 × 150,000 draws for year_beta, total_var_beta and theta1.
  - Rank-normalised split R-hat and bulk ESS on every varying monitored column, from draws thinned by 10.
  - Chipmunk (and the others): per-cell posterior correlation of MWMT_effect and MCMT_effect, pooled within-cell
    correlation, and R-hat/ESS for both fields and link_occ_intercept.
- Combine locally with `refit_v3/pilot_report.R` after pulling the 16 small summaries.

## 2026-12-02 — pilot summary done (array 2195473, 16/16 COMPLETED, ~13 min each)
- Pulled 16 summary rds (2.1 MB) to `refit_v3/pilot_summary_pull/`; tables in `refit_v3/pilot_report_out2/`.
- `pilot_report.R` fix: camonly theta0/theta1/iNat terms are prior-only draws (theta1 came out 1.00 [-0.96, 2.96] = its N(1,1) prior);
  now excluded from camonly theta1 and convergence. `pilot_report_out/` (first run) is superseded, kept, not overwritten.
- Stopping rule TRIGGERED: moose version a, 678 params R-hat > 1.1 (max 1.23, min ESS 38), theta1 [-1.98, 0.93]. b and c converge.
- No year_beta sign changes (vs camonly or a vs c). Coyote joint +8.6 %/yr [5.6, 11.6] vs camonly +2.5 [-0.2, 5.4]: intervals do not overlap.
- Chipmunk MWMT-MCMT: pooled within-cell posterior r -0.16 (camonly -0.17), 0 of 908 cells |r| > 0.9, field R-hat <= 1.02, min ESS 607.

## 2026-12-02 — Roland's fleet decisions (logged BEFORE any fleet job starts)
- **Fleet version: c** (log_pop + log_pop_sq + iNat-only population term inat_b1/inat_b2). Version a is dropped
  (it alone failed to converge for moose); no per-chain moose check.
- **Fleet order:** camera-only fits for all 25 species first, then joint version c.
- **REPORTING GATE (set now, before any fleet result exists).** For each species the reported trend (year_beta, %/yr) is:
  - the JOINT version-c trend only if BOTH
    1. the theta1 95% interval lies strictly between 0 and 1 (lower > 0 and upper < 1), AND
    2. camera-only does not contradict it;
  - otherwise the CAMERA-ONLY trend.
  - Operational reading of "contradict" (mine, for Roland to confirm): camera-only contradicts the joint trend if its
    95% interval excludes 0 on the opposite side of the joint trend, OR the joint trend resolves a direction (interval
    excludes 0) that the camera-only interval does not. Under this reading the pilot's coyote (joint +7.7 [+4.7, +10.6],
    camonly +2.5 [-0.2, +5.4]) reports camera-only.
- **Pilot addition:** California ground squirrel, versions c and camonly, same settings as the other four
  (12 chains x 150,000 + 10,000 burn-in). No v3 bundle existed; built with v3_bundle_sbatch.sh as the other four.
  build_v3_pilot_dirs.R / build_dirs_sbatch.sh now take VERSIONS (default all four).

## 2026-12-02 — CGS v3 bundle (2237029): built, Step 4 STOP -> CGS pilot HALTED pending Roland
- Bundle: nsite 1995 (224 detecting), ncell50 234, iNat records 26,921 (window), assert_shared_scales PASSED;
  1 camera on in_l48 = 0 (kept); 232 of 21,276 iNat sub-cells on in_l48 = 0 (1.09%).
- Step 4: camera max |r| 0.800 (log_pop vs log_pop_sq; 0.8004 > 0.8), max VIF 6.97 (CWD);
  iNat max |r| 0.873 (MWMT vs CWD), max VIF 8.86 (CWD). No VIF > 10.
- Not covered by the 11-26 chipmunk ruling (that was MWMT-MCMT, both spatially varying fields); here each pair involves
  a fixed effect. No run dirs built, no chains submitted.

## 2026-12-02 — coyote urban-rural screen (2237088), v3 version-c bundle, 2021-2025, national
- hp = bundle pop50 averaged to cell100, centred; urban-third minus rural-third spread 1.437 units.
- all: camera +2.78 [-4.32, +9.88] (nAGQ=0 fallback), iNat +0.06 [-2.19, +2.30]; NOT ASSESSED (diff spans +/-10).
- drop 10 most urban cell100s: camera +5.21 [-2.90, +13.33], iNat -1.02 [-3.60, +1.57]; NOT ASSESSED.
- drop 10 highest-deployment cell50s: camera +1.45 [-5.72, +8.61].
- 21 projects, 7 spanning >= 2 years; Spearman(year, hp) 0.15.

## 2026-12-02 — coyote diagnostics (2237087; /share/rwkays/rwkays/refit_v3/coyote_diag/)
- D1 site quality (mean psi of each year's deployments, year term removed; 18,000 draws each):
  version c flat, -0.11 %/yr [-1.06, +0.82]; camonly rising, +2.45 %/yr [+1.40, +3.49]; difference -2.56 [-3.95, -1.18].
  Naive detected share 0.32 (2021) -> 0.42 (2025). Both fits reproduce the observed rise with the year term on.
- D2 version c: year_beta +7.65 [+4.71, +10.64]; year_var -10.02 [-13.95, -5.95]; total_var_beta -3.16 [-6.50, +0.23] %/yr.
  cor(year_beta, year_var) -0.62.
- D3 cor: log_pop/log_pop_sq -0.45, log_pop/inat_b1 -0.23, others |r| <= 0.16. inat_b1 -0.16 [-0.22, -0.10], inat_b2 +0.15 [+0.09, +0.22].
- Centring: C_ctr 3.52 (from the old win5 fit); in this v3 fit the ridge slope of theta0 on theta1 is -4.11, so the ideal C is 4.11.
  cor(theta0, theta1) -0.96 -> cor(theta0c, theta1) -0.46. Sign correct; magnitude under-corrected; theta1 mixes (R-hat <= 1.04).
- D4: 235 of 3,289 coyote cell50s hold fewer than 100 sub-cells (107 under 50, 24 under 10).

## 2026-12-02 — Roland's pilot decisions (2nd set) and what was done
- Reporting rule CONFIRMED: "camera-only contradicts" includes a joint direction where camera-only spans zero.
  Coyote reports camera-only: +2.5 %/yr [-0.2, +5.4].
- **Detection covariate + bait rule (fleet and pilot reruns; no array/project random intercept):**
  - Feature type, 3 levels (reference none): trail_road = any value containing "trail" or "road" (any case, incl.
    combinations); none = "none"/"None"; unknown_other = everything else (Other, water source, burrow, culvert, fruiting
    tree, nest site, carcass, blank). Joined to bundle deployments by coordinates (5 dp) + year from
    combined_deployments_all.csv (caches carry only integer ids; coordinates + year match every deployment). Raw rows
    disagreeing on level at one coordinate-year -> unknown_other. Mapping per species: HPC_r3/FEATURE_MAP_<sp>.csv.
    coyote 3,996 / 8,513 / 1,691 (153 conflicts); deer 2,786 / 8,064 / 1,302 (124); CGS 1,318 / 316 / 361 (37).
  - Model: feat_beta[1:2] x (feat_tr, feat_unk) added to cloglog(p), switch use_feature; prior N(0, 5).
  - Bait: refit_v3/bait_table.R -> raw_cam_data/deployment_bait_20261202.csv. WI bait_type joined on project +
    deployment_name, else coordinates 3 dp + year; Scent/Meat/Other/Visual/Acoustic baited; Snapshot USA unbaited by
    protocol (WI codes all Snapshot deployments None); non-WI unbaited.
    RESULT: 0 baited deployments in 2021-2025 in every one of the 34 v2u camera caches (bait_counts_fleet_20261202.csv).
    Without the Snapshot rule the coordinate fallback would mark 5 Snapshot cameras (2023-25) baited -- another project's
    baited camera at the same coordinates that year -- summing to 61 over species. Roland expected ~140: discrepancy reported.
    build_v3_pilot_dirs.R: bait_check() guard -- reports the count, STOPS if any deployment is baited (subsetting not built).
- **Centring:** keep current C, except species with a v3 fit use its ridge slope (version c, all 12 chains,
  C = -cov(theta0, theta1)/var(theta1); refit_v3/c_v3_ridge.R -> C_v3_ridge.csv):
  deer 5.645 (old 5.399), coyote 4.114 (3.524), moose 2.943 (3.073), chipmunk 3.055 (3.373). CGS keeps 2.757.
- **Check run (item 3)** coyote + deer, c + camonly, 4 chains each, feature type, new root HPC_r3; CGS c + camonly,
  12 chains. Dirs built (job 2242663) with smoke chains to smoke_r3.
- **Coyote repeat-site check (item 7), refit_v3/coyote_repeat_sites.R (local; glmmTMB, lme4 PIRLS failed):**
  detected ~ year + offset(log nights) + (1 | site), cloglog; nights from the raw deployment matched by start day.
  - A identical coordinates: 1,404 sites, 4,352 deployments (1,789 detecting): +2.56 %/yr [-1.91, +7.24];
    fixed-site check +2.68 [-3.15, +8.85].
  - B array = project + subproject: only 3 of 839 arrays span >= 2 years (each Snapshot year is its own WI project and
    the subproject naming changes) -- not usable.
  - B3 (my construction) arrays matched across projects by normalised subproject name: 189 arrays, 9,729 deployments
    (3,955 detecting): -0.72 %/yr [-3.53, +2.18]; fixed-site -0.58 [-3.48, +2.41].
  - Both usable sets agree with camera-only (+2.5) and exclude the joint +7.7.

## 2026-12-02 — iNat pixel sum: land fraction (spec rewrite only; NO code change, per Roland)
- **Record:** each 5 km sub-cell's land fraction f_k = share of the 1 km land pixels (elevation.tif non-NA; elevation.tif
  is the source of the brick's 5 km land mask) inside the sub-cell, projected to the 1 km lattice nested in the v3 5 km
  grid and averaged over 5 x 5 blocks (steps of 1/25). refit_v3/land_fraction.R ->
  /share/rwkays/rwkays/refit_v3/land_fraction/land_fraction_5km.tif. Elevation covers lakes and Canada/Mexico, so f < 1
  marks sea coasts (and DEM edges) only; border sub-cells are full land under this mask.
- **Optional weight (spec text):** the cell50 intensity is currently mu = exp(theta0 + theta1 * log(sum_k lambda_k) + ...),
  each land sub-cell counting fully. The optional version weights each sub-cell by its land area:
  log(sum_k exp(log lambda_k + log f_k)), i.e. an offset log(f_k) per sub-cell inside the log-sum-exp. A sub-cell with
  f_k = 0 is excluded (none exist: every kept sub-cell has a land centre). Off by default; turning it on changes only
  coastal cell50s.
- **Coyote (v3 pilot bundle):** 318,361 sub-cells; 2,244 partly land (f < 1); **316 less than half land**; none zero.
  Partial f: median 0.80 (range 0.08-0.96). 243 of 3,289 cell50s hold any partial sub-cell; in 62 the land-area sum is
  below 90% of the sub-cell count.

## 2026-12-03 — item 3 check run: version c shortened (Roland)
- Smoke chains (smoke_r3) all passed. 40 chains submitted (check_r3_submitted.txt) on 12-03 morning -- late: the overnight
  watcher hung on Hazel's expired 2FA session.
- Roland: version c for coyote and deer at 10,000 burn-in + 40,000 samples, 4 chains each. The 3 pending deer chains were
  cancelled; the 5 already running (coyote 1-4, deer 1; ~15 min in, nothing written) were cancelled after Roland's OK.
  Resubmitted 2275287-94 (check_r3_c40k_submitted.txt): coyote 2-00:00:00, deer 1-16:00:00 (smoke s/iter x 50,000 x 1.4
  + 1 h build), 32G. run_v3_chain_sbatch.sh takes CHAIN_NITER / CHAIN_NBURNIN (default 150000 / 10000).
- Camera-only (4 chains each) and CGS (12 + 12) stay at 150,000 + 10,000.
- Stage 2 calibration adopted (SIM_LOG 12-03): A x1.23, B x1.17, C x1.11, national x1.00.

## 2026-12-03 — v4 camera dataset (public WI + released by end 2026): items 1-3
- **Item 1, HOLD:** no camera-only fleet fit on the old camera data; the fleet runs on v4
  (raw_cam_data_v4/combined_deployments_v4.csv, 79,360 deployments). The item 3 check run and the CGS pilot finish as they are.
- **Item 2, embargo check on v4 (read locally):** access public 72,711; not in WI export 2,752; released_by_end2026 838;
  embargoed_after_2026 3,059 -- all with access_note "own project (Snapshot USA 2025), embargo lifted by PI";
  embargo_undated 0. So the guard passes. Guard code goes into the v4 bundle builder (not yet written).
- **Item 3, detection covariates: BLOCKED on missing layers.**
  - Script: Data_prep/01_Prep_UMFs.R is NOT on Hazel; it is in Arielle's codebase.zip
    (~/Documents/writing/mam_trends_data_integration/ncsudatafusionfinalreport/codebase.zip). Ben Goldstein's older
    P1_process_CT.R only reads finished Canopy_height / log_roaddist columns.
  - Method (lines 41-93): canopy height = terra::extract of Forest_height_2019_NAM.tif at the camera point (lon/lat);
    road distance = sf::st_distance to the nearest segment (st_nearest_feature) of GRIP4_region1.shp, both in EPSG:5070,
    in km; log taken after; each standardised with scale() over ALL CONUS deployments in combined_deployments_all.csv.
  - **Name swap (lines 276-278):** the umflist field `log_roaddist_scaled` = dist_to_road (LINEAR km, standardised) and
    `roaddist_scaled` = the log. The pipeline (pipeline_helper*.R) uses `log_roaddist_scaled`, so every fit so far,
    v2u and v3, used LINEAR road distance under the name log_roaddist. Confirmed in the coyote v2u cache: skew 5.46,
    min -0.54, max 9.63 SD (job 2288774); canopy skew 0.58.
  - Layers: Forest_height_2019_NAM.tif and GRIP4_region1.shp are on neither Hazel (/rsstu NSFiSDMs, /share, /home)
    nor the laptop (Spotlight). Stopped here per Roland's instruction; asked for the layers and for log vs linear.

## 2026-12-03 — v4 item 3 DONE: detection covariates from Roland's file (replaces the Hazel re-extraction)
- Input raw_cam_data_v4/detection_covariates_v4.csv: canopy_m = ETH 2020 10 m canopy height, mean within 50 m;
  log_roaddist = log(distance in m to nearest GRIP4 road), capped at 20 km. Roland's answer to the road question: LOG.
- refit_v4/v4_detection_covariates.R -> raw_cam_data_v4/detection_covariates_v4_std.csv (+ _std_scaling.csv).
  Joined on project_id + deployment_id + coordinates: the pair alone repeats for 109 keys (39 at different
  coordinates); with coordinates the join is 1:1 and in the same row order as combined_deployments_v4.csv.
- Missing canopy 75: 28 took their 5 km cell's median, 47 the overall median (20.06 m). Road: 0 missing; 1,871 at the cap.
- Standardised over all 79,360 v4 deployments: canopy mean 18.491 m, SD 10.956; log_roaddist mean 6.878 (~970 m), SD 1.783.
- Check against umflist (24,747 of 24,869 fleet deployments matched on project + deployment + coordinates;
  refit_v4/v4_detcov_vs_umflist.R, job 2289330; umflist.RDS and umflist_v2.RDS identical results):
  - canopy vs old canopy_height_scaled: Pearson 0.786, Spearman 0.843 (different product: GLAD 2019 30 m point value);
  - new log road vs old `log_roaddist_scaled` (the field the fits used): Pearson 0.599, Spearman 1.000;
  - new log road vs old `roaddist_scaled`: Pearson 0.991, Spearman 1.000.
  Same GRIP4 roads (rank correlation 1); the 0.60 confirms the old fitted field was linear distance (name swap).

## 2026-12-03 — v4 detection covariates v2: GLAD canopy (Roland); road distance LOG
- **Road distance (Roland):** v4 uses the LOG, log_roaddist. All v2u and v3 fits used LINEAR road distance (km,
  standardised), because 01_Prep_UMFs.R stores dist_to_road in the umflist field named log_roaddist_scaled (lines
  276-278) and the pipeline reads that field. **v4 changes the camera detection model on this point.**
- **Canopy (Roland):** canopy_glad2019_m = GLAD 2019 forest height (Potapov et al. 2021, EE asset
  users/potapovpeter/GEDI_V27/GEDI_NAM_v27), pixel value at the camera -- the product and method behind
  Forest_height_2019_NAM.tif. canopy_m (ETH) is no longer used. 0 missing, so no imputation.
  refit_v4/v4_detection_covariates.R (CANOPY env, TAG std_v2) -> raw_cam_data_v4/detection_covariates_v4_std_v2.csv.
  The ETH v1 file (detection_covariates_v4_std.csv) is superseded.
- Standardised over the 79,360 v4 deployments: canopy mean 12.496 m, SD 10.243; log_roaddist mean 6.878, SD 1.783.
- umflist check on GLAD (job 2289472; 24,747 matched): canopy Pearson **0.890**, Spearman 0.964 -- BELOW Roland's 0.95
  gate, so item 4 is NOT built; reported. Road: new log vs old roaddist_scaled (the log) Pearson 0.991, Spearman 1.000.
- Diagnosis (refit_v4/v4_canopy_diag.R, job 2289591; /share/.../refit_v4/canopy_diag_disagree.csv):
  - 41 old values back-transform to ~103-108 m where GLAD reads 0: the old extraction kept GLAD's non-height codes
    (101 water, 102 snow/ice, 103 no data) as heights. GLAD v4 here has no value > 100 (codes handled in Roland's
    extraction). Excluding those 41, Pearson 0.969.
  - The rest agree only approximately: 41% within 0.5 m, 95% within about +-3 m, 1,375 rows (5.6%) differ by > 5 m,
    spread over all years (5-9%). Consistent with a different asset version or a small coordinate/registration
    difference, not one error. Not resolved.

## 2026-12-03 — Roland: build v4 with GLAD canopy as is
- GLAD 2019 canopy vs umflist canopy_height_scaled: Pearson 0.890 over 24,747 fleet deployments; 0.969 without the 41
  deployments whose old value came from the old extraction reading GLAD's 101-103 codes (water / snow-ice / no data)
  as tree heights. v4 is right on those. The remaining +-3 m scatter (95% of deployments; 5.6% differ by > 5 m) is
  logged as a probable difference in layer version or pixel alignment. Item 4 pilot bundles: GO.

## 2026-12-03 — Roland: second trend window 2016-2020 (decision)
- Windows: 2021-2025 (main) and 2016-2020: back to back, no shared year. NOT 2022-2026: 2026 has 2,564 v4 deployments
  against 11,157 in 2025.
- Each window: the 25-species fleet camera-only AND version c, same v4 data, embargo guard, feature_class and detection
  covariates (GLAD canopy, log road) in both.
- Per-window scaling: year standardised, C centred and the iNat population term set within each window's own calendar
  years (the Krishna year-scale fix). Before building 2016-2020: confirm the occupancy and iNat covariates, including
  any annual layers, cover 2016-2020; report gaps, do not fill them.
- Order: 2021-25 pilots and 2021-25 camera-only fleet first; then 2016-20 camera-only; then 2016-20 version c.
  2021-25 has priority on Hazel.
- Thin species in 2016-20 (23,715 deployments vs 46,773): fit all 25. Wolf, kit fox, rock squirrel, California ground
  squirrel, woodchuck, fisher and moose have 50-304 detecting deployment-years there. Report any that fail convergence
  or give intervals wider than +-20 %/yr; never drop silently.
- Reporting: the existing rule in each window separately (joint only if the theta1 interval lies within (0, 1) and
  camera-only does not contradict it). Then the change between windows, 2021-25 trend minus 2016-20 trend, with a 95%
  interval from the posterior draws, using whichever model the rule picks in each window.

## 2026-12-03 — 2016-2020 window: covariate coverage check (before any build)
- Occupancy covariates (COVSET v3, run_fleet_prep_v3.R lines 337-357): static, from covariates_5km_epsg5070.tif,
  identical in every year and in both streams (camera sites and iNat sub-cells). No annual layer enters the v3 model,
  so 2016-2020 uses the same layer vintages as 2021-2025. No gap.
- iNat grid (output/inat_grids_union_fleet34/, e.g. coyote): cell-year rows 2008-2025; 2016-2020 have 1,832, 2,144,
  2,455, 2,640, 2,817 cells with records, against 2,912-3,047 in 2021-2025. No gap.
- Camera prep (prep_camera_sites.R) extracts the annual covar bricks Raster_bricks/raster_brick_<year>.tif only to
  screen site completeness; 2008-2025 exist. No gap. v4 deployments from 2004-2007 and 2026 fall outside the bricks
  and are excluded from umflist_v4_2008_2025.RDS (neither window uses them).
- Open point for the 2016-2020 build: the centring constant C. The rule is the ridge slope of a version-c fit in the
  same window; no 2016-2020 joint fit exists yet. To be settled when 2016-2020 version c is built.

## 2026-12-03 — v4 pilot bundles (2021-2025): checks (jobs 2290023-26; CGS 2290027 still queued)
refit_v4/v4_bundle_sbatch.sh -> /share/rwkays/rwkays/refit_v4/bundles/<sp>_v4_v3_win5/input_data_<sp>_v4u.RDS.
Same union iNat grids and pins as v3, so ncell50 and iNat records are identical to the v3 bundles; only the camera side
changes. Year scale centre 2023, SD 1.5811 in both streams.

| species | shared-scale assert | camera max abs(r), max VIF | iNat max abs(r), max VIF | Step 4 | camera sites v3 -> v4 | detecting v3 -> v4 |
|---|---|---|---|---|---|---|
| coyote | PASS | 0.653 (MWMT-rugged), 3.34 | 0.735 (MCMT-MWMT), 5.04 | PASS | 14,200 -> 37,415 | 5,600 -> 13,554 |
| white-tailed deer | PASS | 0.720 (MCMT-MWMT), 4.33 | 0.768 (MCMT-MWMT), 5.65 | PASS | 12,152 -> 24,726 | 9,678 -> 15,678 |
| moose | PASS | 0.737 (log_pop_sq-log_pop), 7.47 | 0.594 (MWMT-forest_x_mwmt), 5.12 | PASS | 2,351 -> 5,075 | 221 -> 610 |
| eastern chipmunk | PASS | 0.806 (MCMT-MWMT), 10.75 | 0.865 (MCMT-MWMT), 9.98 | STOP | 7,717 -> 12,145 | 1,101 -> 1,310 |

- Chipmunk stops on MCMT-MWMT as it did in v3 (v3: camera 0.859, VIF 11.00; inat 0.865, VIF 10.67), slightly less
  collinear now. Roland's ruling of 2026-11-26 ("chipmunk runs as is", option 1) applies; run dirs built.
- Detecting share of camera sites falls in v4 (coyote 39% -> 36%; deer 80% -> 63%; moose 9.4% -> 12.0% rises;
  chipmunk 14.3% -> 10.8%), consistent with the deer/squirrel split in SIM_LOG (new public WI sites detect less).
- Run dirs + smoke chains: build_v4_dirs_sbatch.sh job 2290501 (coyote, deer, moose, chipmunk; c + camonly).
- California ground squirrel (2290027): shared-scale assert PASS; camera max abs(r) 0.792 (rugged-ag), VIF 5.37 (MWMT);
  iNat 0.859 (MWMT-CWD), VIF 8.69 (CWD) -> Step 4 STOP on the iNat pair only (v3: camera 0.800, iNat 0.873, also STOP).
  Roland's 2026-12-02 ruling (CGS runs as is) applies; run dirs submitted. Camera sites v3 -> v4 1,995 -> 12,592;
  detecting 224 -> 754.

## 2026-12-04 — v4 pilot smokes passed; 120 pilot chains submitted
- Smoke chains (smoke_v4, 300 samples + 200 burn-in): all 10 completed; 300 iterations each, 0 non-finite values,
  feat_beta (2 elements) and year_beta present. Feature types cover every camera site-year (e.g. coyote trail_road
  12,564 + none 16,093 + unknown_other 8,758 = 37,415).
- Smoke speed (s/iter): c: coyote 2.36, deer 1.79, chipmunk 0.98, moose 0.38, CGS 0.30; camonly: coyote 0.73,
  deer 0.39, chipmunk 0.23, CGS 0.22, moose 0.10. Build + compile: coyote c 56 min, deer c 45 min.
- Submitted refit_v4/submit_v4_pilot.sh: 5 species x {c, camonly} x 12 chains, 150,000 samples + 10,000 burn-in
  (prior pilot pattern), root /share/rwkays/rwkays/refit_v4/HPC_v4, jobs 2317400-2317519, record
  refit_v4/pilot_v4_submitted.txt. Walltime = s/iter x 160,000 x 1.4 + build (coyote c 6-12:00, deer c 5-06:00).
- Item 3 check run: 38 of 40 chains done; deer c chains 3 and 4 still running (27 h).

## 2026-12-07 — v4 pilot chains: chipmunk c OOM (my error), deer camonly c6 timeout; item 3 chains all done
- Eastern chipmunk c, chains 1-10 (16G): OUT_OF_MEMORY after 1d15h-2d02h. Chain 1's log shows the progress bar
  complete, so the kill came at the end-of-run step (sample assembly / save), not during sampling. No chain file was
  written. The v3 pilot gave chipmunk c 24G and it peaked at 16.5 GB; I gave v4 (60% more camera sites) only 16G.
  Resubmitted chains 1-10 at 32G, 2-18:00:00 (refit_v4/pilot_v4_resubmit_20261207.txt). Chains 11-12 are still running
  at 16G (10 GB now) and will likely die the same way; resubmit them if so (not altered while running).
- Deer camonly chain 6: TIMEOUT at 1-04:00 (others 20-23 h, so a slow node). Resubmitted at 1-16:00:00.
- Peak memory of the v3 pilot c chains (12 x 150k): coyote 22.7 GB, deer (a) 20.2, chipmunk 16.5, moose 13.5.
  v4 coyote c at 2 days: 17.8 GB of 32G; deer c 14.5 GB.
- 83 of 120 v4 pilot chains complete (moose c + camonly, CGS c + camonly, coyote/chipmunk camonly, deer camonly
  except c6).
- Item 3 check run: all 40 chains done (deer c3/c4 finished at 28 h). Summary: refit_v3/check_r3_summary.R
  (adapted from pilot_summary.R; adds feat_beta, year_beta draws, CGS posterior correlations log_pop-log_pop_sq and
  MWMT_effect-CWD), array 2368261 -> /share/rwkays/rwkays/refit_v3/check_r3_summary/.

## 2026-12-07 — memory check on running c chains (Roland: project to 150k + save; > ~28 GB -> 64G now)
- sstat (07:05): memory is IDENTICAL across chains whatever their progress -- coyote c 17.8 GB (bar 20-27 of 55),
  deer c 14.5 GB (24-29/55), chipmunk c11/c12 10.0 GB (49 and 52/55). NIMBLE allocates the 150,000-sample store at
  the start of run(), so sampling does not grow; the whole risk is the end step (as.matrix(mvSamples) + WAIC +
  saveRDS: at least one more copy of a 150,000 x 2,759 matrix = 3.3 GB, likely two or more).
- Chipmunk c chains 1-10 went from a 10.0 GB flat level to > 16 GB at the save (killed at the 16G limit), so the save
  adds more than 6.0 GB. sacct records only the final peak of finished chains (AveRSS = MaxRSS), so the increment is
  being measured on deer camonly chain 6 (flat level vs its siblings' 14.0 GB peak) and re-sampled in ~3 h.
- Chipmunk c11/c12 (16G, 10.0 GB flat, siblings dead at 16 GB): cancelled at bar 49-52/55 and resubmitted at 32G
  (2368277-78), per Roland. Logged in pilot_v4_resubmit_20261207.txt.

## 2026-12-07 — v4 pilot summary (Roland): pilot_summary.R on the finished runs
- pilot_summary.R now takes RUN_ROOT / SUMMARY_DIR / MIN_CHAINS env (defaults = v3 pilot, unchanged behaviour);
  summarises the chains present (meta records which). Array 2368279 (pilot_summary_v4_sbatch.sh, 7 runs):
  moose c + camonly, CGS c + camonly, coyote / chipmunk / deer camonly (deer: 11 of 12 chains, chain 6 rerunning).
  -> /share/rwkays/rwkays/refit_v4/pilot_summary_v4/.

## 2026-12-07 — v3 simulation reruns (launched 2026-11-27): completion
| array | rows expected | rows written | failures |
|---|---|---|---|
| camera-anchored grid 8k (2126430-32) | 720 | 720 | 0 (all status OK) |
| camera-anchored 20k (2126433) | 320 | 320 | 0 |
| Tier 1 SMALL (2126429) | 810 | 810 | 0 |
| Tier 1 VOL + VOL25k (2126427-28) | 1,920 | 1,919 | task 134 TIMEOUT at 9 h; row 1072 missing |
| Tier 1 RW + RW900 (2126425-26 + fill 2137820) | 2,400 | 2,258 | all 60 RW900 tasks TIMEOUT at 14 h (5-7 of 8 rows each, ~2-2.8 h per fit vs 63 min in the smoke); 142 rows missing, all range 900 |
- Refills (driver skips written rows; same dirs, nothing overwritten): RW900 2368288 (tasks 241-300, 12 h), VOL row
  1072 2368289 (task 134, 6 h). Tier 1 collection waits for them; 02k_collect_tier1.R writes tier1_rows.csv into its
  working dir, so it will run from a new folder.
- Camera-anchored grid collected: 02l_collect_camanch_v3.R -> sim_results/camanch_v3_{region,rep}_rows.csv,
  camanch_v3_it20k_{region,rep}_rows.csv, camanch_v3_power_by_trend_detsites.csv, camanch_v3_power80_threshold.csv.
  - Null regions: mean estimate -0.22 %/yr, 1.0% of intervals exclude 0; coverage 0.99. REAL: bias -1.4 %/yr,
    coverage 0.917 (pre-fix 0.948); REAL_SPURIOUS 0.883 (0.913). R-hat > 1.05 in 5-8% of region estimates (pre-fix 4-7%).
  - 80%-power threshold (|true regional trend|, %/yr; logistic fit on 1,517 real-trend regions):
    50 detecting site-years 45 (pre-fix 37); 100 -> 29 (26); 250 -> 18 (17, extrapolated); 25 -> 80 (57).
- 08:04 sample: deer camonly chain 6 flat at 6.67 GB from 13 to 64 min; its finished siblings peaked at 14.0 GB, so
  the end step adds ~7.3 GB (chipmunk: 10.0 GB flat, > 16 at save; consistent). Projected peak at 150k + save:
  coyote c 17.8 + 7.3 = ~25 GB, deer c 14.5 + 7.3 = ~22 GB (both under the 28 GB line, 32G requested: NOT
  resubmitted); chipmunk c resubmits ~17 GB of 32G. Coyote/deer c unchanged since 07:05. Re-sample due ~11:15.

## 2026-12-07 — Hibernation windows (Roland; source table raw_cam_data_v4/hibernation_monthly_detection_rates_v4.csv)
- Windows (camera-days dropped by month x deployment latitude, bands [lo, hi) deg N; five species only; iNat unchanged):
  eastern chipmunk Dec-Apr everywhere; woodchuck (groundhog) <44 Nov-Feb, >=44 Oct-Mar; black bear <32 Jan-Feb,
  32-44 Dec-Mar, >=44 Nov-Mar; California ground squirrel 32-36 Nov-Dec, 36-40 none, 40-44 Nov-Feb, >=44 Oct-Mar
  (<32 none: not specified); rock squirrel <32 Dec-Feb, 32-40 none, >=40 Nov-Apr.
- refit_v4/build_umflist_v4_hib.R (fork of build_umflist_v4.R): drops the window days, re-forms the 10-day windows
  from each deployment's remaining inner days (consecutive kept days, full windows only), drops deployments left with
  no full window; yday scaling kept from umflist_v4. -> umflist_v4_hib.RDS, _2008_2025.RDS (uploaded),
  _hib_deployments.csv (per-deployment counts). All v4 deployments (not yet range-restricted):
  chipmunk 65,709 -> 52,205 deployments, window camera-days 2.23M -> 1.70M, detection-days 12,179 -> 12,019;
  groundhog -> 54,801, 1.68M, 1,619 -> 1,539; black bear -> 55,685, 1.81M, 24,442 -> 23,773;
  CGS -> 61,790, 1.99M, 5,978 -> 5,933; rock squirrel -> 61,753, 2.05M, 1,201 -> 1,170.
- v4_bundle_sbatch.sh: env overrides UMF / BTAG / MASK / CAMDIR / YS / YE / WTAG (defaults = original build);
  non-default tags write step 4 to diagnostics_<BTAG>_<WTAG>/ (first submission 2368610-14 cancelled while PENDING:
  it would have overwritten diagnostics/collinearity_<sp>.csv; nothing ran). HIB_REPORT=1 runs refit_v4/hib_report.R
  (in-range removal counts + per-year share in window, from the unwindowed cache).
- Windowed bundles (2021-2025, tag v4h): chipmunk 2368625, CGS 2368626, groundhog 2368627, black bear 2368628,
  rock squirrel 2368629 -> bundles/<sp>_v4h_v3_win5, forSPO_v4h, hib_report/.
- Next: chipmunk + CGS camonly windowed (new root, 12 x 150k), then chipmunk c windowed (32G). Unwindowed v4 chipmunk
  and CGS chains kept as the "no hibernation window" comparison.
- Pending (Roland): deer abundance tail -- sites with fitted lambda > 100 in v3 deer pilot c (location, state, year,
  covariates in SD units, largest linear-predictor term); same on v4 deer c when it finishes.

## 2026-12-08 — Hibernation-windowed bundles (v4h, 2021-2025): built; removal report
- All five bundles built (bundles/<sp>_v4h_v3_win5); assert_shared_scales PASSED on each. Jobs 2368625/26/27/29 show
  FAILED (exit 4) only because Step 4 returned STOP; black bear 2368628 PASSED. Step 4 (diagnostics_v4h_win5/):
  - chipmunk: MWMT-MCMT camera |r| 0.828, VIF 10.80; iNat 0.865, VIF 10.01 (unwindowed v4 0.806 / 10.75) -- the
    2026-11-26 ruling (chipmunk runs as is) applies.
  - CGS: iNat MWMT-CWD 0.859 (unwindowed 0.859) -- the 2026-12-02 ruling (CGS runs as is) applies.
  - groundhog: iNat MWMT-MCMT 0.819, VIF 8.09. rock squirrel: camera MWMT-MCMT 0.882, VIF 17.98 (largest seen);
    iNat 0.879. No ruling yet for these two (fleet species; needed before their fleet fits, not for the pilots).
- hib_report/ (in-range camera sites of the 2021-25 bundle; "camera-days" = days in full 10-day windows):
  | species | deployments removed | camera-days removed | detection-days removed | detecting deployments removed |
  |---|---|---|---|---|
  | eastern chipmunk | 1,512 of 12,145 | 50,920 of 434,010 (11.7%) | 28 of 9,010 | 12 of 1,310 |
  | woodchuck | 1,714 of 12,262 | 98,250 of 425,540 (23.1%) | 48 of 994 | 14 of 369 |
  | black bear | 3,297 of 26,322 | 169,940 of 1,038,940 (16.4%) | 281 of 13,886 | 76 of 4,301 |
  | CGS | 197 of 12,592 | 17,510 of 513,080 (3.4%) | 36 of 5,000 | 9 of 754 |
  | rock squirrel | 323 of 3,993 | 13,180 of 140,000 (9.4%) | 15 of 664 | 5 of 197 |
  Share of inner camera-days inside the window, 2021 / 2022 / 2023 / 2024 / 2025:
  chipmunk 0.115 / 0.083 / 0.126 / 0.125 / 0.117; woodchuck 0.175 / 0.144 / 0.236 / 0.238 / 0.233;
  black bear 0.181 / 0.157 / 0.147 / 0.149 / 0.157; CGS 0.030 / 0.023 / 0.020 / 0.043 / 0.042;
  rock squirrel 0.192 / 0.114 / 0.072 / 0.076 / 0.059. (2016-20 shares in hib_report/<sp>_win5_by_year.csv.)
- build_v4_pilot_dirs.R + build_v4_dirs_sbatch.sh: env BTAG / MASK (defaults v4 / v4u = unchanged). Windowed run
  root HPC_v4h, smokes smoke_v4h: chipmunk c + camonly (2380562, built; C_ctr 3.0550 as unwindowed; feature levels
  2,188 / 6,697 / 1,748), CGS camonly (2380566). submit_v4h_pilot.sh (camonly | c) submits 12 x 150k + 10k after
  smokes: camera-only first, then chipmunk c at 32G.

## 2026-12-08 — v4 pilot summaries (7 finished runs) and item 3 check run, against the v3 pilot
refit_v4/report_pilot_v4_vs_v3.R -> refit_v4/pilot_v4_vs_v3_table.csv (pulled rds: refit_v4/pilot_summary_v4_pull/,
refit_v3/check_r3_summary_pull/). year_beta %/yr [95%]:
| species, version | v3 pilot (HPC_r2) | item 3 (HPC_r3, feature) | v4 (HPC_v4) |
|---|---|---|---|
| coyote c | +7.65 [+4.71, +10.64] | +7.84 [+4.86, +10.87] (4 x 40k) | running |
| coyote camonly | +2.50 [-0.23, +5.43] | +2.29 [-0.41, +5.25] (4 ch) | +0.79 [-0.80, +2.56] |
| deer c | -0.92 [-3.78, +1.75] | -1.01 [-3.92, +1.67] (4 x 40k) | running |
| deer camonly | -1.70 [-5.07, +1.40] | -1.48 [-4.86, +1.61] (4 ch) | -1.73 [-4.41, +0.76] (11 ch) |
| chipmunk camonly | +0.52 [-3.96, +5.36] | -- | -0.31 [-4.48, +3.87] |
| moose c | -3.66 [-14.87, +7.85] | -- | +7.40 [-1.64, +18.11] |
| moose camonly | -5.44 [-19.72, +7.67] | -- | +3.30 [-5.41, +13.84] |
| CGS c | -- | -23.6 [-35.6, -0.8] NOT CONVERGED | -0.49 [-5.55, +4.06] |
| CGS camonly | -- | +17.7 [-3.4, +45.4] | -0.59 [-6.37, +5.20] |
- theta1 v4: moose c 0.80 [0.63, 0.99] (v3 0.50 [0.37, 0.65]); CGS c 1.50 [1.32, 1.70] (CI above 1 -> camera-only gate;
  camera-only agrees: both span 0).
- Item 3 CGS c: year_beta R-hat 1.22, ESS 40; chain 4 sits at -4.1 %/yr, the other 11 at -24.8 to -26.3 %/yr (the
  bimodality seen in the fleet CGS fit). v4 CGS c converged (R-hat 1.000, ESS 27,067).
- Item 3 feat_beta (cloglog detection, reference none), c / camonly: coyote trail_road +0.27 [0.22, 0.32] / +0.29,
  unknown_other +0.07 [0.00, 0.14] / +0.08; deer trail_road +0.20 [0.16, 0.23] / +0.20, unknown -0.11 [-0.15, -0.07];
  CGS trail_road -0.62 [-1.00, -0.24] / -0.52, unknown -0.63 [-1.10, -0.16] / -0.49.
- Item 3 interval width vs v3 c: coyote 6.00 vs 5.93 %/yr (+1%), deer 5.58 vs 5.53 (+1%). Joint - camonly gap:
  coyote +5.55 (v3 +5.15), deer +0.47 (v3 +0.78).
- Item 3 CGS posterior correlations: log_pop-log_pop_sq -0.62 (c) / -0.71 (camonly); MWMT_effect-CWD per cell median
  -0.12 (10-90% -0.18 to -0.09, max |r| 0.63), field mean vs CWD effect -0.19; MWMT-MCMT pooled within-cell -0.06.

## 2026-12-08 — memory re-sample; deer abundance tail started
- sstat: coyote c 17.8 GB, deer c 14.5, chipmunk c 10.0 -- unchanged since 12-07 07:05 (flat; projections ~25 / ~22 /
  ~17 GB of 32G stand; no resubmit). Coyote c at bar 27/55 after 2d10h, deer c 31/55: both on pace for their walls.
- Deer abundance tail: refit_v3/deer_tail_sites.R (+ deer_tail_sbatch.sh), job 2380734 on v3 deer pilot c (HPC_r2)
  -> /share/rwkays/rwkays/refit_v3/deer_tail/: per-site posterior lambda, sites > 100 with coordinates, year,
  covariates (SD units), posterior-mean term contributions to eta, largest term (cell intercept measured from its
  mean over cells). Same script on v4 deer c when it finishes (RUN_ROOT=refit_v4/HPC_v4).

## 2026-12-08 — Roland's rulings: woodchuck / rock squirrel collinearity; window comparison widened
- Collinearity: woodchuck (groundhog) and rock squirrel run as is (same ruling as chipmunk). In their FLEET fits report
  the posterior correlation between the MWMT and MCMT effects and their R-hat and ESS. Rock squirrel: if |r| > 0.85 or
  either term has R-hat > 1.05, STOP and report before reporting its trend.
- Window comparison: add woodchuck and rock squirrel, camera-only, with and without the hibernation window, 12 x
  150,000 + 10,000; run them BEFORE the chipmunk version c windowed run. Report year_beta with/without for each.
- Done: unwindowed v4 bundles groundhog 2381314, rock squirrel 2381315 (camera cache forSPO_v4b, since forSPO_v4
  already holds the HIB_REPORT reference caches and the script refuses to overwrite); camonly dirs + smokes:
  HPC_v4 2381316 (after the bundles), HPC_v4h 2381317. C_ctr from C_win5_used.csv: groundhog 2.3791, rock squirrel
  2.5812 (no v3 ridge value). submit_v4h_pilot.sh: modes camonly (chipmunk, CGS, groundhog, rock squirrel windowed),
  nowin (groundhog, rock squirrel unwindowed, HPC_v4, record pilot_v4_extra_submitted.txt), c (chipmunk, after both).
  Walltimes for the two new species from their smoke s/iter.

## 2026-12-08 — Roland: hibernators windowed ONLY (supersedes the same-day woodchuck / rock squirrel addition)
- "Hibernators run with the hibernation window only. No new unwindowed runs for any species. The only with/without
  comparisons are the existing unwindowed chipmunk and CGS runs against their windowed reruns." Collinearity ruling
  (woodchuck / rock squirrel run as is; MWMT-MCMT posterior r, R-hat, ESS reported in their fleet fits; rock squirrel
  stop if |r| > 0.85 or R-hat > 1.05) stands.
- Cancelled while PENDING (nothing ran): unwindowed bundles 2381314-15, HPC_v4 dirs 2381316. Already finished, kept,
  no chains to be submitted: HPC_v4h groundhog / rock squirrel camonly dirs + smokes (2381317, 2381425-26).
- submit_v4h_pilot.sh back to chipmunk + CGS. Smokes passed (300 iterations, 0 non-finite, feat_beta + year_beta
  present). Submitted 2382829-2382864 (pilot_v4h_submitted.txt): chipmunk camonly 12 x 16G 0-18:00, CGS camonly
  12 x 16G 0-17:00, then chipmunk c 12 x 32G 2-18:00.

## 2026-12-08 — Deer abundance tail, v3 deer pilot c (2380734, 2382880)
- 42 of 12,152 camera site-years have posterior-mean lambda > 100, ALL in grid cell 907: Big Pine Key area, lower
  Florida Keys (24.70 N, 81.38 W; Key deer range), 2023 (11), 2024 (10), 2025 (21). lambda posterior mean ~5,300,
  median ~4,080, 95% 1,050-16,900; the next-largest site-years are far below 100.
- Covariates (SD units, identical across the 42): MCMT +2.79 (warmest winter of any camera site; next highest
  2.70), MWMT +1.41, wetland +5.73, pa_strict +4.43, log_dist_water -2.33, rugged -2.06, log_pop +0.16.
- Linear predictor 8.3 = cell intercept +4.78 (+4.92 above the mean intercept over cells, the LARGEST term)
  + MCMT x MCMT_effect[907] +3.48; every occ_beta term is within +/-0.3.
- Data: 41 of 42 site-years detect deer; 194 of 207 ten-day windows (0.94; national 0.67). The cell's three CAR
  neighbours (900, 906, 908) hold no cameras.
- Cause: with near-universal detection, occupancy psi = 1 - exp(-lambda) is ~1 for any lambda above ~5, so the data
  put no upper bound on lambda there. The cell intercept and the cell's MCMT slope drift upward, limited only by the
  CAR prior with no camera-informed neighbours, and the MCMT term is multiplied by the most extreme MCMT value in
  the data. The tail is an unidentified direction of the posterior, not an abundance estimate. Model unchanged.
- To do: same script on v4 deer c when it finishes (RUN_ROOT=refit_v4/HPC_v4).

## 2026-12-08 — Tier 1 v3 reruns collected (refills 2368288 RW900, 2368289 VOL row 1072 both COMPLETED)
- Pulled the 143 refill rows (RW 142, VOL 1) into sim_results/tier1_out_v3_{RW,VOL}: RW 2,400, VOL 1,920, SMALL 810
  rows; 5,130 OK, 0 errored.
- 02k_collect_tier1.R run from the new folder sim_results/tier1_v3_collect/ (args ../tier1_out_v3_RW ../tier1_out_v3_VOL
  ../tier1_out_v3_SMALL) -> tier1_rows.csv, tier1_summary.csv. (I ran it twice in that folder minutes apart on the same
  inputs; the second run rewrote the two files with identical content.)
- year_beta, all replicates, pooled over design cells (effect = true year_beta on the model scale):
  | block | effect | reps | detection rate | coverage | bias %/yr | median CI width %/yr | share ESS < 100 |
  |---|---|---|---|---|---|---|---|
  | RW | -0.15 / -0.05 / -0.02 / 0 | 600 each | 0.965 / 0.688 / 0.277 / 0.025 (FPR) | 0.885 / 0.938 / 0.955 / 0.975 | +0.52 / +0.34 / +0.17 / -0.10 | 6.4 / 6.3 / 5.9 / 5.6 | 0.42-0.48 |
  | SMALL | -0.10 / -0.05 / 0 | 270 each | 0.633 / 0.304 / 0.030 | 0.952 / 0.967 / 0.970 | -0.36 / +0.20 / +0.03 | 14.6 / 13.3 / 11.9 | 0.05-0.09 |
  | VOL | -0.15 / -0.05 / -0.02 / 0 | 480 each | 0.925 / 0.512 / 0.142 / 0.021 | 0.887 / 0.940 / 0.954 / 0.979 | +1.14 / +0.96 / +1.10 / +1.58 | 10.4 / 9.5 / 8.5 / 8.0 | 0.75-0.83 |

## 2026-12-08 — Tier 1 v3 follow-up (Roland; collected rows only): 02k_tier1_followup.R
- CORRECTION to the 12-08 table above: the "effect" levels are already %/yr (true year_beta = -15, -5, -2, 0 %/yr in
  RW and VOL; -10, -5, 0 in SMALL), not model-scale values. Detection below = interval excludes 0 AND correct sign.
- 80%-power threshold (|true trend| %/yr; logistic fit on log|trend| x log detecting camera site-years), at the
  block's 10 / 25 / 50 / 75 / 90% detecting site-years: RW (403 / 545 / 656 / 893 / 1,088) 9.3 / 7.0 / 6.0 / 4.6 / 4.0;
  VOL (79 / 146 / 412 / 1,088 / 2,325) 15.7 (extrap.) / 11.8 / 7.5 / 5.0 / 3.7; SMALL (14 / 30 / 74 / 187 / 479)
  extrapolated below 187 site-years (10.6 at 74), 7.0 / 5.5 at 187 / 479.
- VOL bias: ESS >= 100 +0.28 %/yr (385 reps), ESS < 100 +1.43 (1,535). The excess sits in the three cells with 1,000
  camera sites and >= 5,000 iNat records (5, 20, 100 records per site): bias +2.5, +6.1, +7.4 %/yr (null +2.1, +5.1,
  +17.1), 359 of 360 replicates ESS < 100, median ESS 19, coverage 0.88. The other 13 cells: bias +0.24 overall,
  +0.23 for their 1,176 ESS < 100 replicates and +0.29 for 384 ESS >= 100, coverage 0.95. So the bias is not a
  property of ESS < 100 as such; it is confined to small camera networks with heavy iNat volume, where every replicate
  also mixes badly. Spearman(records per site, bias) over all VOL replicates 0.03 (the effect is in those cells only).
- Bug in my first run: tier1_v3_vol_bias_by_records_per_site.csv read the summarised bias in its split columns;
  renamed to ..._BUGGY_20261208.csv (not deleted); corrected table ..._v2.csv.

## 2026-12-08 — Scrub of per-site files from refit-covariates-v3 history (Roland; NOT pushed)
- Removed from every commit in origin/main..refit-covariates-v3 (git filter-branch --index-filter git rm --cached):
  refit_v4/umflist_v4_hib_hib_deployments.csv (added in 28dd3f2) and
  refit_v3/deer_tail_pull/white-tailed_deer_v2u_v3_win5_c_sites_gt100.csv (added in 8cc4c63). Both kept on disk,
  untracked (checksums unchanged). Old tip kept as local branch backup/refit-covariates-v3-pre-scrub-20261208
  (contains both files: never push it). New tip of the rewritten history: ad53a4b; tree differs from the old tip only
  by the two files.
- FOUND: origin already holds refit-covariates-v3 at 28dd3f2 (pushed 2026-12-07 20:45), so both files are public
  on GitHub now. Replacing it needs a force push (Roland), and GitHub keeps the old commits reachable by SHA until
  purged.
- .gitignore: refit_v4/*deployments*.csv, refit_v3/deer_tail_pull/, plus general per-site / per-deployment patterns
  (*deployments*.csv, *_sites_*.csv, *site_years*.csv, *_coords*.csv, *coordinates*.csv, *_private/, ...).
- Scan of every data file added or modified in origin/main..refit-covariates-v3 and origin/main..stream-sims (header
  of each committed version; binary data files: none): no other file with latitude, longitude, deployment id or site
  coordinates. Near miss: refit_v3/repeat_sites_out{4,5}/array_name_map.csv (28dd3f2): WI project ids + subproject
  names, no coordinates. Already on origin/main (not touched): table_zero_night_deployments.csv (deployment_id,
  project_id, latitude, longitude), table_deployment_change.csv and *_psi_snapshots*.csv (site_id, lon, lat),
  table_array_change.csv (project_id, lon, lat).
