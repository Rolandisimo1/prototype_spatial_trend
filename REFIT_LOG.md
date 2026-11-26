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
