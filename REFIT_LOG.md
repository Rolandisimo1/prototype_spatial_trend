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
