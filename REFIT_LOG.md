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
