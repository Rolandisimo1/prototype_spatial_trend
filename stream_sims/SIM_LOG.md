# stream_sims — SIM_LOG

What each data stream adds to trend detection, and how much bias each tier (Tier A/B/C) can absorb.
Spec: `../../PROMPT_claude_code_stream_value_simulations.md` (Roland, 2026-11-28). "Tier 1" is the separate global-power
simulation and is never used as a name here.

## 2026-11-28 — Stage 1 set-up

- **Branch and folders.** Git branch `stream-sims`, made from `main` (55600a9) as a worktree of the
  prototype_spatial_trend repo at `data_integration_arielle/stream_sims_wt/`. The project lives in `stream_sims_wt/stream_sims/`.
  A worktree keeps `refit-covariates-v3` checked out and untouched in the main folder. On Hazel the project goes in
  `~/isdm/stream_sims/`; jobs read and write under `/share/rwkays/rwkays/stream_sims/`.
- **Hazel limits.** Normal QOS, at most 200 concurrent jobs, while the v3 pilot runs. Hazel's normal QOS caps a user at
  1,000 submitted jobs and 1,024 CPUs, so the 200 cap is ours, enforced with `%N` array throttles.
- **TMB is available** in the rsstu `HPC/conda_envs/plotting_env` (TMB, RcppEigen, Matrix, sf, terra). It is not in
  `nimble_env`. Stage 2 uses `plotting_env`.
- **Lower-48 grid.** The fleet grid50: 3,322 cells, EPSG:5070, 50 km, top-left corner (-2925000, 3260000). Cell IDs and
  centroids come from the fleet34 iNat grid (`footprints/l48/inat_grids/`), which carries x50/y50.
  Tier B units are the fleet `cell100` (2×2 cell50). Tier C units are EPA/CEC Level II ecoregions (downloaded 2026-11-28 to
  `geospatialdata/epa_na_ecoregions_level2/`), assigned to each cell50 by its centroid, or by the nearest polygon for
  coastal centroids.
- **Ranges.** The fleet34 union masks (`in_union`) for the five lower-48 species, from
  `output/inat_grids_union_fleet34/<sp>_union_cells.csv`. This is the mask the fleet fits use.
- **10-yr window: 2016–2025.**

## Footprints, lower 48 (Actual anchor) — `R/s1_footprint_l48.R`, `R/s1_units_l48.R`

- **Cameras.**
  - The fleet deployments: `raw_cam_data/combined_deployments_all.csv`, the 2025-08-23 build.
  - Plus open Wildlife Insights deployments in the L48 grid from the WI export reconstruction.
    Of 165,542 WI deployments that fall in the grid:
    - 60,345 are dropped as embargoed;
    - 21,611 are dropped because their project is already in the fleet file. The fleet carries Snapshot USA 2019–2020 by
      name and some WI projects as `NS_<id>`; both are matched.
    - 3,305 are dropped for QC flags.
    - 86,726 are kept.
  - Year comes from the deployment start date.
- **Snapshot USA parity anchor: 2,099 sites per year,** the mean of 2019–2025.
  - 2019–2023 come from the data-release csv. The file is named 2019-24, but its 2024 rows are a single mislabelled 2023
    site.
  - 2024–2025 come from the WI projects "Snapshot USA 2024/2025".
  - WI holds only part of 2019–2020 (1,024 and 1,172 sites, against 1,464 and 1,441 in the release), so WI was not used
    for those years.
- **iNat.** The fleet34 iNat grid: records per species and the total mammal records ("effort") per cell50-year.
- Camera sites per year in the lower 48: 2,577 in 2016, rising to 10,012 in 2025. Cells with cameras: 196, rising to 651.
- All-mammal iNat records per year: 23,518, rising to 304,573.

| species | Tier A cells | Tier B cell100 | Tier C L2 units | L2 units ≥10 cells | camera cells/yr | iNat records/yr |
|---|---|---|---|---|---|---|
| coyote | 3,305 | 888 | 21 | 20 | 366 | 5,799 |
| white-tailed deer | 2,860 | 786 | 20 | 19 | 260 | 18,516 |
| eastern gray squirrel | 1,710 | 496 | 17 | 15 | 192 | 18,181 |
| bobcat | 3,184 | 869 | 21 | 20 | 357 | 1,778 |
| fisher | 445 | 144 | 13 | 6 | 74 | 147 |

## Footprints, Atlantic Forest — `footprints/af/` (subagent; numbers spot-checked and all re-derived in `R/s1_check.R`)

- **Boundary.** The IBGE biome Mata Atlântica, Brazil only: 1,106,843 km².
  - The wider Olson definition adds about 9% of area in Paraguay and Argentina, but only 508 WI deployments against 5,962,
    so it was not used.
  - Tier C units are the 14 Olson 2001 ecoregions; 5 of them hold 86% of the area.
- **Grid.** ESRI:102033 (South America Albers equal-area), 50 km, **461 cells**. A cell is kept if the AF covers ≥50% of
  it, or ≥50% of its Brazilian land; the second rule keeps 21 coastal and border cells.
- **Brazilian WI count.** `country_code=='BRA'` gives 5,826. Assigning country from coordinates gives 19,738. Roland's
  17,978 is the QC-passed `country_from_coordinates` count in `cleaning_outputs/wi_deployments_cleaned.csv.gz`, reproduced
  exactly.
- **AF cameras.**
  - 6,836 valid deployments. 2016–2021 had 5–152 a year in 3–13 cells; 2022–2025 had 711–2,058 a year in 41–76 cells.
  - No cell has cameras in all 10 years.
  - **77% of the valid AF deployments are embargoed**, and nearly all of 2024–2025. Non-embargoed deployments number 246 in
    2024 and 372 in 2025. This is OPEN QUESTION Q1.
- **AF iNat.**
  - Mammal records per year: 671 in 2016, rising to 7,593 in 2024. Cells with records: 142, rising to 320.
  - The global file ends in May 2025, so 2025 holds only 487 records. DECISION: 2025 effort per cell is set to the 2024
    value × the 2023→2024 growth ratio.
  - 18% of records have obscured coordinates.
- **Picks** (`af_species_picks.csv`, reasons in `AF_FOOTPRINT_NOTES.md`). Counts are camera deployments detecting / iNat
  records, 2010–2025:
  - generalist: *Cerdocyon thous* (727 / 582);
  - ungulate: *Dicotyles tajacu* (1,280 / 100);
  - vocal arboreal: *Alouatta guariba* (7 / 831);
  - wide-ranging carnivore: *Puma concolor* (1,252 / 266);
  - low density: *Panthera onca* (254 / 21, 16 cells).
  - Synonyms merged: Pecari→Dicotyles, Mazama gouazoubira→Subulo, A. clamitans→A. guariba, and WI "M. americana" in the
    AF→M. rufa.
  - No AF species is strong in both streams.
  - Ranges come from the IUCN polygons in `geospatialdata/mammalranges/data_0.shp`. AF cells in range: fox 461, peccary 454,
    howler 363, puma 461, jaguar 74.

## Footprints, borrowed streams — `footprints/borrowed/` (subagent, accessed 2026-11-28)

- **Acoustics: BirdWeather fixed stations with a detection in the last 12 months.**
  - L48: 10,872 stations, 3.5 per 50 km cell, in 42% of cells.
  - Brazil: 73. Atlantic Forest: 58, 0.13 per cell.
  - The network is young: 58 stations active in 2021, 7,666 in 2025.
  - DECISION: the Actual anchor uses the real station layout and its growth by year. In the AF that is effectively no
    network, so the AF acoustic value shows only at the Parity anchor and in the break-even sweep.
- **eDNA frame.**
  - USGS NWIS active surface-water sites: 15,464 in the L48 (79% of cells). NEON aquatic sites: 29 (too sparse alone).
  - ANA operating river stations: 10,840 in Brazil, 5,081 in the AF (98% of cells). The inventory downloads without a login
    from HidroInventario. DECISION: use the ANA network itself, so no L48-density fallback is needed.
  - DECISION: one eDNA sample per site per year at the Actual anchor. Detection probability = 1 − (1 − fp)·exp(−q·λ), with
    fp = 0.02.
- **Harvest: states reporting by county, and counties.**
  - deer: 23 states, about 1,750 counties;
  - bobcat: 13 states, up to 975 counties;
  - coyote: 4 states, about 170 counties;
  - fisher: 2 states (MN, NY), up to 149 counties;
  - gray squirrel: 0 states.
  - About a third of the harvest rows rest on low-confidence sources; each row carries a confidence tag.
  - DECISION: harvest is simulated only on the counties that report by county. Gray squirrel is excluded from harvest.

## Applicability matrix — `design/applicability_matrix.csv` (reason for every cell)

| species | camera | iNat | acoustic | harvest | eDNA |
|---|---|---|---|---|---|
| coyote | Y | Y | Y | Y (170 counties) | Y |
| white-tailed deer | Y | Y | N | Y | Y |
| eastern gray squirrel | Y | Y | Y (classifier coverage unverified) | N (no county reports) | Y |
| bobcat | Y | Y | N | Y | Y |
| fisher | Y | Y | N | Y (MN, NY) | Y |
| *Cerdocyon thous* | Y | Y | N | N (hunting illegal, Lei 5.197/1967) | Y |
| *Dicotyles tajacu* | Y | Y | N | N | Y |
| *Alouatta guariba* | Y (near blind: 7 deployments) | Y | Y | N | N (rarely comes to ground water) |
| *Puma concolor* | Y | Y | N | N | Y |
| *Panthera onca* | Y | Y | N | N | Y |

- I could not fetch the BirdNET label list (the GitHub path has moved). Acoustics assumes a working classifier for coyote,
  gray squirrel and howler, and the report will say so.

## Truth and estimation decisions (Stage 1)

- **Covariate signs.** Only bobcat has a v3 single-stream GLM (`covariates_v3/bobcat_v3_camera_glm_coefficients.csv`).
  DECISION: fit the same camera GLM recipe for the other four L48 species in Stage 3. For the AF, fit a camera GLM per
  species on the rebuilt global covariates. For the howler, which has almost no camera data, fit an iNat GLM with the
  effort offset.
- **Species reporting rate (iNat) and camera r.** Calibrated so that expected species records and naive detection match
  the real totals for each species, region and year.
- **Combinations.** iNat alone has no unbiased stream, so its trend is not identified. It is listed as such and not fitted
  (30 estimable combinations for coyote, 14 for 4-stream species, 6 for AF species).
- **Fisher Tier C.** Reported only for the 6 Level II units with ≥10 range cells. The other 7 are listed as too small.
- **Detected.** The one-sided 95% interval excludes 0 in the true direction. Power is computed from cells pooled by true
  trend across replicates within a scenario.

## Fit-count estimate — `R/s1_fit_counts.R`, `design/fit_counts_by_species.csv`

- **Assumptions.**
  - 5 scenarios: a random species mean, plus −3, −3.5, 0 and +3 %/yr. 100 replicates.
  - Break-even: 6 volumes per added stream plus a reference fit, at −3%/yr and 0 only.
  - Sim 2: 6 magnitudes per bias, linear and step forms (classifier: step only), at 0 and −3%/yr, fitted on the baseline
    plus the biased stream.

| | Sim 1 Actual | Sim 1 Parity | break-even | Sim 2 | total |
|---|---|---|---|---|---|
| L48 | 43,000 | 8,000 | 14,200 | 58,800 | 124,000 |
| AF | 15,000 | 5,000 | 7,000 | 43,200 | 70,200 |

- Adding Stage 2 validation (541 fits) and the Stage 3 pilot (400 fits) gives **195,141 fits**.
- Cost: 3,252 / 9,757 / 32,524 core-hours at 1 / 3 / 10 minutes per fit. That is 16 / 49 / 163 h of wall time at 200
  concurrent jobs. The real per-fit time comes from Stage 2.

## Git

- `.gitignore` keeps the footprint csv/gpkg files local, because the repo is public. They contain deployment locations
  and embargoed-project counts. Scripts, notes, the design tables and this log are committed.

## 2026-11-28 — Roland's rulings on the Stage 1 questions

- **Q1, embargoed cameras.** Embargoed locations and effort are used for the footprint in BOTH regions, under the same
  rule. A public-only footprint runs as one sensitivity run in the Stage 3 pilot.
  - L48 rerun (`R/s1_footprint_l48.R`): of 165,542 WI deployments in the grid, 140,648 are kept, 53,922 of them embargoed.
  - Camera sites per year, all deployments: 2,665 in 2016, 12,634 in 2023, 17,041 in 2024 and 16,854 in 2025
    (cells: 200, 574, 811, 859).
  - Public only (column `public`): 2,577 in 2016 and 10,012 in 2025, unchanged from Stage 1.
- **Q2, parity.** Cameras, acoustic stations and eDNA sites at 2,099 a year. iNat and harvest stay at Actual.
- **Q3, break-even reference.** The extra Snapshot-sized year (2,099 random camera sites) goes in **year 10**.
- **Q4, noise.** Cell × year iid noise with SD 0.1 on log abundance in the truth. The spatial trend component has a
  marginal SD of 2%/yr.
- **Q5, howler.** Kept. The report will state that its camera + iNat baseline fails (the trend is not anchored).
- Proceed to Stage 2.

## 2026-11-28 — Brown howler replaced by the Brazilian squirrel (Roland)

- **Ruling.** Roland: howlers are too arboreal for standard camera trapping. The Brazilian squirrel becomes the small
  arboreal species, provided the WI and iNat data show enough camera detections.
- **Name check.**
  - MDD v2.5 accepts ***Sciurus brasiliensis*** (Gmelin 1788; subgenus *Guerlinguetus*; MDD id 1006709; Argentina,
    Brazil, Paraguay). It was split from *S. aestuans*. MDD notes the proposed move to genus *Guerlinguetus* and does not
    yet follow it.
  - WI and iNat use ***Guerlinguetus brasiliensis***.
  - WI also labels Atlantic Forest squirrels ***Sciurus aestuans***. That is the Guianan squirrel of Amazonia and the
    Guianas, the pre-split name, so in the AF those labels belong to *S. brasiliensis* and are merged.
  - *Callosciurus inornatus* (2 deployments) is an Asian species, treated as a misidentification and not merged.
  - In this project the species is called *Guerlinguetus brasiliensis* (= *Sciurus brasiliensis*, MDD v2.5).
- **Camera counts** (`footprints/af/scripts/s7_brazilian_squirrel.py`; same 60 s event and sensor-window filter as the
  other species):
  - WI *G. brasiliensis*: 429 deployments. WI *S. aestuans*: 54. Merged: **477 deployments in 48 cells** (56 projects),
    414 of them in 2016–2025.
  - 1,411 detection days and 1,855 independent events. Naive occupancy is 0.070 of the 6,836 valid AF deployments.
    Detection days per camera-night: 0.0029.
  - By year: 1–3 deployments in 2017–2021, then 96 (2022), 59 (2023), 101 (2024) and 152 (2025), in 14–27 cells a year.
- **iNat:** 1,842 records in 2010–2025 (1,680 in 2016–2025) in 139 cells, the most of any AF pick.
- **Verdict: enough data; no fallback species needed.**
  - Its 48 camera cells are fewer than the fox (87), puma (72) or peccary (68), but three times the jaguar's (16). It
    compares with the howler's 7 deployments in 1 cell.
  - It is the only AF pick that is strong in both streams.
  - Like every AF species, its camera data are almost all from 2022 onward.
- **Range.** The IUCN polygon uses the pre-split concept (`SCI_NAME` "Sciurus aestuans") and covers all 461 AF cells.
- **Applicability:** camera Y, iNat Y, acoustic Y, harvest N, eDNA Y.
  - Acoustic Y, with classifier coverage unverified, the same assumption made for eastern gray squirrel. With the howler
    gone, this is the only AF species with an acoustic stream.
  - eDNA Y at a low rate, as for gray squirrel.
- **Effects.**
  - The picks table is now built by script (`R/build_af_picks.R`) from the camera, iNat and range tables. The agent's
    hand-written version was truncated by a failed edit of mine and could not be restored, because it was never in git;
    every number in the rebuilt table comes from the source tables.
  - Fit count: AF 75,900, grand total **200,841**. The squirrel has 4 streams, against 3 for the howler.
  - The howler line in the applicability matrix is removed. The Q5 ruling ("keep the howler, report that its baseline
    fails") no longer applies.

## 2026-11-28 — Stage 2 build (TMB validation)

### Inputs (`R/build_inputs_l48.R` → `inputs/<sp>_l48.rds`, local and on Hazel `~/isdm/stream_sims/inputs/`)
- **Covariates.** The v3 5 km bands are transformed as in `v3_covariate_functions.R`, then averaged over land 5 km cells
  to 50 km. They are z-scored with the pooled mean and SD of the v3 bobcat camera GLM, so its coefficients apply.
  1–7 coastal cells per species with no land 5 km cell are filled with the range mean. A first build filled only the
  z-scores and left raw `log_pop` NA; that was fixed and rebuilt.
- **Adjacency and camera site-years.** Queen adjacency among range cells. Camera site-years pool deployments at the same
  site in the same year, with nights summed and capped at 365. Coyote has 86,988 site-years (62,351 public); fisher has
  16,508 (11,304).
- **Updated L48 footprint, all deployments** (camera cells/yr and sites/yr, 2016–2025 means):

  | species | camera cells/yr | camera sites/yr |
  |---|---|---|
  | coyote | 438 | 8,667 |
  | white-tailed deer | 323 | 6,282 |
  | gray squirrel | 230 | 4,906 |
  | bobcat | 425 | 8,463 |
  | fisher | 93 | 1,649 |

### Truth calibration
- **Camera moments** (`R/cam_moments_l48.R`, fleet detections, site-years 2016–2025 in range). m1 is the share of
  site-years with any detection; m2 is detection nights per camera night.

  | species | m1 | m2 |
  |---|---|---|
  | coyote | 0.421 | 0.0411 |
  | white-tailed deer | 0.797 | 0.2711 |
  | gray squirrel | 0.545 | 0.1941 |
  | bobcat | 0.161 | 0.0099 |
  | fisher | 0.079 | 0.0027 |

- **RN calibration.** The RN truth's b0 and r are solved exactly at each species' own camera layout, using
  P(no detection) = exp(−λ(1 − (1 − r)^K)) and E[nights detected / K] = 1 − exp(−λ r). The simulated moments match the
  targets: for example bobcat 0.160 / 0.0097 against 0.161 / 0.0099.
- **Field truth.** The spatial field is a proper CAR (ρ 0.99) scaled to SD 1.0 (my choice, logged). The trend field is
  a proper CAR scaled to SD log(1.02) and centred. Cell × year noise has SD 0.1.
- **iNat population factor — DEVIATION, needs Roland's confirmation.** Read literally ("λ × human population × …
  effort"), the factor is (1 + people/km²)^1. That puts 56–76% of each species' expected records in 10 cells, against
  18–47% in the real records (13–26% with effort alone), because effort already scales with people.
  - A quasi-Poisson GLM of real records on log_pop with the effort offset gives exponents of:
    - coyote 0.017;
    - deer 0.092;
    - gray squirrel 0.193;
    - bobcat −0.070;
    - fisher 0.026.
  - The truth uses these empirical exponents (`design/inat_bpop_l48.csv`). The fit estimates its own exponent either
    way.

### Estimation model (`tmb/stream_model.cpp`, `R/sim_core.R`)
- **Structure.** Shared log λ[i,t] = b0 + Xβ (the 15 v3 GLM terms) + s_i + θ_i·τ_t + ε_it.
  - s and θ − μ have near-ICAR priors: precision τ(D − W + 0.01 I); isolated cells are iid.
  - ε is iid. All three are random effects (Laplace).
- **Likelihoods.**
  - Camera: RN, truncated at the Nmax that covers the largest true site abundance with P < 1e-8.
  - iNat: Poisson with the effort offset, a population exponent and the iNat-only year term γ_t (γ_1 = 0).
  - Acoustics, harvest and eDNA are coded but stay off until Stage 3.
- **Uncertainty.** 1,000 draws from the Laplace joint precision (`sdreport(getJointPrecision = TRUE)`, sparse
  Cholesky). Tier A = θ_i. Tiers B, C and national = abundance-weighted means of θ with weights exp(b0 + Xβ + s), per
  draw.
- **Local smoke tests** (laptop, one replicate at −3%/yr):
  - fisher: 24 s per fit;
  - bobcat: 250 s per fit, 8.3 GB peak memory;
  - bobcat 95% coverage: national and Tier C covered, Tier B 0.80, Tier A 0.79. One replicate is not a test, so this is
    being checked with 100 replicates per scenario (job below).

### Stage 2 jobs (normal QOS, ≤ 100 concurrent; ids in `/share/rwkays/rwkays/stream_sims/submitted.txt`)
- **2138621, dumps (43 tasks).** Regenerates the simulated data of NIMBLE rows: Tier 1 RW 1621–1623 (range 300,
  window 0.6, 9,000 cameras, 20,000 records, −5%/yr) and camera-anchored grid rows 321–340 (3,000 cameras) and 561–580
  (9,000 cameras). Both grid cells are REAL, 20,000 records.
  - Method: the drivers' own set-up code is evaluated unchanged, and the replicate function is run verbatim up to the
    simulation step (`R/dump_nimble_sim.R`). The realised counts are recorded and checked against the NIMBLE rows.
- **2138624, compile.** Compiles both templates in the rsstu `plotting_env`.
- **2138625, mirror fits.** `tmb/mirror_v3.cpp` reproduces the NIMBLE likelihoods: cloglog occupancy with
  per-occasion detection, NB iNat over sub-cells via θ0 + θ1·log Σ exp(η), ICAR fields on cell100, and the camera-anchored
  regional terms for the grid. It isolates Laplace against MCMC on identical data for the 30% rule.
  - year_beta and year_var are flat in the mirror. Their NIMBLE prior N(0, σ), σ ~ U(0, 2), has a marginal density
    that is unbounded at 0 and unusable in a mode-based fit.
- **2138626, recovery.** Bobcat, camera + iNat, 5 scenarios × 100 replicates.

## 2026-11-29 — Stage 2 recovery: two fixes and a variant
- **Bug (fixed): posterior draws centred on one cell.** The TMB joint precision repeats parameter names (one `theta` per
  cell), so taking the mode by name gave every cell the first cell's value. Draws now use `last.par.best` by position,
  with an order check (`draw_joint()` in `R/sim_core.R`). First bobcat array 2138626 was cancelled: part of it started
  before the fix reached Hazel, and 5 tasks ran out of memory at 12G.
- **Under-coverage after the fix.** Local test, fisher, 20 fits: 95% coverage of 85% (Tier A), 87% (Tier B), 86% (Tier C) and 90% (national).
  - The misses cluster in whole fits: when the national trend misses by 3–5 %/yr, every cell misses with it.
  - Bobcat, one fit: the estimated scale of the trend field was 0.0215, against 0.039 implied by the true field. With
    the scale fixed at the truth, coverage was 96% (Tier A) and 96% (Tier B) (`tests/t03_oracle_sigma.R`).
- **Variant: integrate over the trend-field scale** (`hyper_int = TRUE`, env `HYPER=1`). The fit is repeated at 7
  values of log σ_u (mode − 2 to + 3 SE, minimum SE 0.25). Each value is weighted by its Laplace marginal likelihood
  and the draws are mixed.
  - Local test, fisher, 20 fits: 88% (Tier A), 89% (Tier B), 87% (Tier C) and 95% (national).
  - Cost: about 8 times a plain fit.
  - Implementation changes: cold starts, because a warm start made refits about 50 times slower; refits capped at 200
    iterations and 300 evaluations, because one low-σ refit ran 352 s against 16 s; one AD tape held in memory at a time.
- **Next:** 100 replicates × 5 scenarios, plain and integrated, for bobcat and fisher on Hazel. The submission is
  waiting on Hazel re-authentication.

## 2026-11-30 — Stage 2 results (checked by `R/s2_check.R`)
- **Mirror vs NIMBLE, same data** (43 datasets; all data matched the NIMBLE rows exactly). The ratio is TMB SD / NIMBLE SD;
  the stop rule triggers below 0.769. No ratio fell below it.

  | comparison | ratio median | ratio range |
  |---|---|---|
  | Tier 1 year_beta | 1.15 | 1.08–1.17 |
  | Tier 1 total_var_beta | 1.02 | — |
  | Grid regional trend, 3,000 cameras | 1.00 | 0.86–3.91 |
  | Grid regional trend, 9,000 cameras | 0.98 | 0.82–4.35 |

  - Regional 95% coverage: TMB 0.944 / 0.944, NIMBLE 0.929 / 0.952 (3,000 / 9,000 cameras).
  - Regional detection rate: TMB 0.159 / 0.294, NIMBLE 0.151 / 0.270.
  - 4 of the 40 grid mirror fits did not converge (no SE).
- **Stream model recovery, camera + iNat, 95% coverage** (5 scenarios × up to 100 reps):

  | run | fits | Tier A | Tier B | Tier C | national | median fit time |
  |---|---|---|---|---|---|---|
  | bobcat, plain | 392 | 0.854 | 0.872 | 0.927 | 0.949 | 21 min |
  | fisher, plain | 495 | 0.859 | 0.871 | 0.873 | 0.927 | 1.4 min |
  | fisher, σ_u grid | 486 | 0.884 | 0.893 | 0.891 | 0.918 | 10.5 min |

  - Bobcat σ_u grid: infeasible as built, with 3 h timeouts and 33 GB peak memory.
- **Calibration fix.** Fisher m3 replicate 56 had a field draw for which no RN truth reproduces the real camera moments
  (needs r → 0). Fields are now redrawn until calibration succeeds (≤ 20 tries; `attempts` recorded). Draws that
  calibrated first time are unchanged, so existing fits stay valid.

## 2026-11-30 — eDNA dropped (Roland: simplify Stage 3)
- eDNA is no longer simulated or fitted. `design/applicability_matrix.csv` keeps its edna column as the Stage 1
  assessment; `R/s1_fit_counts.R` now uses camera, iNat, acoustic and harvest only. The eDNA likelihood stays in
  `tmb/stream_model.cpp` switched off (`use_ed = 0`).
- Fit counts are recomputed:

  | | before | now |
  |---|---|---|
  | L48 | 124,000 | 91,500 |
  | AF | 75,900 | 55,400 |
  | Stage 3 coyote pilot | 400 (4 combos) | 300 (3 combos: baseline, + acoustic, + harvest) |
  | Grand total, incl. Stage 2 validation (541) | 200,841 | 147,741 |

## 2026-12-01 — interval fix: half-Cauchy prior on σ_u + REML (Roland's instruction 2026-11-30)
- Averaging over σ_u dropped (Roland); jobs 2149886 and 2165754 cancelled.
- Fisher, 95% coverage on the 401 datasets common to all four runs (`R/s2_compare_variants.R`):

  | variant | Tier A | Tier B | Tier C | national | median σ_u |
  |---|---|---|---|---|---|
  | original | 0.863 | 0.875 | 0.876 | 0.935 | 0.0096 |
  | REML only | 0.895 | 0.904 | 0.907 | 0.940 | 0.0128 |
  | half-Cauchy(0.05) prior only | 0.908 | 0.917 | 0.916 | 0.933 | 0.0149 |
  | prior + REML | 0.932 | 0.940 | 0.938 | 0.933 | 0.0191 |

  - Prior + REML reaches the 90–97% target at all tiers.
  - Tier A RMSE is unchanged (2.73 → 2.81 %/yr); the gain is entirely wider, honest intervals.
  - Prior + REML is faster than the original: 58 s against 80 s median per fit.
- REML needs more memory: 14–16 of the 50 fisher tasks hit 8 GB. They are rerunning at 16G as jobs 2195072 and 2195073.
- Bobcat prior + REML, 500 fits, submitted (40G, 5 h) to confirm before adopting.

## 2026-12-02 — bobcat prior + REML: out of memory at 40G
- Array 2195107: 96 of 100 tasks OUT_OF_MEMORY at 40G (REML puts the fixed effects in the random set, denser Cholesky).
  124 of 500 fits written (median 770 s per fit). Fill-in resubmitted at 80G as 2236725 (same VTAG p1r1; t02 skips existing fits).
- Fisher REML fill-ins 2195072 / 2195073: all 100 tasks COMPLETED.

## 2026-12-02 — iNat reporting exponent (Roland: replaces literal x population and the empirical b_pop)
- Rule (Roland): the true abundance already carries the camera population effect, so the iNat observation model carries
  only the reporting part: reporting exponent = iNat population slope - camera population slope, both from single-stream
  GLMs with the same v3 covariates; iNat GLM with the effort offset. Same approach for the Atlantic Forest species (later).
- `R/inat_report_exponent.R`: camera = binomial cloglog of detected site-years with offset log(nights); iNat = quasi-Poisson
  cell-year records with offset log(effort); both on design_X (15 v3 terms) + factor(year). v3 carries log_pop AND
  log_pop_sq, so the reporting term is d1 * z_log_pop + d2 * log_pop_sq (both differences applied).
  Camera detections from raw_cam_data/combined_sequences_all.csv joined to inputs$cam by project + deployment + year.

| species | cam site-years (detecting) | cam log_pop | cam log_pop_sq | iNat log_pop | iNat log_pop_sq | d1 | d2 |
|---|---|---|---|---|---|---|---|
| coyote | 86,988 (1,707) | +0.559 (0.079) | -0.210 (0.034) | +0.309 (0.022) | -0.115 (0.008) | -0.249 | +0.095 |
| white-tailed deer | 63,105 (3,095) | +0.256 (0.063) | -0.177 (0.028) | +0.226 (0.019) | -0.120 (0.007) | -0.030 | +0.057 |
| eastern gray squirrel | 49,336 (1,733) | +0.697 (0.096) | -0.131 (0.041) | +0.385 (0.024) | -0.017 (0.009) | -0.312 | +0.114 |
| bobcat | 84,947 (584) | +0.542 (0.143) | -0.309 (0.072) | +0.048 (0.032) | -0.187 (0.013) | -0.494 | +0.122 |
| fisher | 16,508 (62) | +2.120 (0.699) | -0.393 (0.327) | +1.556 (0.305) | -0.473 (0.114) | -0.563 | -0.081 |

- Fisher's camera slope rests on 62 detecting site-years; its d1 is correspondingly uncertain.
- Top-10-cell check (20 truths, scenario zero, fixed truth below) -- share of simulated records in the 10 busiest cells:
  coyote 0.25 (real 0.26), deer 0.19 (0.18), squirrel 0.33 (0.28), bobcat 0.22 (0.26), fisher 0.49 (0.47).
  Four inside 18-47%; fisher 0.49 is just above, matching its own real 0.47 (the top of the range).
- `design/inat_report_exponent_l48.csv` (first run) is superseded by `_v2.csv`: same exponents, but its top-10 check ran
  on the buggy truth below (squirrel 0.95). Kept, not overwritten.
- NOTE for Stage 3: the truth's abundance still uses the bobcat v3 camera GLM for every species (log_pop -0.214), not the
  species' own camera slope, so the simulated iNat population slope is bobcat's camera slope + d, not the species' real
  iNat slope. The pending per-species camera GLMs fix that.

## 2026-12-02 — BUG FIX: spatial truth fields on range graphs with several connected components
- car_draw drew a proper CAR (rho 0.99) over the whole range graph. Each disconnected component's level is constrained
  only by (1 - rho), so it got a huge free offset: eastern gray squirrel (13 components, 2 isolated cells) had values to
  12-18 SD in small pieces (97% of simulated records in 10 cells); fisher (5 components, 12-199 cells) had a median 28% of
  field variance between components and SD 0.84 within the largest.
- Fix: centre and rescale within each component; isolated cell ~ N(0, sd). Single-component graphs (coyote, deer, bobcat)
  give exactly the old truth (checked: identical loglam for bobcat and coyote, same seed), so the bobcat runs are unaffected.
- Stage 2 fisher fits were made on the old truth (spatial s and trend u both affected, mildly). To rerun: fisher prior+REML.

## 2026-12-03 — Stage 2 prior + REML: bobcat confirmation and fisher on the fixed truth; calibration factors
- Bobcat prior + REML (2195107 at 40G, fill-in 2236725 at 80G): 405 of 500 fits; the other 95 ran out of memory or failed
  even at 80G (peak RSS 76-84 GB per fit under REML). Fits per scenario: m3 76, m3p5 89, zero 71, p3 86, random 83 --
  not balanced, so the missing draws may be a non-random subset (larger memory = particular field draws).
- Fisher prior + REML rerun on the FIXED truth (2242664, VTAG p1r1fix): 500 of 500 fits.
- 95% coverage (collected locally; results/s2_coverage_*.csv):

| run | A (50 km) | B (100 km) | C (EPA L2) | national |
|---|---|---|---|---|
| fisher, old truth (p1r1) | 0.932 | 0.939 | 0.936 | 0.928 |
| fisher, fixed truth (p1r1fix) | 0.898 | 0.915 | 0.923 | 0.956 |
| bobcat (p1r1, 405 fits) | 0.898 | 0.912 | 0.948 | 0.951 |

- With the truth bug fixed, Tier A is just below 90% for both species, so Roland's rule applies: calibrate.
- `R/s2_calibrate.R` had a syntax error (one extra closing parenthesis) and had never run; fixed.
- Per-tier widening factor k = quantile(|z|, 0.95) / 1.96, bootstrap over fits for its 90% interval
  (results/s2_calibration_factors_20261203.csv); widened coverage 0.95 by construction:

| tier | fisher k [90% CI] | bobcat k [90% CI] |
|---|---|---|
| A | 1.20 [1.18, 1.22] | 1.23 [1.20, 1.26] |
| B | 1.14 [1.11, 1.16] | 1.17 [1.14, 1.20] |
| C | 1.11 [1.09, 1.14] | 1.00 [0.98, 1.03] |
| national | 0.96 [0.89, 1.02] | 0.99 [0.86, 1.05] |

## 2026-12-03 — Roland: calibration ADOPTED (larger factor per tier)
- Interval widening applied to every reported tier interval: **A x1.23, B x1.17, C x1.11, national x1.00**
  (A, B from bobcat; C from fisher; national none).
- The bobcat factors come from 405 of 500 fits (95 lost to memory under REML). Its 50 km (Tier A) coverage in the
  zero-trend scenario, which lost the most fits (71 of 100 kept), is 0.893 -- within the range of the other scenarios
  (m3 0.901, m3p5 0.893, p3 0.905, random 0.898), so the losses show no sign of biasing the factor.

## 2026-12-03 — Item 5: camera footprints switched to public + released by end 2026 (Roland)
- `R/s1_footprint_v4.R`. Lower 48 = the v4 deployments (raw_cam_data_v4; embargo guard re-checked: every
  embargoed_after_2026 row is Snapshot USA 2025, kept by Roland). Atlantic Forest = WI deployments in the kept 50 km
  AF cells, same flags and mid-window year as footprints/af/scripts/s2_cam_deps.R, minus those on
  embargoed_deployments.csv ending after 2026-12-31 or undated (1,145 undated rows on the list), matched on project +
  deployment name (4,768) and then on the name with punctuation and leading zeros removed (325 more). 501 AF
  deployments whose embargo ends by 2026-12-31 are kept.
- Outputs: footprints/l48/l48_cam_site_years_v4.csv, l48_cam_by_year_v4.csv, footprints/af/af_cam_by_cell_year_v4.csv,
  af_cam_by_year_v4.csv, design/footprint_v4_volume_by_year.csv. The old files are untouched.
- Camera-nights per year (thousands), old footprint -> v4:

| year | L48 old (all) | L48 old (public) | L48 v4 | AF old | AF v4 |
|---|---|---|---|---|---|
| 2016 | 148 | 139 | 85 | 0.4 | 0.03 |
| 2017 | 221 | 210 | 144 | 3.8 | 2.8 |
| 2018 | 272 | 247 | 163 | 7.9 | 7.9 |
| 2019 | 414 | 390 | 265 | 2.9 | 2.9 |
| 2020 | 424 | 380 | 217 | 2.5 | 1.9 |
| 2021 | 827 | 760 | 414 | 7.8 | 5.6 |
| 2022 | 937 | 662 | 412 | 50.8 | 43.6 |
| 2023 | 1,484 | 587 | 385 | 51.6 | 9.7 |
| 2024 | 1,969 | 842 | 555 | 123.7 | 10.7 |
| 2025 | 1,670 | 759 | 548 | 138.3 | 17.9 |

- Cells with a camera, 2025: L48 859 -> 547; AF 76 -> 36. Deployments 2025: L48 29,168 -> 11,132; AF 1,913 -> 269.
- L48 v4 sits ~30% below the old public-only count as well: v4 also drops baited, targeted-placement and >2-yr
  deployments, which the old footprint kept.
- Depends on the footprint, to rerun: L48 simulation inputs (cam site-years), camera detection moments, the iNat
  reporting exponent (camera slope), Stage 2 recovery and the calibration factors; AF Stage 1 design numbers.
  NOT yet rerun.

## 2026-12-03 — Roland: two footprint scenarios
- **Scenario "all WI data incl. embargoed"** = every simulation result logged above this entry (old footprint:
  fleet + open WI with embargoed deployments; Stage 1 numbers, Stage 2 coverage, calibration factors A 1.23 / B 1.17 /
  C 1.11). Kept as is; NOT rerun.
- **Scenario "public + released by end 2026"** = the v4 footprint (`R/s1_footprint_v4.R`); all reruns from here on
  carry this label (output tag `v4`).
- Order: Atlantic Forest Stage 1 design numbers per species reported before any AF simulation; lower-48 Stage 2
  coyote and white-tailed deer first; bobcat only after the v4 pilot bundles are queued.

## 2026-12-03 — Atlantic Forest Stage 1 design numbers, "public + released by end 2026" vs "all WI incl. embargoed"
`R/af_stage1_v4.R` -> design/af_stage1_v4_by_species_year.csv, design/af_stage1_v4_summary.csv. Range = IUCN polygon
(any overlap with the cell); site = camera location (4 dp); detecting site-year = >= 1 WI event of the species in the
sensor window +-1 day (events_all.parquet; picks' synonyms merged). 2016-2025.
- Camera network (v4 / old): cells 2022 41/42, 2023 29/42, 2024 28/57, 2025 36/76; sites 2022 547/631, 2023 151/667,
  2024 124/1,186, 2025 249/1,361. 2016 has 1 site.

| species | range cells | detecting site-years 2016-25 (v4 / old) | 2021-25 (v4 / old) | detecting cells (v4 / old) | cells detecting in >= 3 yrs (v4 / old) |
|---|---|---|---|---|---|
| Cerdocyon thous | 461 | 282 / 679 | 153 / 538 | 42 / 75 | 8 / 27 |
| Dicotyles tajacu | 454 | 285 / 1,044 | 200 / 958 | 39 / 63 | 10 / 25 |
| Guerlinguetus brasiliensis | 461 | 130 / 361 | 128 / 358 | 30 / 40 | 3 / 17 |
| Puma concolor | 461 | 277 / 1,073 | 252 / 1,046 | 38 / 69 | 15 / 28 |
| Panthera onca | 74 | 59 / 202 | 54 / 197 | 10 / 15 | 2 / 7 |

- v4 detecting site-years per year 2022 -> 2025: fox 97, 20, 8, 24; peccary 99, 49, 17, 25; squirrel 84, 15, 2, 24;
  puma 139, 36, 26, 33; jaguar 30, 12, 0, 0.
- Judgement (reported to Roland before any AF simulation): jaguar is clearly too sparse under v4 (no detection in
  2024 or 2025; 2 cells detected in 3+ years). The squirrel is marginal (2 detecting site-years in 2024, 3 cells in
  3+ years). The other three keep a 2022 peak and then 8-49 detecting site-years a year, so any v4 AF trend rests
  mostly on one year's network. No AF simulation run.

## 2026-12-03 — Camera detection rate (m1) fall under v4: deer and eastern gray squirrel (Roland's question)
`R/cam_moments_split_v4.R` -> design/cam_moments_split_v4.csv (Wilson 95% intervals).
- Both the old and the v4 moments were ALREADY computed on site-years inside the species' range (sites from the
  species' camera table, cut to its union range cells). So the queued coyote and deer Stage 2 runs (2290162-63,
  design/cam_moments_l48_v4.csv) use the within-range rate; no resubmission.
- Deer, m1: old 0.797; v4 0.611 [0.606, 0.616]. v4 current-fleet site-years 0.799 [0.792, 0.806] (= old); new public
  WI 0.484 [0.477, 0.490]. Interior cells: fleet 0.824, new WI 0.597. Edge cells (< 8 in-range neighbours, incl.
  coast): fleet 0.645, new WI 0.153. New WI site-years sit in edge cells more often (26% vs 14%).
- Eastern gray squirrel, m1: old 0.545; v4 0.417 [0.411, 0.423]. Fleet 0.544, new WI 0.322. Interior: fleet 0.575,
  new WI 0.455. Edge: fleet 0.407, new WI 0.147. Edge share: new WI 43% vs fleet 18%.
- Which explanation holds: mostly LOWER DETECTION WITHIN RANGE at the new public WI sites, with edge position second.
  Giving the new WI sites the fleet's edge share would raise their m1 only to 0.535 (deer; actual 0.484, fleet 0.799)
  and 0.400 (squirrel; actual 0.322, fleet 0.544): about 0.05 and 0.08 of the 0.32 and 0.22 gaps.
- Not missing data: 99.6% (deer) and 99.4% (squirrel) of new WI site-years carry at least one sequence, against
  100% / 99.9% for the fleet. Deer sequences on these deployments by event basis: fleet 458,600, WI image-built
  163,248, WI sequence 160,450.

## 2026-12-03 — Atlantic Forest: Roland runs all five species; detection moments with uncertainty
- Roland: run fox, peccary, puma, jaguar and Brazilian squirrel. Jaguar and the squirrel fill the low-density and
  small-arboreal slots; as with the howler, a failed current-data baseline is a finding, and parity and the
  extra-year scenario show whether more effort rescues them.
- `R/af_moments_v4.R` -> design/af_moments_v4.csv. m1 = share of in-range site-years with a detection; m2 = detection
  days / camera-nights; 95% intervals from 2,000 bootstrap resamples of range cells (site-years cluster in cells).

| species | scenario, 2021-25 | cells | site-years | detecting | m1 [95%] | m2 [95%] |
|---|---|---|---|---|---|---|
| jaguar | v4 | 36 | 769 | 54 | 0.070 [0.016, 0.142] | 0.0027 [0.0004, 0.0059] |
| jaguar | old | 46 | 2,720 | 197 | 0.072 [0.024, 0.134] | 0.0022 [0.0005, 0.0045] |
| Brazilian squirrel | v4 | 73 | 1,119 | 128 | 0.114 [0.078, 0.150] | 0.0032 [0.0019, 0.0045] |
| Brazilian squirrel | old | 100 | 3,918 | 358 | 0.091 [0.063, 0.118] | 0.0027 [0.0016, 0.0038] |
| crab-eating fox | v4 | 73 | 1,119 | 153 | 0.137 [0.095, 0.183] | 0.0076 [0.0040, 0.0119] |
| collared peccary | v4 | 73 | 1,119 | 200 | 0.179 [0.124, 0.229] | 0.0077 [0.0052, 0.0103] |
| puma | v4 | 73 | 1,119 | 252 | 0.225 [0.171, 0.276] | 0.0079 [0.0052, 0.0110] |

- The v4 rates match the old ones within their intervals: under v4 the AF network is smaller, not less detecting.
- AF simulation inputs do not exist yet (Stage 2 so far is lower 48 only); building them is next for the AF runs.

## 2026-12-04 — Stage 2 v4 ("public + released by end 2026"): coyote/deer out of memory; resumed at 120 GB; bobcat submitted
- Jobs 2290162 (coyote) and 2290163 (deer), 90 GB: every task ended OUT_OF_MEMORY or FAILED (killed with no R
  error at 75-89 GB). 138 tasks peaked at the 89 GB ceiling, several within their first rep, so one rep needs more
  than 90 GB. These are the first Stage 2 runs for coyote and deer (bobcat p1r1 peaked at 39 GB), so no earlier
  footprint existed to size from. Finished reps: coyote 125 of 500, deer 106 of 500; they are kept.
- Resumed in the same run (t02_coverage.R skips any rep whose file exists, so nothing is overwritten): only tasks
  with missing reps, same settings, --mem=120G (the most a standard compute node gives; 84 nodes of 125 GB, 28 of
  188 GB), --time=08:00:00, %20. Coyote 96 tasks job 2317542; deer 98 tasks job 2317543. If 120 GB fails, next step
  is the 28 188-GB nodes.
- Bobcat v4 submitted now that the pilot work is queued: job 2317549, 60 GB, 08:00:00, 1-100%20, VTAG p1r1_v4,
  IN_DIR inputs_v4, MOM_FILE design/cam_moments_l48_v4.csv.

## 2026-12-07 — Stage 2 v4: memory traced to the RN truncation; per-site bound; rerun as p1r1_v4s
- The 120 GB resume (2317542-43) and bobcat at 60 GB (2317549) still failed: coyote 48 FAILED + 29 OOM, deer 53 + 34,
  bobcat 40 OOM. FAILED = exit 134 (abort on a failed allocation, e.g. 75 GB used of 120); the log filter hid the
  message (now also keeps terminate/bad_alloc/Killed/abort). Reps on disk: coyote 228, deer 203, bobcat 392 of 500.
- Cause: the camera Royle-Nichols likelihood sums N = 0..Nmax at EVERY camera site-year, and Nmax is one number per rep
  = the 1e-8 Poisson tail of the LARGEST true abundance at any camera site-year. Memory scales with site-years x Nmax.
  Regenerating the truth (same seeds, no fitting) for coyote m3 reps 1-30: every rep with Nmax <= 136 finished; reps at
  159, 183, 206, 213, 218, 353 and 2,246 failed (and took the rest of their task with them). Over 40 reps Nmax had
  median 94 (coyote), 142 (deer), 44 (bobcat); max 2,246, 575, 122. Coyote rep 16: true abundance at camera
  site-years median 1.7, 99.9th percentile 225, max 1,991.
- Fix (code, behind NMAX_MODE=site; default global keeps old runs reproducible): each camera site-year gets its own
  bound, the same 1e-8 tail rule applied at TWICE its true abundance (covers a fit that overshoots the truth 2x),
  never above the global Nmax. tmb/stream_model.cpp DATA_IVECTOR(cam_Nmax) (length 0 = global); R/sim_core.R
  make_truth() returns Nmax_site (no RNG use, so truths are unchanged); fit_stream_model() takes a scalar or a
  per-row Nmax; t02 records nmax_mode, Nmax, Nmax_site_sum. Terms summed fall 7.7x (coyote), 9.1x (deer), 4.1x (bobcat).
- Check (local, fisher v4, m3 rep 3, SIGP=1 REML=1): global vs per-site fits agree to 3e-8 in every fixed parameter;
  per-site 6 s vs 14 s.
- Rerun ALL reps per-site in new dirs (no reuse; the global-mode reps stay as they are and become a large-sample
  equivalence check on the overlapping seeds): compile 2368247; coyote 2368248, deer 2368249, bobcat 2368250;
  48G, 08:00:00, 1-100%20, VTAG p1r1_v4s, NMAX_MODE=site, inputs_v4, cam_moments_l48_v4.csv.
- For Roland (not acted on): the simulated truth has a heavy upper tail at camera sites (coyote up to ~2,000 animals
  in one camera's area in 1 rep of 40; deer reps reach a global Nmax of 575). Plausibility of the truth tail is a
  design question.

## 2026-12-07 — Truth tail vs fitted abundance (Roland: keep the generator; flag only if simulated p99 > 5x fitted)
- Simulated (R/truth_tail_l48.R -> design/truth_tail_l48_v4.csv): true lambda at camera site-years, 40 truths x 5
  scenarios per species (Stage 2 seeds, inputs_v4, v4 moments). Fitted (prototype_spatial_trend refit_v3/
  fitted_lambda_pct.R, job 2368350 -> design/fitted/): posterior-mean lambda per camera site-year from the v3 pilot
  version c fits (12 x 150k, every 100th draw), lambda = exp(camera cloglog linear predictor incl. MWMT/MCMT fields).

| species | quantity | p50 | p99 | p99.9 | max |
|---|---|---|---|---|---|
| coyote | simulated (median over 200 truths) | 0.74 | 12.6 | 30.4 | 51.6 |
| coyote | fitted v3 pilot c (14,200 site-years) | 0.70 | 18.9 | 69.8 | 75.2 |
| deer | simulated | 1.13 | 21.5 | 53.5 | 77.4 |
| deer | fitted v3 pilot c (12,152 site-years) | 3.30 | 16.9 | 5,264 | 5,313 |

- Simulated p99 / fitted p99 = 0.66 (coyote), 1.27 (deer): under 5x, NO FLAG. Individual truths above 5x the fitted
  p99: 3 of 200 coyote, 7 of 200 deer (these are the high-Nmax reps).
- Side note: the fitted deer tail is itself extreme (p99.9 5,264, i.e. a handful of sites with implausible fitted
  intensity, mean 22.3 vs median 3.3), so the fitted max is not a sensible ceiling for the truth.

## 2026-12-08 — Stage 2 p1r1_v4s coyote: task 72 OOM, rerun at 120G
- 2368248: 99 of 100 tasks COMPLETED (495 of 500 reps). Task 72 (p3, reps 56-60) OUT_OF_MEMORY at 48G after 4 min,
  on rep 56 before any rep was written (neighbouring tasks peaked 14-27 GB). Rerun as array task 72 at 120G, 8 h:
  2380712 (same VTAG/dir; the driver skips written reps; recorded in submitted.txt).
- Deer 2368249 and bobcat 2368250 still running/pending.

## 2026-12-08 — Stage 2 priority lowered (Roland: pilot chains, then the v4 camonly fleet, then Stage 2)
- scontrol nice=500 on pending arrays 2368249 (deer), 2368250 (bobcat), 2380712 (coyote task 72 rerun). Running tasks
  continue; nothing cancelled.

## 2026-12-18 — Stage 2 v4 (p1r1_v4s) complete, collection submitted
- All 1,500 fits on disk (coyote, deer, bobcat; 100 per scenario x 5). Not collected before today: job 2912072
  (hpc/collect_v4s_sbatch.sh) -> stream_sims/results_v4s/ (coverage tables + calibration factors).
- The iNat reporting exponent has NOT been re-estimated on the v4 footprint (latest: inat_report_exponent_l48_v2.csv, 12-02, old footprint).

## 2026-12-18 — iNat reporting exponent re-estimated on v4; the 12-02 values are INVALID
- BUG in R/inat_report_exponent.R (12-02): detections keyed on project + deployment_id, camera table on project + SITE NAME; 6% of sites
  could match. Coyote 2.0% of site-years detecting against 42% (cam_moments_l48.csv); all five species affected. Do not use
  inat_report_exponent_l48.csv or _v2.csv. Stage 2 is not affected: it uses design/inat_bpop_l48.csv.
- R/inat_report_exponent_v4.R: v4 footprint, detections via the deployment table; detecting share within 0.01 of the v4 m1 (asserted).
  Deer's camera GLM diverged from the glm default start; intercept-only start added (coyote control: d1 same to 4 decimals).
- design/inat_report_exponent_l48_v4.csv; d1 (SE) / d2 (SE); median simulated top-10-cell share [range over 20 truths], real share:
  coyote +0.416 (0.033) / -0.105 (0.014); 0.25 [0.16, 0.44], 0.26
  white-tailed deer +0.509 (0.033) / -0.087 (0.013); 0.20 [0.14, 0.49], 0.18
  eastern gray squirrel -0.218 (0.044) / -0.088 (0.020); 0.32 [0.21, 0.49], 0.28
  bobcat +0.124 (0.050) / -0.044 (0.024); 0.23 [0.13, 0.57], 0.26
  fisher +0.429 (0.364) / -0.145 (0.144); 0.38 [0.29, 0.50], 0.47
  All five medians inside 18-47% -> accepted. Fisher's exponent is not distinguishable from 0. SEs treat the two GLMs as independent.
- The old NOTE for Stage 3 still holds: the simulated truth's abundance uses the bobcat v3 camera GLM for every species.
