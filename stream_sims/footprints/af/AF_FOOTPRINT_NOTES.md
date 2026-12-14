# Atlantic Forest (Brazil) data footprint: Stage 1 scouting

Built 2026-11-28 on the laptop only. Nothing was modelled. Every number below comes from the files in this folder,
and the scripts that made them are in `scripts/`. Those scripts hard-code a session scratch directory for downloads
and intermediates, so re-running them means editing the `S` path at the top of each one.

## 1. Boundary

- **The Atlantic Forest (AF) boundary is the IBGE biome "Mata Atlântica"** (IBGE 2019, 1:250,000 scale,
  `Biomas_250mil.zip` from geoftp.ibge.gov.br, `CD_Bioma == 4`). This layer covers Brazil only. It has an area of
  **1,106,843 km²** in ESRI:102033. geobr was not installed, so I downloaded the same IBGE product directly.
- **Ecoregions** come from the WWF terrestrial ecoregions of Olson et al. 2001 (`official_teow.zip`). The table is
  `af_ecoregions_olson2001.csv`. Fourteen ecoregions intersect the AF. The five largest make up 86% of the AF area:
  Alto Paraná Atlantic forests (28%), Bahia interior (19%), Araucaria moist forests (19%), Bahia coastal (10%) and
  Serra do Mar coastal (9%). The IBGE AF also takes in Cerrado (7%), Campos Rupestres (1.5%) and Caatinga (1.3%)
  ecotone, plus Pernambuco coastal and interior forests (3% together), southern mangroves (0.9%) and others under 0.5%.
  A "Tier C" assessment unit based on WWF ecoregions would therefore split the AF into roughly 5 to 7 units.
- **Wider AF definition.** If the AF is taken to be the eight Olson AF moist-forest ecoregions rather than the IBGE
  biome, it adds about 72,000 km² in Paraguay and 26,600 km² in Argentina (Misiones), roughly +9% area
  (`af_wider_ecoregions_by_country.csv`). For cameras the gain is small: Wildlife Insights (WI) has 478 deployments in
  those ecoregions in Paraguay and 30 in Argentina, against 5,962 in Brazil (`wi_deps_in_olson_af_ecoregions_by_country.csv`).
  iNaturalist would gain more, because about 7,600 records in the bounding box are from Argentina. I kept the
  Brazil-only definition: it matches the Brazilian WI count, and the wider definition does not change the camera
  footprint materially.

## 2. 50 km grid

- **CRS: ESRI:102033** (South America Albers Equal Area Conic). The grid origin is at (400,000, 200,000) m, so cell
  edges fall on multiples of 50 km. I found no reason to use another CRS.
- **Keep rule.** A cell is kept if the AF covers ≥50% of the whole cell (440 cells), **or** if the AF covers ≥50% of
  the cell's Brazilian land and Brazilian land is ≥25% of the cell (21 more cells). The second clause keeps coastal
  and border cells whose land is all forest. Without it, the grid drops the cameras in the Serra do Mar coastal parks
  (Bertioga, São Sebastião, Ilhabela, Ilha do Cardoso) and at Iguaçu, which is on the Argentine border. Brazilian
  land is the union of the six IBGE biomes. For comparison, the centroid rule alone gives 438 cells.
- **Final grid: 461 cells** (`af_grid50.gpkg`, with fields `cell_id, row, col, x_c, y_c, frac_af, frac_land,
  frac_bra, frac_af_of_bra, centroid_in, rule`). The kept cells hold 1,036,698 km² of the 1,107,167 km² of AF, or 94%.
  The 6% left out lies in inland Cerrado and Caatinga ecotone cells where the AF covers less than half the cell.

## 3. Camera traps (Wildlife Insights)

**Brazil count reconciliation** (`wi_brazil_count_reconciliation.csv`):

| count | deployments |
|---|---|
| all deployments in `wi_deployments_reconstructed.csv.gz` | 330,769 |
| `country_code == 'BRA'` | 5,826 |
| country assigned from coordinates = Brazil | **19,738** |
| ... of which country_code was blank | 13,912 |
| ... of which country_code was BRA | 5,808 |
| ... of which country_code was USA or PRY (organisation's country) | 18 |

I assigned countries by point-in-polygon against the Natural Earth 1:10m admin-0 polygons. A point outside every
polygon (4,685 deployments worldwide) took the nearest country if it was within 5 km; this catches coastal cameras.
**The PI's 17,978 is reproduced exactly** by the `country_from_coordinates` field in
`dog_global_CT/cleaning_outputs/wi_deployments_cleaned.csv.gz`. That field is filled only for deployments that pass
the dog-analysis QC, which drops paired-camera duplicates, deployments with no images and deployments with zero
effort. My 19,738 breaks down as 17,972 that agree with it, 1,748 that the dog QC dropped, and 18 border points that
fall in a different country under the 50m polygons (ARG/PRY). So 17,978 is "Brazilian deployments usable for
analysis", and 19,738 is all deployments with Brazilian coordinates.

**Embargo.** `embargoed_deployments.csv` lists 164,298 deployments from 2,661 projects. Embargoes run 12 to 72
months; 48 months is the most common (89%), and the end dates fall between 2026 and 2032. The embargoed deployments
are **in** this export: 133,523 of them match a `deployment_name` in the export. Matching on project plus deployment
name, **11,929 of the 19,738 Brazilian deployments (60%) and 5,285 of the 6,836 valid AF deployments (77%) are
embargoed**, including 1,461 of the 1,707 deployments in 2024 and 1,686 of the 2,058 in 2025. Any public product
built from these data needs the owners' permission. This constraint applies to most of the AF camera footprint.

**Inside the AF.** 6,853 deployments fall inside the IBGE AF polygon (6,748 with Brazilian coordinates; the other
105 are coastal points without a country or a few points across the border). I excluded deployments flagged
`flag_coord`, `flag_window_invalid`, `flag_window_zero`, `flag_window_gt2yr` or `flag_future_date`, which removed 17
and left **6,836 valid deployments**. I kept `flag_no_images` (71) and `flag_det_outside_window`; the
`deployments_qc_nopaired_noimg` column shows the count after also dropping no-image and paired-camera deployments.

- Camera-nights are `sensor_days`. I also report `camera_nights_analysis_effort`, the cleaner's repaired effort
  (`analysis_effort_days`), as a check.
- A deployment's **year** is the year of the midpoint of its sensor window.
- A **location** is a distinct coordinate pair rounded to 4 decimal places (about 11 m).
- Per-cell counts include only deployments that are both inside the AF polygon and inside a kept cell. This leaves
  out 691 valid AF deployments that sit in AF ecotone cells that were not kept.

| | 2016–2025 mean per year | 2022–2025 mean per year |
|---|---|---|
| valid deployments | 565.7 | 1,313 |
| occupied 50 km cells | 25.2 | 54 |
| camera-nights | 40,820 | 97,306 |

**The 10-year window is misleading.** Each year from 2016 to 2021 has 5 to 152 deployments in 3 to 13 cells; each
year from 2022 to 2025 has 711 to 2,058 deployments in 41 to 76 cells. 2026 is a partial year (863 deployments so
far). Over 2016–2025, 108 distinct cells have a camera at some point, none has one in every year, and 11 have one in
at least 5 of the 10 years. Over 2022–2025, 100 cells have a camera, 23 have one in all 4 years and 57 in at least 2.
Five cells hold about 29% of all deployments. A realistic camera design for the AF is therefore about 4 years deep
and about 55 cells wide, out of 461. Outputs: `af_cam_by_year.csv`, `af_cam_by_cell_year.csv` (cell_id, year,
deployments, locations, camera_nights).

## 4. Camera species detections (`af_cam_species.csv`)

- **Source:** `dog_global_CT/events_all.parquet`, the cleaner's independent events (image bursts and sequences
  collapsed at a 60 s gap). I kept wild mammals with a binomial (`taxonomy_subtype = wild-animal`, `class_ = Mammalia`,
  not Homo) whose event start falls within the deployment's sensor window ±1 day, at the 6,836 valid AF deployments.
  This leaves 131,112 events of 113 species.
- **Independent detections (`detections_30min`):** an event counts as a new detection when it starts more than
  30 minutes after the end of the previous event of the same species at the same deployment.
- **Detection-days and r:** `detection_days` is the number of distinct (deployment, calendar date) pairs with the
  species. `r_detdays_per_camnight` = detection_days divided by the total of 478,866 AF camera-nights, which pools
  all deployments whether or not they are inside the species' range. It is a crude per-night detection rate, not a
  conditional detection probability.
- **Naive occupancy:** deployments detecting the species divided by all 6,836 valid deployments.
- **Names:** WI names go through `dog_global_CT/cleaning_outputs/mammal_name_resolution_MDDv2.5.csv`, and then these
  synonyms are merged in both streams: Pecari tajacu → *Dicotyles tajacu*; Mazama gouazoubira → *Subulo gouazoubira*;
  Alouatta clamitans → *A. guariba*; Mazama nanus → *M. nana*; Sciurus brasiliensis → *Guerlinguetus brasiliensis*;
  and **Mazama americana → *M. rufa***. The red brocket in the AF is *M. rufa* in current taxonomy, so WI's "M.
  americana" in the AF is treated as *M. rufa*.
- **Body mass and filter:** mass comes from COMBINE (`geospatialdata/combine_trait_data.csv`), with the old names
  used for the lookup. `target_ge1kg_or_primate` marks species of at least 1 kg, or primates, that are
  terrestrial/non-volant.
- **Probable misidentifications worth noting:** *Phataginus tetradactylus* (1 deployment), *Antidorcas marsupialis*
  (1), *Odocoileus virginianus* (6), *Dasyprocta punctata* (6).

## 5. iNaturalist (`af_inat_species.csv`, `af_inat_effort_cell_year.csv`, `af_inat_by_year.csv`)

- **Source and extraction:** `GiNat_mams_all_raw.csv` (4.5 GB). DuckDB parsed 5,598,912 rows with 0 rejects; there are
  5,865,863 physical lines because quoted descriptions span several lines. I extracted the bounding box (lat −34 to
  −2.5, lon −59 to −34; 76,906 rows), de-duplicated on `id` (75,919), and then ran point-in-polygon against the AF.
- **Filters:** 36,517 records fall in the AF. I kept those that are not `captive_cultivated`, are `research` or
  `needs_id` grade, are Mammalia and are not Homo, then removed 588 domestic animals (dog, cat, cattle, horse and
  others). That leaves 31,185 records, of which 2010–2025 is the analysis window. **18% of these records have
  obscured coordinates** (the true point lies within a ~22 km box), and 10% report positional accuracy >5 km, so a
  minority can land in the wrong 50 km cell.
- **The effort term** is the total of wild mammal records per cell-year (`mammal_records`); research-grade records
  and distinct observers are given alongside.
- **The file ends in about May 2025** (maximum observation id 282.7 M), so **2025 is a partial year** (487 records,
  against 7,593 in 2024). Camera data run into 2026, so the two streams have different end dates.

| year | 2016 | 2017 | 2018 | 2019 | 2020 | 2021 | 2022 | 2023 | 2024 | 2025* |
|---|---|---|---|---|---|---|---|---|---|---|
| AF mammal records | 671 | 794 | 1,357 | 1,837 | 2,006 | 3,239 | 4,500 | 5,667 | 7,593 | 487 |
| cells with records | 142 | 142 | 170 | 216 | 233 | 263 | 295 | 299 | 320 | 128 |

Mean records per year over 2016–2025 is 2,815, in 221 cells. iNat effort grew about elevenfold from 2016 to 2024.
416 of the 461 cells have at least one record from 2010–2025. Over 2016–2025, 229 cells have records in at least
half the years. 104 cells have both camera and iNat data in 2016–2025.

## 6. Species picks (`af_species_picks.csv`)

| role | pick | runner-up | camera: deployments / cells / r | iNat: records / cells |
|---|---|---|---|---|
| common generalist | *Cerdocyon thous* | *Nasua nasua* | 727 / 87 / 0.0055 | 582 / 163 |
| ungulate | *Dicotyles tajacu* | *Subulo gouazoubira* | 1,280 / 68 / 0.0113 | 100 / 30 |
| vocal arboreal | *Alouatta guariba* (incl. clamitans) | *Callithrix penicillata* | 7 / 1 / 0.00003 | 831 / 79 |
| wide-ranging carnivore | *Puma concolor* | *Leopardus pardalis* | 1,252 / 72 / 0.0073 | 266 / 97 |
| low-density | *Panthera onca* | *Speothos venaticus* | 254 / 16 / 0.0015 | 21 / 14 |

Choices that affect the science:

- **No single AF species is strong in both streams.** Cameras see ground-dwelling forest mammals (tapir, peccaries,
  paca, cats). iNat sees conspicuous, urban-tolerant species (capybara, marmosets, capuchins, coati, howlers).
- The **vocal arboreal role is effectively iNat-only.** Howlers and marmosets are almost never on ground cameras.
- For the **ungulate**, peccary is strong on camera but thin in iNat. Gray brocket is the balanced alternative
  (camera 408 deployments / 46 cells; iNat 197 records / 77 cells).
- For **low density**, bush dog is below any usable floor (11 deployments, 0 iNat records).

## 7. Ranges (`af_species_range_cells.csv`)

- `geospatialdata/brazilian_mammal_ranges/` holds only agoutis, armadillos, deer and *Didelphis*. Among the picks and
  runners-up it covers only the gray brocket (`Deer/Mazama_gouazoubira.shp`, field `BINOMIAL`; it is an IUCN 2008
  polygon and overlaps all 461 cells).
- **Every pick's range is in the IUCN file `geospatialdata/mammalranges/data_0.shp`, field `SCI_NAME`,** filtered to
  PRESENCE 1–2 and ORIGIN 1–2. IUCN still uses *Pecari tajacu* and *Mazama gouazoubira*.
- AF cells in range (any overlap / cell centroid in range): *C. thous* 461/442; *D. tajacu* 454/428; *A. guariba*
  363/321; *P. concolor* 461/442; *P. onca* 74/22. Runners-up: *N. nasua* 355/338; *S. gouazoubira* 461/442;
  *C. penicillata* 90/66 (native range only, so iNat records from its introduced range in SE Brazil fall outside it);
  *L. pardalis* 448/423; *S. venaticus* 418/389. The centroid counts are lower partly because coastal cell centroids
  fall in the sea.
