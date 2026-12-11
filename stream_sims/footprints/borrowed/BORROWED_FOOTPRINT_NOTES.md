# Borrowed-stream footprints (Stage 1 scouting, no modelling)

All data accessed **2026-11-28** from the laptop, with a generic User-Agent (`research-script/1.0`). Scripts and raw downloads are in the session scratchpad (`/private/tmp/claude-503/-Users-rwkays/0a93123a-2bd4-48d1-9b94-198bb64077cb/scratchpad/borrowed/scripts/` and `.../dl/`). These scripts are not committed anywhere.

## Common method (densities)

- **L48 polygon:** union of `cb_2022_us_state_20m` (Census) minus AK, HI and PR, in EPSG:5070 (Albers equal-area). Area 7,837,598 km2.
- **Brazil and Atlantic Forest (AF):** IBGE biome map, *Biomas 1:250 000* (2019 edition; https://geoftp.ibge.gov.br/informacoes_ambientais/estudos_ambientais/biomas/vetores/Biomas_250mil.zip).
  - Brazil is the union of all 6 biomes: 8,514,381 km2.
  - AF is the "Mata Atlântica" biome (CD_Bioma = 4): 1,106,846 km2.
  - Projection: Albers equal-area (lat0 -12, lon0 -54, parallels -2/-22, WGS84).
  - No AF boundary existed yet in `footprints/af/`, so I used the IBGE biome instead of state bounding boxes.
- **Points:** counted only when they fall inside the polygon (point-in-polygon), not by the source's "country" field.
- **Density measures:**
  - `sites_per_10k_km2` is n / area × 10,000.
  - `sites_per_50km_cell` is n / area × 2,500, the mean per 2,500 km2 cell.
- **Spread measures:** a 50 km square grid was laid in each equal-area projection, keeping the cells whose centroid lies inside the region. That gives L48 3,141 cells, Brazil 3,407 and AF 450. From it I report:
  - `frac_cells_ge1`, the fraction of cells with at least 1 site;
  - `frac_cells_ge5`, the fraction with at least 5;
  - the median count per occupied cell.
- **Why the cell fractions matter:** the mean density hides clustering (BirdWeather especially). The design-relevant quantity for the simulation is the share of cells that have any site at all.
- Output: `borrowed_footprint_densities.csv`.

## 1. Acoustics: BirdWeather

**Source:** BirdWeather public GraphQL API, https://app.birdweather.com/graphql.

**Query:** `stations(first:500, after:<cursor>){ nodes{ id type country state continent coords{lat lon} earliestDetectionAt latestDetectionAt locationPrivacy } }`, paginated through all **27,139** stations worldwide (script `bw.py`).

**Which stations count:**
- Kept as fixed stations: types `puc` (BirdWeather PUC hardware) and `birdnetpi` (Raspberry Pi), plus `stream_audio` and `stream_youtube`.
- Dropped: `app` (phone app, 1,791 stations) and `mobile` (7).
- Coordinates: 835 stations worldwide have none. 2,620 US stations use "location privacy", so their coordinates are jittered within a privacy radius. That is irrelevant at 50 km.

**Activity indicators**, all from `latestDetectionAt` and `earliestDetectionAt`:
- (a) any record;
- (b) detections spanning 2025: latest ≥ 2025-01-01 and earliest ≤ 2025-12-31 (or earliest missing);
- (c) a detection in the last 12 months: latest ≥ 2025-11-28;
- (d) a detection in the last 30 days: latest ≥ 2026-10-29.

| Region | any record | spanning 2025 | last 12 mo | last 30 d | per 10k km2 (last 12 mo) | per 50 km cell (last 12 mo) | cells ≥1 station (last 12 mo) |
|---|---|---|---|---|---|---|---|
| L48 | 14,057 | 7,675 | 10,872 | 7,461 | 13.9 | 3.47 | 42% |
| Brazil | 114 | 75 | 73 | 43 | 0.086 | 0.021 | 1.2% |
| Atlantic Forest | 89 | 61 | 58 | 33 | 0.52 | 0.13 | 6.0% |

- **L48 is heavily clustered.** Even though the mean is 3.5 stations per cell, 58% of 50 km cells have none. The median occupied cell holds 3 stations, and only 15% of cells have 5 or more.
- **Brazil is essentially empty.** About three-quarters of its stations are in the Atlantic Forest, near the coastal cities.

**Growth by year** (`birdweather_growth_by_year.csv`):
- *Active span* = earliest detection year ≤ Y and latest detection ≥ Jan 1 of Y. *New* = first detection in Y.
- L48 active-span counts: 2021: 58; 2022: 221; 2023: 701; 2024: 2,631; 2025: 7,666; 2026: 10,690.
- The network roughly tripled each year from 2022 to 2025. A flat 30 stations appear for 2018-2020; they are probably earliest-detection artefacts (back-dated uploads), so treat anything before 2021 as unreliable.
- Brazil and AF active-span counts: 2023: 8 and 6; 2024: 36 and 31; 2025: 74 and 60.
- Caveat: active span assumes a station ran continuously between its first and last detection, so it overstates activity in intermediate years for stations that went offline and came back.

**Station file:** `birdweather_stations_L48_Brazil.csv` (id, type, lat/lon, dates, activity flags, in_L48 / in_Brazil / in_AF).

## 2. eDNA proxies

### (a) USGS NWIS active surface-water sites (L48)

**Query:** the legacy NWIS Site Service, looped over the 48 states plus DC:
`https://waterservices.usgs.gov/nwis/site/?format=rdb&stateCd=<ST>&siteType=ST,LK,ES&siteStatus=active`
- Site types: ST = stream, LK = lake/reservoir, ES = estuary. Major types include their subtypes (e.g. ST-CA canal, ST-DCH ditch, ST-TS tidal stream).
- A second pass added `&hasDataTypeCd=iv` to flag sites with continuous ("instantaneous value") data.
- Duplicates were removed on agency + site number.
- Documentation: https://waterservices.usgs.gov/docs/site-service/site-service-details/. It says "active implies it is being actively maintained", but the page's list of criteria is blank.
- The legacy service is being retired in favour of api.waterdata.usgs.gov (OGC API); it still answered on the access date.

**Result:** 15,524 sites, of which 15,464 fall inside the L48 polygon. By type: ST 13,400 (plus 213 ST-CA, 86 ST-DCH and 212 ST-TS), LK 1,400, ES 213. Of these, 12,263 have continuous (iv) data.

| Subset | n in L48 | per 10k km2 | per 50 km cell | cells ≥1 | cells ≥5 |
|---|---|---|---|---|---|
| ST+LK+ES active | 15,464 | 19.7 | 4.93 | 79% | 32% |
| ST only | 13,375 | 17.1 | 4.27 | 78% | 29% |
| with continuous data | 12,224 | 15.6 | 3.90 | 75% | 27% |

- Site file: `nwis_active_surface_water_sites_L48.csv`.
- Caveat: these are gauging and water-quality *sites*, not eDNA samples. They are a proxy for where a national program could sample water routinely.

### (b) NEON aquatic sites

- **Source:** https://data.neonscience.org/api/v0/sites (81 sites).
- **How aquatic sites were identified:** the API has no aquatic flag, so I counted a site as aquatic if it offers the aquatic macroinvertebrate collection, data product DP1.20120.001. That gives exactly **34** sites; 29 are in the L48 (the other 3 are in AK and 2 in PR).
- **Density:** 0.037 per 10k km2, or 0.009 per 50 km cell. Only 25 of the 3,141 cells (0.8%) contain one.
- File: `neon_aquatic_sites.csv`.

### (c) Brazil: ANA HidroWeb inventory. Downloadable: YES

**Query:** ANA's public web service (no login needed):
`http://telemetriaws1.ana.gov.br/ServiceANA.asmx/HidroInventario?codEstDE=&codEstATE=&tpEst=1&nmEst=&nmRio=&codSubBacia=&codBacia=&nmMunicipio=&nmEstado=&sgResp=&sgOper=&telemetrica=`
- `tpEst=1` selects fluviometric (river) stations; blank fields return the whole country.
- Response: 61 MB XML, **17,943** stations, all with coordinates.
- Fields used: `Operando` (1 = operating) and `TipoEstacaoQualAgua` (1 = water-quality sampling at the station).
- Not tried: the newer HidroWeb REST API (https://www.ana.gov.br/hidrowebservice/), which needs registration. The SOAP service was enough.

**Results:**

| Subset | Brazil n | Brazil /10k km2 | Brazil cells ≥1 | AF n | AF /10k km2 | AF per 50 km cell | AF cells ≥1 |
|---|---|---|---|---|---|---|---|
| all inventory (incl. closed) | 17,310 | 20.3 | 60% | 8,472 | 76.5 | 19.1 | 99% |
| operating | 10,840 | 12.7 | 53% | 5,081 | 45.9 | 11.5 | 98% |
| operating + water quality | 5,734 | 6.7 | 45% | 2,540 | 22.9 | 5.7 | 90% |

- National total of operating stations: 11,334. Of those, 494 fall outside the Brazil biome polygon (coastal or border coordinates).
- **Main finding:** the AF has a denser river-station network than the L48 NWIS network (46 operating stations per 10k km2 vs 20). This network, not NWIS, is the relevant comparison for an AF eDNA scenario.
- **Caveat:** state agencies (e.g. CETESB in São Paulo) run their own water-quality networks that may not be fully in HidroWeb.
- File: `ana_fluviometric_stations_brazil.csv`.

## 3. Harvest reporting footprint (L48)

**Method:**
- Started from `prototype_spatial_trend/agency_trends_combined.csv`, which compiles statewide trend sources. It does not record what spatial level each state reports at.
- Filled the gaps from agency websites and reports, using three parallel web-research passes on 2026-11-28: deer; furbearers (coyote, bobcat, fisher); gray squirrel.
- Every row carries a source URL and a confidence rating (high/medium/low). Rows not opened during this session say so in `notes`.
- Several agency sites (KS, MI, ME, WI, LA, NJ, NE, PA, AL, TX) refused automated access (HTTP 403), so those rows rely on search snippets or prior knowledge.
- File: `harvest_reporting_by_state_species.csv`, 280 rows.

**County estimate:** the number of counties in states coded "county" (Census `cb_2022_us_county_20m`; L48 total 3,109 including DC).
- This is an upper bound when only part of a state is open or occupied.
- Indiana bobcat: only 40 southern counties are open (first season was fall 2025), so the bobcat total drops to about 923.
- Fisher (MN, NY): harvest is confined to the northern and central range, so the real number is perhaps 60-90 counties, not 149.
- Connecticut appears as 9 planning regions in the 2022 Census file.

| Species | states legal | county | WMU/region | state only | none | unknown | counties (county states) | of which high-confidence | states reporting effort |
|---|---|---|---|---|---|---|---|---|---|
| White-tailed deer | 45 | 23 | 21 | 0 | 3 (CA, NV, UT) | 1 (MS) | ~1,750 | 953 (13 states) | 25 |
| Bobcat | 40 | 13 | 6 | 11 | 8 (closed) | 10 | ~975 (~923 after IN fix) | 461 (6 states) | 13 |
| Coyote | 48 | 4 (OR, SD, UT, WA) | 2 | 18 | 2 | 22 | ~170 | 66 | 14 |
| Eastern gray squirrel | 39 | 0 | 4 (IL, IA, OK, KS) | 14 | 12 | 10 | 0 | 0 | 18 |
| Fisher | 13 | 2 (MN, NY) | 6 | 4 | 35 | 1 (CT) | ≤149 (realistically ~60-90) | 149 | 8 |

**Per species:**
- **Deer county states:** AL AR CT DE GA IA IL IN KY LA MD MI MO NC NH NY OH OK SC TN VA WI WV.
  - The western states, plus PA, MN, TX, FL, ME and VT, report by management unit.
  - About 20 deer rows rest on prior knowledge, not pages opened this session; see `notes`.
- **Bobcat county states:** IA IL IN KS KY MN MO NY OR SD UT WA WY.
  - Verified: NY, MN, IL, MO, UT, SD, IN. The KS, OR, WA and WY rows are low confidence; they rest on pelt-tag records, and public county tables were not confirmed.
  - Season closed: OH, NH, CT, RI, NJ, DE, MD, CA.
- **Fisher:** legally trapped in ME, NH, VT, NY, MA, CT, PA, WV, MI, WI, MN, MT and ND.
  - North Dakota has a small season in the northeast since 2011.
  - Montana uses quota units; its Cabinet unit has been closed since 2019.
  - Idaho is closed. There is no season in WA, OR, CA, MD, VA, NJ, RI or OH.
- **Coyote:** mostly mail-survey estimates statewide, and 22 states remain unknown.
  - Unlicensed take (landowners, predator control) is largely missing everywhere.
  - WY classes the coyote as a predatory animal and collects no harvest data.
- **Gray squirrel:** no state publishes county-level harvest. The IL harvest survey is the finest public split (by Wildlife Management Unit, gray separate from fox). Several states pool gray and fox squirrels.

## Issues that could change the simulation design

1. **BirdWeather in Brazil and the AF is too sparse to borrow.** 58 stations active in the last 12 months covers 6% of AF cells. An AF acoustic scenario has to be a designed deployment, not a borrowed network.
   - In the L48, the network is young (most stations started in 2024-2026), so trend windows longer than about 2 years have little acoustic data.
   - It is also highly clustered (42% of cells covered).
2. **eDNA sampling frames differ by region.** River-gauging networks cover 75-79% of L48 cells and 98% of AF cells. A realistic eDNA scenario can assume near-complete cell coverage on these frames.
   - NEON aquatic sites (29 in the L48) are far too few to stand alone.
3. **Harvest has county resolution only for deer, and partly for bobcat.**
   - About 1,750 counties report deer harvest by county, and many more states report by unit, which is coarser than a 50 km cell.
   - For coyote, gray squirrel and fisher, harvest is effectively a statewide or regional index. It should enter the simulation as a coarse-scale aggregate (state × year), not as a cell-level stream.
   - Hunter effort is reported in only about half the deer states and fewer for the other species, so effort-corrected harvest cannot be assumed.
