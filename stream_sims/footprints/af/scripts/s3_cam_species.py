import duckdb, sys
S = "/private/tmp/claude-503/-Users-rwkays/0a93123a-2bd4-48d1-9b94-198bb64077cb/scratchpad/af"
O = "/Users/rwkays/claude_code/data_integration_arielle/stream_sims_wt/stream_sims/footprints/af"
D = "/Users/rwkays/claude_code/dog_global_CT"
c = duckdb.connect()
c.sql(f"""create table dep as select deployment_id::BIGINT deployment_id, project_id, sensor_start::TIMESTAMP ss, sensor_end::TIMESTAMP se,
          sensor_days, year, cell_id, paired_camera_redundant, flag_no_images
          from read_csv_auto('{S}/af_deployments.csv') where excluded = false""")
print(c.sql("select count(*) n, sum(sensor_days) cn, count(*) filter (where year between 2016 and 2025) n1625, sum(sensor_days) filter (where year between 2016 and 2025) cn1625 from dep"))
c.sql(f"""create table mdd as select sp_binomial, any_value(mdd_sciName) mdd from read_csv_auto('{D}/cleaning_outputs/mammal_name_resolution_MDDv2.5.csv') where mdd_sciName is not null group by 1""")
c.sql(f"""create table tr as select replace(sci_name,'_',' ') nm, any_value(order_) ord, any_value(adult_mass_g) mass_g, any_value("terrestrial_non-volant") terr, any_value(foraging_stratum) strat
          from (select *, "order" order_ from read_csv_auto('/Users/rwkays/claude_code/geospatialdata/combine_trait_data.csv', nullstr='NA')) group by 1""")
c.sql(f"""create table tr2 as select replace(iucn2020_binomial,'_',' ') nm, any_value(adult_mass_g) mass_g, any_value("terrestrial_non-volant") terr, any_value(foraging_stratum) strat
          from read_csv_auto('/Users/rwkays/claude_code/geospatialdata/combine_trait_data.csv', nullstr='NA') group by 1""")
# events: 60-s independent events already built in events_all.parquet; keep wild mammals with a binomial, inside the sensor window (+1 d)
c.sql(f"""create table ev as select e.deployment_id, d.project_id, case coalesce(m.mdd, e.sp_binomial) when 'Mazama americana' then 'Mazama rufa' when 'Mazama nanus' then 'Mazama nana' when 'Sciurus brasiliensis' then 'Guerlinguetus brasiliensis' when 'Pecari tajacu' then 'Dicotyles tajacu' when 'Mazama gouazoubira' then 'Subulo gouazoubira' when 'Alouatta clamitans' then 'Alouatta guariba' else coalesce(m.mdd, e.sp_binomial) end sp, e.sp_binomial wi_name, e.order_, e.event_start, e.event_end, d.year, d.cell_id
          from '{D}/events_all.parquet' e join dep d using(deployment_id) left join mdd m on m.sp_binomial = e.sp_binomial
          where e.class_='Mammalia' and e.taxonomy_subtype='wild-animal' and e.sp_binomial is not null and e.sp_binomial <> ''
            and e.genus <> 'Homo' and e.event_start >= d.ss - interval 1 day and e.event_start <= d.se + interval 1 day""")
print(c.sql("select count(*), count(distinct sp), count(distinct deployment_id) from ev"))
c.sql("""create table ev30 as select *, case when lag(event_end) over w is null or event_start - lag(event_end) over w > interval 30 minute then 1 else 0 end newdet
         from ev window w as (partition by deployment_id, sp order by event_start)""")
ndep, cn = c.sql("select count(*), sum(sensor_days) from dep").fetchone()
ndep2, cn2 = c.sql("select count(*), sum(sensor_days) from dep where year between 2016 and 2025").fetchone()
tab = c.sql(f"""
 with a as (select sp, string_agg(distinct wi_name, '; ') wi_names, any_value(order_) wi_order,
              count(distinct deployment_id) deps_detecting, count(distinct cell_id) cells_detecting, count(distinct project_id) projects_detecting,
              count(distinct deployment_id) filter (where year between 2016 and 2025) deps_detecting_2016_2025,
              count(*) events_60s, sum(newdet) detections_30min,
              count(distinct deployment_id || '_' || cast(event_start::date as varchar)) detection_days
            from ev30 group by sp)
 select a.*, {ndep} af_valid_deployments, {cn} af_camera_nights,
        round(deps_detecting / {ndep}, 4) naive_occ_deployments,
        round(deps_detecting_2016_2025 / {ndep2}, 4) naive_occ_2016_2025,
        round(detection_days / {cn}, 5) r_detdays_per_camnight,
        coalesce(t.mass_g, t2.mass_g) adult_mass_g, coalesce(t.terr, t2.terr) terrestrial_nonvolant, coalesce(t.strat, t2.strat) foraging_stratum
 from a left join tr t on t.nm = a.sp left join tr2 t2 on t2.nm = a.sp order by detection_days desc""").df()
import pandas as pd
syn = {"Dicotyles tajacu": "Pecari tajacu", "Subulo gouazoubira": "Mazama gouazoubira", "Mazama rufa": "Mazama americana",
       "Mazama jucunda": "Mazama bororo", "Passalites nemorivagus": "Mazama nemorivaga", "Leopardus colocola": "Leopardus colocolo",
       "Lycalopex gymnocerca": "Lycalopex gymnocercus", "Guerlinguetus brasiliensis": "Sciurus aestuans", "Metachirus myosuros": "Metachirus nudicaudatus",
       "Alouatta clamitans": "Alouatta guariba", "Leopardus emiliae": "Leopardus tigrinus", "Callicebus nigrifrons": "Callicebus nigrifrons"}
trd = c.sql("select nm, mass_g, terr, strat from tr2 union all select nm, mass_g, terr, strat from tr").df().drop_duplicates("nm").set_index("nm")
tab["trait_name_used"] = tab.sp.where(tab.adult_mass_g.notna(), tab.sp.map(syn))
for i in tab.index[tab.adult_mass_g.isna() & tab.trait_name_used.notna()]:
    n = tab.at[i, "trait_name_used"]
    if n in trd.index:
        tab.at[i, "adult_mass_g"] = trd.at[n, "mass_g"]; tab.at[i, "terrestrial_nonvolant"] = trd.at[n, "terr"]; tab.at[i, "foraging_stratum"] = trd.at[n, "strat"]
tab["target_ge1kg_or_primate"] = ((tab.adult_mass_g >= 1000) | (tab.wi_order == "Primates")) & (tab.terrestrial_nonvolant != 0)
tab.to_csv(f"{O}/af_cam_species.csv", index=False)
pd_ = tab[tab.target_ge1kg_or_primate]
print(pd_.head(45)[["sp", "wi_names", "deps_detecting", "detections_30min", "detection_days", "naive_occ_deployments", "r_detdays_per_camnight", "adult_mass_g"]].to_string())
print(tab[tab.wi_order.isin(["Primates","Cetartiodactyla","Perissodactyla"])][["sp","wi_names","deps_detecting","detections_30min","detection_days","r_detdays_per_camnight","adult_mass_g"]].to_string())
print("no mass:", tab[tab.adult_mass_g.isna()][["sp", "deps_detecting"]].head(20).to_string())
