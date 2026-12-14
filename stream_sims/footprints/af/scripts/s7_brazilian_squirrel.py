# s7_brazilian_squirrel.py -- camera and iNat footprint of the Brazilian squirrel in the Atlantic Forest (Roland 2026-11-28:
# replaces the brown howler as the small arboreal species). WI labels merged: Guerlinguetus brasiliensis + Sciurus aestuans
# (in the AF, "aestuans" is the pre-split name; MDD v2.5 accepts Sciurus brasiliensis, subgenus Guerlinguetus). Callosciurus
# inornatus (2 deployments, an Asian species) is treated as a misidentification and not merged.
import duckdb
S = "/private/tmp/claude-503/-Users-rwkays/0a93123a-2bd4-48d1-9b94-198bb64077cb/scratchpad/af"
O = "/Users/rwkays/claude_code/data_integration_arielle/stream_sims_wt/stream_sims/footprints/af"
D = "/Users/rwkays/claude_code/dog_global_CT"
c = duckdb.connect()
c.sql(f"""create table dep as select deployment_id::BIGINT deployment_id, project_id, sensor_start::TIMESTAMP ss, sensor_end::TIMESTAMP se, sensor_days, year, cell_id
          from read_csv_auto('{S}/af_deployments.csv') where excluded = false""")
c.sql(f"""create table ev as select e.deployment_id, e.sp_binomial wi_name, e.event_start, d.year, d.cell_id, d.project_id
          from '{D}/events_all.parquet' e join dep d using(deployment_id)
          where e.sp_binomial in ('Guerlinguetus brasiliensis','Sciurus aestuans','Sciurus brasiliensis','Guerlinguetus ingrami','Sciurus ingrami')
            and e.class_='Mammalia' and e.taxonomy_subtype='wild-animal'
            and e.event_start >= d.ss - interval 1 day and e.event_start <= d.se + interval 1 day""")  # same filter as s3_cam_species.py
by = c.sql("""select wi_name, count(distinct deployment_id) deps, count(distinct cell_id) cells, count(*) events_60s from ev group by 1 order by 2 desc""").df()
m = c.sql("""select count(distinct deployment_id) deps_detecting, count(distinct cell_id) cells_detecting, count(distinct project_id) projects,
                    count(distinct deployment_id) filter (where year between 2016 and 2025) deps_2016_2025,
                    count(distinct deployment_id || '_' || cast(event_start::date as varchar)) detection_days, count(*) events_60s from ev""").df()
tot = c.sql("select count(*) n, sum(sensor_days) cn from dep").df()
yr = c.sql("""select year, count(distinct deployment_id) deps_detecting, count(distinct cell_id) cells_detecting from ev group by 1 order by 1""").df()
m["af_valid_deployments"] = int(tot.n[0]); m["af_camera_nights"] = float(tot.cn[0])
m["naive_occ"] = m.deps_detecting / m.af_valid_deployments; m["r_detdays_per_camnight"] = m.detection_days / m.af_camera_nights
print(by.to_string()); print(m.T.to_string()); print(yr.to_string())
by.to_csv(f"{O}/af_brazilian_squirrel_by_wi_label.csv", index=False); m.to_csv(f"{O}/af_brazilian_squirrel_camera.csv", index=False)
yr.to_csv(f"{O}/af_brazilian_squirrel_camera_by_year.csv", index=False)
