import duckdb
S = "/private/tmp/claude-503/-Users-rwkays/0a93123a-2bd4-48d1-9b94-198bb64077cb/scratchpad/af"
F = "/Users/rwkays/claude_code/data_in/globaliNAt/GiNat_mams_all_raw.csv"
c = duckdb.connect(); c.sql("SET threads=8; SET memory_limit='8GB'")
src = f"""read_csv('{F}', header=true, all_varchar=true, parallel=true, ignore_errors=true, max_line_size=10000000)"""
c.sql(f"""copy (select id, observed_on, quality_grade, captive_cultivated, coordinates_obscured, positional_accuracy, public_positional_accuracy, geoprivacy, taxon_geoprivacy,
          try_cast(latitude as double) lat, try_cast(longitude as double) lon, scientific_name, taxon_species_name, taxon_genus_name, taxon_family_name, taxon_order_name, taxon_class_name,
          common_name, place_country_name, user_id
          from {src} where try_cast(latitude as double) between -34 and -2.5 and try_cast(longitude as double) between -59 and -34)
          to '{S}/inat_afbox.parquet' (format parquet)""")
print(c.sql(f"select count(*), count(distinct place_country_name) from '{S}/inat_afbox.parquet'"))
print(c.sql(f"select place_country_name, count(*) n from '{S}/inat_afbox.parquet' group by 1 order by n desc limit 8"))
print(c.sql(f"select quality_grade, captive_cultivated, count(*) from '{S}/inat_afbox.parquet' group by all"))
