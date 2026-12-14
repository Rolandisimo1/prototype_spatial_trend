suppressMessages({library(sf); library(data.table)})
sf_use_s2(FALSE)
S <- "/private/tmp/claude-503/-Users-rwkays/0a93123a-2bd4-48d1-9b94-198bb64077cb/scratchpad/af"
O <- "/Users/rwkays/claude_code/data_integration_arielle/stream_sims_wt/stream_sims/footprints/af"
x <- fread(file.path(S, "inat_afbox.csv"))
cat("bbox rows", nrow(x), " distinct id", uniqueN(x$id), "\n")
x <- unique(x, by = "id")
crs <- st_crs("ESRI:102033")
af <- st_read(file.path(S, "af_ibge_102033.gpkg"), quiet = TRUE)
grid <- st_read(file.path(O, "af_grid50.gpkg"), quiet = TRUE)
p <- st_transform(st_as_sf(x, coords = c("lon", "lat"), crs = 4326, remove = FALSE), crs)
x[, in_af := lengths(st_intersects(p, af)) > 0]
x[, cell_id := vapply(st_intersects(p, grid), function(i) if (length(i)) grid$cell_id[i[1]] else NA_integer_, 1L)]
x[, year := as.integer(substr(observed_on, 1, 4))]
a <- x[in_af == TRUE]
cat("in AF all:", nrow(a), "\n")
print(a[, .N, by = .(quality_grade, captive_cultivated)])
print(a[, .N, by = taxon_class_name][order(-N)][1:5])
a <- a[captive_cultivated == FALSE & quality_grade %in% c("research", "needs_id") & taxon_class_name == "Mammalia" &
       !(taxon_genus_name %in% c("Homo"))]
cat("AF, wild, verifiable mammals, excl Homo:", nrow(a), "  obscured share:", mean(a$coordinates_obscured == TRUE), "\n")
cat("positional_accuracy > 5000 m share:", mean(a$positional_accuracy > 5000, na.rm = TRUE), " NA share:", mean(is.na(a$positional_accuracy)), "\n")
# domestic taxa the effort term should not count
dom <- c("Canis familiaris", "Felis catus", "Bos taurus", "Equus caballus", "Capra hircus", "Ovis aries", "Equus asinus", "Bubalus bubalis",
         "Canis lupus familiaris", "Sus domesticus", "Felis silvestris catus", "Bos indicus")
a[, domestic := taxon_species_name %in% dom | scientific_name %in% dom]
cat("domestic records removed:", a[domestic == TRUE, .N], "\n")
a <- a[domestic == FALSE]
fwrite(a, file.path(S, "inat_af_clean.csv"))
w <- a[year >= 2010 & year <= 2025]
by_year <- w[, .(records_all_mammals = .N, records_research = sum(quality_grade == "research"), observers = uniqueN(user_id),
                 cells_with_records = uniqueN(cell_id[!is.na(cell_id)]), records_in_grid = sum(!is.na(cell_id))), by = year][order(year)]
print(by_year)
fwrite(by_year, file.path(O, "af_inat_by_year.csv"))
eff <- w[!is.na(cell_id), .(mammal_records = .N, research_grade = sum(quality_grade == "research"), observers = uniqueN(user_id)), by = .(cell_id, year)][order(year, cell_id)]
fwrite(eff, file.path(O, "af_inat_effort_cell_year.csv"))
cat("cells with any iNat mammal 2010-2025:", eff[, uniqueN(cell_id)], " of", nrow(grid), "\n")
cat("2016-2025 mean records/yr:", by_year[year %in% 2016:2025, mean(records_all_mammals)], " mean cells/yr:", by_year[year %in% 2016:2025, mean(cells_with_records)], "\n")
# species (species-level; research + needs_id; synonyms merged)
syn <- c("Pecari tajacu" = "Dicotyles tajacu", "Tayassu tajacu" = "Dicotyles tajacu", "Mazama gouazoubira" = "Subulo gouazoubira",
         "Alouatta clamitans" = "Alouatta guariba", "Mazama nemorivaga" = "Passalites nemorivagus", "Sciurus aestuans" = "Guerlinguetus brasiliensis",
         "Guerlinguetus aestuans" = "Guerlinguetus brasiliensis", "Leopardus colocolo" = "Leopardus colocola", "Lycalopex gymnocercus" = "Lycalopex gymnocerca",
         "Puma yagouaroundi" = "Herpailurus yagouaroundi", "Mazama americana" = "Mazama rufa", "Mazama nanus" = "Mazama nana", "Sciurus brasiliensis" = "Guerlinguetus brasiliensis", "Mazama bororo" = "Mazama jucunda")
a2 <- w[!is.na(taxon_species_name) & taxon_species_name != ""]
a2[, sp := fifelse(taxon_species_name %in% names(syn), syn[taxon_species_name], taxon_species_name)]
sp <- a2[, .(inat_records_2010_2025 = .N, research_grade = sum(quality_grade == "research"),
             records_2016_2025 = sum(year >= 2016), cells = uniqueN(cell_id[!is.na(cell_id)]),
             cell_years = uniqueN(paste(cell_id, year)[!is.na(cell_id)]), observers = uniqueN(user_id),
             names_merged = paste(sort(unique(taxon_species_name)), collapse = "; "),
             order = taxon_order_name[1], common = common_name[1]), by = sp][order(-inat_records_2010_2025)]
fwrite(sp, file.path(O, "af_inat_species.csv"))
print(sp[1:40, .(sp, inat_records_2010_2025, research_grade, cells, cell_years, order, names_merged)])
print(sp[grepl("Alouatta|Callithrix|Mazama|Subulo|Dicotyles|Puma|Leopardus|Panthera|Speothos|Cerdocyon|Tayassu|Passalites", sp), .(sp, inat_records_2010_2025, research_grade, cells, names_merged)])
