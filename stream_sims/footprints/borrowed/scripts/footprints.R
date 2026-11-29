suppressMessages(library(sf)); sf_use_s2(FALSE)
S  <- "/private/tmp/claude-503/-Users-rwkays/0a93123a-2bd4-48d1-9b94-198bb64077cb/scratchpad/borrowed/dl"
O  <- "/Users/rwkays/claude_code/data_integration_arielle/stream_sims_wt/stream_sims/footprints/borrowed"
st <- st_read("/Users/rwkays/claude_code/data_integration_arielle/prototype_spatial_trend/states/cb_2022_us_state_20m.shp", quiet=TRUE)
l48 <- st_union(st_transform(st[!st$STUSPS %in% c("AK","HI","PR"),], 5070))
bio <- st_read(file.path(S,"biomas/lm_bioma_250.shp"), quiet=TRUE)
br_crs <- "+proj=aea +lat_0=-12 +lon_0=-54 +lat_1=-2 +lat_2=-22 +datum=WGS84 +units=m"
bio <- st_make_valid(st_transform(bio, br_crs))
bra <- st_union(bio); af <- st_union(bio[bio$CD_Bioma==4,])
regions <- list(L48=list(poly=l48,crs=5070), Brazil=list(poly=bra,crs=br_crs), AtlanticForest=list(poly=af,crs=br_crs))
grids <- lapply(regions, function(r){ g <- st_make_grid(r$poly, cellsize=50000, square=TRUE)
  g <- st_sf(geometry=g); keep <- lengths(st_intersects(st_centroid(g), r$poly))>0; g[keep,] })
area_km2 <- sapply(regions, function(r) as.numeric(st_area(r$poly))/1e6)
cat("areas km2:", round(area_km2), " grid cells:", sapply(grids,nrow), "\n")
summ <- function(pts, region, label){
  r <- regions[[region]]; p <- st_transform(pts, r$crs)
  inside <- lengths(st_intersects(p, r$poly))>0; p <- p[inside,]
  g <- grids[[region]]; k <- lengths(st_intersects(g, p))
  data.frame(stream=label, region=region, n_sites=nrow(p), region_area_km2=round(area_km2[[region]]),
    sites_per_10k_km2=round(nrow(p)/area_km2[[region]]*1e4,3),
    sites_per_50km_cell=round(nrow(p)/area_km2[[region]]*2500,3),
    n_50km_cells=nrow(g), cells_with_ge1=sum(k>0), frac_cells_ge1=round(mean(k>0),3),
    frac_cells_ge5=round(mean(k>=5),3), median_per_occupied_cell=ifelse(any(k>0),median(k[k>0]),NA))
}
mk <- function(df,lon="lon",lat="lat") st_as_sf(df[!is.na(df[[lat]]) & !is.na(df[[lon]]),], coords=c(lon,lat), crs=4326, remove=FALSE)
out <- list()
## BirdWeather
bw <- read.csv(file.path(S,"bw_all.csv"), stringsAsFactors=FALSE)
bw$latest <- as.Date(substr(bw$latest_detection,1,10)); bw$earliest <- as.Date(substr(bw$earliest_detection,1,10))
bw$fixed <- bw$type %in% c("puc","birdnetpi","stream_audio","stream_youtube")
bw$active_12mo <- !is.na(bw$latest) & bw$latest >= as.Date("2025-11-28")
bw$active_30d  <- !is.na(bw$latest) & bw$latest >= as.Date("2026-10-29")
bw$detected_2025 <- !is.na(bw$latest) & bw$latest >= as.Date("2025-01-01") & (is.na(bw$earliest) | bw$earliest <= as.Date("2025-12-31"))
bwp <- mk(bw[bw$fixed,])
for (rg in names(regions)) {
  out[[length(out)+1]] <- summ(bwp, rg, "BirdWeather fixed stations, any record")
  out[[length(out)+1]] <- summ(bwp[bwp$detected_2025,], rg, "BirdWeather fixed, detections spanning 2025")
  out[[length(out)+1]] <- summ(bwp[bwp$active_12mo,], rg, "BirdWeather fixed, detection in last 12 mo")
  out[[length(out)+1]] <- summ(bwp[bwp$active_30d,], rg, "BirdWeather fixed, detection in last 30 d")
}
# region flags for station file + growth
flag <- function(p, rg){ r <- regions[[rg]]; lengths(st_intersects(st_transform(p,r$crs), r$poly))>0 }
bwp$in_L48 <- flag(bwp,"L48"); bwp$in_Brazil <- flag(bwp,"Brazil"); bwp$in_AF <- flag(bwp,"AtlanticForest")
write.csv(st_drop_geometry(bwp[bwp$in_L48 | bwp$in_Brazil, c("station_id","type","country","state","lat","lon","location_privacy","earliest_detection","latest_detection","detected_2025","active_12mo","active_30d","in_L48","in_Brazil","in_AF")]),
  file.path(O,"birdweather_stations_L48_Brazil.csv"), row.names=FALSE)
gr <- do.call(rbind, lapply(2018:2026, function(y){ d <- st_drop_geometry(bwp)
  act <- !is.na(d$earliest) & !is.na(d$latest) & as.numeric(format(d$earliest,"%Y"))<=y & d$latest>=as.Date(sprintf("%d-01-01",y))
  new <- !is.na(d$earliest) & as.numeric(format(d$earliest,"%Y"))==y
  data.frame(year=y, L48_active_span=sum(act & d$in_L48), L48_new=sum(new & d$in_L48),
             Brazil_active_span=sum(act & d$in_Brazil), Brazil_new=sum(new & d$in_Brazil),
             AF_active_span=sum(act & d$in_AF), AF_new=sum(new & d$in_AF)) }))
write.csv(gr, file.path(O,"birdweather_growth_by_year.csv"), row.names=FALSE); print(gr)
## NEON aquatic
ne <- mk(read.csv(file.path(S,"neon_aquatic.csv")))
out[[length(out)+1]] <- summ(ne, "L48", "NEON aquatic sites")
## ANA
an <- read.csv(file.path(S,"ana_flu.csv"), stringsAsFactors=FALSE, colClasses="character")
an$lat <- as.numeric(an$Latitude); an$lon <- as.numeric(an$Longitude); anp <- mk(an)
anp$in_AF <- flag(anp,"AtlanticForest")
for (rg in c("Brazil","AtlanticForest")) {
  out[[length(out)+1]] <- summ(anp, rg, "ANA fluviometric stations, all inventory (incl. closed)")
  out[[length(out)+1]] <- summ(anp[anp$Operando=="1",], rg, "ANA fluviometric stations, operating")
  out[[length(out)+1]] <- summ(anp[anp$Operando=="1" & anp$TipoEstacaoQualAgua=="1",], rg, "ANA fluviometric stations, operating with water-quality sampling")
}
write.csv(st_drop_geometry(anp[,c("Codigo","Nome","nmEstado","RioNome","lat","lon","ResponsavelSigla","OperadoraSigla","Operando","TipoEstacaoQualAgua","TipoEstacaoTelemetrica","PeriodoQualAguaInicio","in_AF")]),
  file.path(O,"ana_fluviometric_stations_brazil.csv"), row.names=FALSE)
## NWIS
nf <- list.files(file.path(S,"nwis"), pattern="rdb$", full.names=TRUE)
rd <- function(f){ x <- readLines(f); x <- x[!grepl("^#",x)]; if(length(x)<3) return(NULL)
  d <- read.delim(text=paste(x[-2],collapse="\n"), colClasses="character"); d$iv <- grepl("_iv",f); d }
nw <- do.call(rbind, lapply(nf, rd)); nw$lat <- as.numeric(nw$dec_lat_va); nw$lon <- as.numeric(nw$dec_long_va)
nwa <- nw[!nw$iv,]; nwa <- nwa[!duplicated(paste(nwa$agency_cd,nwa$site_no)),]
ivset <- paste(nw$agency_cd,nw$site_no)[nw$iv]; nwa$has_iv <- paste(nwa$agency_cd,nwa$site_no) %in% ivset
cat("NWIS rows", nrow(nwa), table(nwa$site_tp_cd), "iv", sum(nwa$has_iv), "missing coords", sum(is.na(nwa$lat)), "\n")
nwp <- mk(nwa)
out[[length(out)+1]] <- summ(nwp, "L48", "USGS NWIS active surface-water sites (ST+LK+ES)")
out[[length(out)+1]] <- summ(nwp[nwp$site_tp_cd=="ST",], "L48", "USGS NWIS active stream sites (ST)")
out[[length(out)+1]] <- summ(nwp[nwp$has_iv,], "L48", "USGS NWIS active surface-water sites with continuous (iv) data")
write.csv(st_drop_geometry(nwp[,c("agency_cd","site_no","station_nm","site_tp_cd","lat","lon","huc_cd","has_iv")]), file.path(O,"nwis_active_surface_water_sites_L48.csv"), row.names=FALSE)
write.csv(read.csv(file.path(S,"neon_aquatic.csv")), file.path(O,"neon_aquatic_sites.csv"), row.names=FALSE)
res <- do.call(rbind,out); write.csv(res, file.path(O,"borrowed_footprint_densities.csv"), row.names=FALSE)
print(res[,c(1,2,3,5,6,8,9,10,11)])
