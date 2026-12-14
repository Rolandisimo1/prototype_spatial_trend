#!/usr/bin/env Rscript
# build_af_picks.R -- Atlantic Forest species picks table, rebuilt from the source tables (2026-11-28; replaces the
# hand-written af_species_picks.csv). Small arboreal pick: Brazilian squirrel (Roland 2026-11-28, replacing the brown
# howler), with its camera counts from the merged WI labels (footprints/af/scripts/s7_brazilian_squirrel.py).
suppressPackageStartupMessages(library(data.table))
F <- "/Users/rwkays/claude_code/data_integration_arielle/stream_sims_wt/stream_sims/footprints/af"
cs <- fread(file.path(F, "af_cam_species.csv")); is <- fread(file.path(F, "af_inat_species.csv"))
rc <- fread(file.path(F, "af_species_range_cells.csv")); bs <- fread(file.path(F, "af_brazilian_squirrel_camera.csv"))
pk <- data.table(
  role = c("common generalist", "ungulate", "small arboreal", "wide-ranging carnivore", "low-density"),
  pick = c("Cerdocyon thous", "Dicotyles tajacu", "Guerlinguetus brasiliensis", "Puma concolor", "Panthera onca"),
  runner_up = c("Nasua nasua", "Subulo gouazoubira", "Alouatta guariba", "Leopardus pardalis", "Speothos venaticus"),
  reason = c("on camera in the most AF cells of any species; good iNat signal",
             "second-best detected ungulate on camera; thin in iNat (Subulo is the more balanced runner-up)",
             "Roland 2026-11-28: replaces the howler (too arboreal for ground cameras); strong in both streams",
             "ties ocelot on camera and has about twice its iNat records",
             "the only low-density carnivore with workable camera data (16 cells); bush dog is unusable"))
g <- function(tab, who, col) { v <- tab[[col]][tab[[1]] == who]; if (length(v)) v[1] else NA }
for (w in c("pick", "runner_up")) {
  pk[, paste0(w, "_cam_deps") := vapply(get(w), function(s) as.numeric(g(cs, s, "deps_detecting")), 1)]
  pk[, paste0(w, "_cam_cells") := vapply(get(w), function(s) as.numeric(g(cs, s, "cells_detecting")), 1)]
  pk[, paste0(w, "_inat_records") := vapply(get(w), function(s) as.numeric(g(is, s, "inat_records_2010_2025")), 1)]
  pk[, paste0(w, "_range_cells") := vapply(get(w), function(s) as.numeric(g(rc, s, "n_cells_any_overlap")), 1)]
}
# squirrel: merged WI labels (G. brasiliensis + S. aestuans) and the IUCN S. aestuans polygon (pre-split concept)
pk[pick == "Guerlinguetus brasiliensis", `:=`(pick_cam_deps = bs$deps_detecting, pick_cam_cells = bs$cells_detecting, pick_range_cells = 461)]
fwrite(pk, file.path(F, "af_species_picks.csv")); print(pk[, .(role, pick, pick_cam_deps, pick_cam_cells, pick_inat_records, pick_range_cells)])
