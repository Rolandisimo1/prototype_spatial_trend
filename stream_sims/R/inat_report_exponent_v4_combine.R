# combines the per-species outputs of inat_report_exponent_v4.R into design/inat_report_exponent_l48_v4.csv (run from stream_sims/)
suppressPackageStartupMessages(library(data.table)); options(width=220); D <- "design/"
f <- list.files(D, "^inat_report_exponent_l48_v4_.*csv$", full.names=TRUE); x <- rbindlist(lapply(f, fread))
x[, se_d1 := sqrt(cam_se_logpop^2+inat_se_logpop^2)]; x[, se_d2 := sqrt(cam_se_logpop_sq^2+inat_se_logpop_sq^2)]
o <- fread(file.path(D,"inat_report_exponent_l48_v2.csv"))[,.(species, old_d1=report_d1_logpop, old_d2=report_d2_logpop_sq)]
if (nrow(x)==5) { stopifnot(!file.exists(file.path(D,"inat_report_exponent_l48_v4.csv"))); fwrite(x, file.path(D,"inat_report_exponent_l48_v4.csv")) }
print(merge(x[,.(species,cam_site_years,cam_detecting,cam_b=round(cam_b_logpop,3),inat_b=round(inat_b_logpop,3),d1=round(report_d1_logpop,3),se1=round(se_d1,3),d2=round(report_d2_logpop_sq,3),se2=round(se_d2,3),real=round(top10_real,2),sim=round(top10_sim_median,2),lo=round(top10_sim_lo,2),hi=round(top10_sim_hi,2),ok=top10_in_18_47)],o,by="species"))
