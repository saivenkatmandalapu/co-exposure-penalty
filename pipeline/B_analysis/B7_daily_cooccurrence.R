# Daily compound heat and PM2.5 days.

source("pipeline/R/00_config.R"); source("pipeline/R/00_functions.R")
m <- read_master()
a <- m[(analytic)]; add_exceed(a)
fq <- readRDS(file.path(DATA_REV, "faqsd_daily_jja.rds"))[GEOID %in% a$GEOID, .(GEOID, date, pm25)]
dm <- fread(file.path(DATA_REV, "daymet_tmax_daily_jja.csv.gz"), colClasses = list(character = "GEOID"))
dm[, date := as.IDate(date)]
x <- merge(fq, dm, by = c("GEOID", "date"))
x <- merge(x, a[, .(GEOID, cbsa_code)], by = "GEOID")
rm(fq, dm); gc()
x[, `:=`(hot_rel = daymet_tmax > quantile(daymet_tmax, 0.9, na.rm = TRUE),
         pol_rel = pm25 > quantile(pm25, 0.9, na.rm = TRUE)), by = cbsa_code]
x[, `:=`(comp_rel = hot_rel & pol_rel, comp_abs = daymet_tmax >= 32.2 & pm25 >= 15)]
nsum <- uniqueN(year(x$date))
tc <- x[, .(comp_rel = sum(comp_rel, na.rm = TRUE) / nsum, comp_abs = sum(comp_abs, na.rm = TRUE) / nsum,
            hot_rel = sum(hot_rel, na.rm = TRUE) / nsum, pol_rel = sum(pol_rel, na.rm = TRUE) / nsum,
            days = .N), by = GEOID]
rm(x); gc()
a <- merge(a, tc, by = "GEOID")
fwrite(tc, file.path(DATA_REV, "compound_days_by_tract.csv"))

stat <- function(d) {
  g <- d[dominant_group %in% GROUPS_MAIN, .(rel = wmean(comp_rel, total_pop), abs = wmean(comp_abs, total_pop)), by = dominant_group]
  c(white_rel = g[dominant_group == "White", rel], black_rel = g[dominant_group == "Black", rel],
    hisp_rel = g[dominant_group == "Hispanic", rel],
    bw_rel = g[dominant_group == "Black", rel] / g[dominant_group == "White", rel],
    white_abs = g[dominant_group == "White", abs], black_abs = g[dominant_group == "Black", abs],
    bw_abs = g[dominant_group == "Black", abs] / g[dominant_group == "White", abs],
    hotspot_vs_not_rel = d[j == 1, wmean(comp_rel, total_pop)] / d[j == 0, wmean(comp_rel, total_pop)],
    rank_corr_ccei_rel = cor(d$ccei, d$comp_rel, method = "spearman"))
}
th <- stat(a); bt <- block_boot(a[, .(cbsa_code, dominant_group, total_pop, comp_rel, comp_abs, j, ccei)], stat, B = B_BOOT)
res <- data.table(stat = names(th), est = th, lo = apply(bt, 2, function(z) pct_ci(z)[1]), hi = apply(bt, 2, function(z) pct_ci(z)[2]))
write_tab(res, "tableS_daily_compound_days")
for (k in res$stat) { num(paste0("daily_", k), res[stat == k, est], 2); num(paste0("daily_", k, "_lo"), res[stat == k, lo], 2); num(paste0("daily_", k, "_hi"), res[stat == k, hi], 2) }
save_numbers("B7_daily_cooccurrence")
print(res)
