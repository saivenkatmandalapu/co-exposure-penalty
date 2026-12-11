# Descriptive statistics, rates by group and the joint-disparity decomposition.

source("pipeline/R/00_config.R"); source("pipeline/R/00_functions.R")
m <- read_master()
a <- m[(analytic)]
add_exceed(a)                                   # primary: within-CBSA 80th pct, analytic sample

# ---- Table 1 -------------------------------------------------------------------
v <- c(total_pop = "Population", pct_nhwhite = "% Non-Hispanic White", pct_nhblack = "% Non-Hispanic Black",
       pct_hispanic = "% Hispanic", pct_nhasian = "% Non-Hispanic Asian", pct_poc = "% People of colour",
       median_hh_income = "Median household income ($)", pct_poverty = "% Below poverty",
       pct_renter = "% Renter occupied", pct_pre1960 = "% Housing built before 1960",
       lst_summer = "Summer LST (deg C)", pm25_summer = "Summer PM2.5 (ug/m3)",
       o3_summer = "Summer ozone, MDA8 (ppb)", ccei = "CCEI", j = "Joint hotspot (0/1)")
t1 <- rbindlist(lapply(names(v), function(x) { y <- a[[x]]; y <- y[is.finite(y)]
  data.table(Variable = v[[x]], N = length(y), Mean = mean(y), SD = sd(y),
             P25 = quantile(y, .25, names = FALSE), Median = median(y), P75 = quantile(y, .75, names = FALSE)) }))
write_tab(t1, "table1_descriptives")

num("pop_weighted_pct_poc", wmean(a$pct_poc, a$total_pop), 1)
cb <- a[, .(poc = wmean(pct_poc, total_pop)), by = cbsa_code]
num("cbsa_pct_poc_p25", quantile(cb$poc, .25), 0); num("cbsa_pct_poc_p75", quantile(cb$poc, .75), 0)
num("joint_rate_tracts_pct", 100 * mean(a$j), 1)
num("joint_pop_millions", sum(a$j * a$total_pop) / 1e6, 1)
num("mean_lst", mean(a$lst_summer), 1); num("mean_pm25", mean(a$pm25_summer), 2); num("mean_o3", mean(a$o3_summer, na.rm = TRUE), 1)
num("ccei_sd", sd(a$ccei), 2)
num("within_cbsa_corr_lst_pm", cor(a$lst_z, a$pm25_z), 2)
num("lst_years_complete_pct", 100 * mean(a$lst_nyears == 6), 1)
num("pm_years_complete_pct", 100 * mean(a$pm25_nyears == 6), 1)

# ---- Table 2: rates by predominant composition --------------------------------
r <- group_rates(a, "dominant_group")
r[, CER_pooled := P_joint / (P_heat * P_pm)]
r[, CER_strat := sapply(dominant_group, function(g) cer_strat(a[dominant_group == g]))]
r[, OR_MH := sapply(dominant_group, function(g) or_mh(a[dominant_group == g]))]
W <- r[dominant_group == "White"]
r[, `:=`(heat_ratio = P_heat / W$P_heat, pm_ratio = P_pm / W$P_pm, joint_ratio = P_joint / W$P_joint)]
r <- r[match(c("White", "Black", "Hispanic", "Mixed", "Asian"), dominant_group)]
write_tab(r, "table2_rates_by_group")
for (g in r$dominant_group) {
  k <- tolower(g); x <- r[dominant_group == g]
  num(paste0("n_tracts_", k), x$n_tracts, 0); num(paste0("n_cbsa_", k), x$n_cbsa, 0)
  num(paste0("P_heat_", k), 100 * x$P_heat, 1); num(paste0("P_pm_", k), 100 * x$P_pm, 1)
  num(paste0("P_joint_", k), 100 * x$P_joint, 1)
  num(paste0("heat_ratio_", k), x$heat_ratio, 2); num(paste0("pm_ratio_", k), x$pm_ratio, 2)
  num(paste0("joint_ratio_", k), x$joint_ratio, 2)
}


B <- r[dominant_group == "Black"]
dec <- data.table(heat_ratio = B$heat_ratio, pm_ratio = B$pm_ratio,
                  independence_implied = B$heat_ratio * B$pm_ratio,
                  dependence_ratio = B$CER_pooled / W$CER_pooled,
                  joint_ratio = B$joint_ratio)
dec[, check := heat_ratio * pm_ratio * dependence_ratio - joint_ratio]
stopifnot(abs(dec$check) < 1e-10)
write_tab(dec, "decomposition_black_white")
num("independence_implied_bw", dec$independence_implied, 2)
num("dependence_ratio_bw", dec$dependence_ratio, 2)

# Western predominantly Black tracts
wb <- a[region == "West" & dominant_group == "Black"]
num("west_black_tracts", nrow(wb), 0)
num("west_black_joint_pct", if (nrow(wb)) 100 * wmean(wb$j, wb$total_pop) else NA, 1)
num("west_black_cbsas", uniqueN(wb$cbsa_code), 0)

save_numbers("B1_descriptives")
print(r[, .(dominant_group, n_tracts, P_heat, P_pm, P_joint, joint_ratio, CER_pooled, CER_strat)])
