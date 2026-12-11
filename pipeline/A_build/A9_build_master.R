# Analysis file: one row per tract.

source("pipeline/R/00_config.R"); source("pipeline/R/00_functions.R")
rd <- function(f, ...) fread(file.path(DATA_REV, f), colClasses = list(character = "GEOID"), ...)
lookup <- fread(file.path(DATA_REV, "tract_lookup.csv"), colClasses = list(character = c("GEOID", "cbsa_code", "STATEFP")))
acs <- rd("acs_2016_2020.csv")

# ---- LST -----------------------------------------------------------------------
lst <- rd("modis_lst.csv")
setnames(lst, "lst_mean_summer_c", "lst")

# ---- Yearly exposures -----------------------------------------------------------
fq <- rd("faqsd_summer.csv")
yrs <- merge(lst[, .(GEOID, year, lst)], fq[, .(GEOID, year, pm25 = pm25_summer, o3 = o3_summer)],
             by = c("GEOID", "year"), all = TRUE)
yrs <- yrs[GEOID %in% lookup$GEOID]
fwrite(yrs, file.path(DATA_REV, "master_years.csv"))

# Smoke-excluded PM2.5 (days with Medium/Heavy HMS smoke at the tract removed)
daily <- readRDS(file.path(DATA_REV, "faqsd_daily_jja.rds"))
smoke <- rd("smoke_days.csv"); smoke[, date := as.IDate(date)][, smoke := 1L]
hms <- fread(file.path(DATA_REV, "hms_day_status.csv"))
hms_missing <- mean(hms$status == "missing")
num("hms_days_missing_pct", 100 * hms_missing, 1)
if (hms_missing > 0.10) warning("HMS smoke files missing for ", round(100 * hms_missing), "% of days: smoke-excluded PM2.5 set to NA")
daily <- merge(daily, smoke, by = c("GEOID", "date"), all.x = TRUE)
nosmk <- daily[is.na(smoke), .(pm25_ns = mean(pm25, na.rm = TRUE)), by = .(GEOID, year)]
smk_share <- daily[, .(smoke_day_share = mean(!is.na(smoke))), by = GEOID]
rm(daily); gc()

agg <- function(d, v, min_years = 4) d[is.finite(get(v)), .(m = mean(get(v)), ny = .N), by = GEOID][ny >= min_years]
E <- Reduce(function(a, b) merge(a, b, by = "GEOID", all = TRUE), list(
  agg(yrs, "lst")[,  .(GEOID, lst_summer = m, lst_nyears = ny)],
  agg(yrs, "pm25")[, .(GEOID, pm25_summer = m, pm25_nyears = ny)],
  agg(yrs, "o3")[,   .(GEOID, o3_summer = m)],
  if (hms_missing <= 0.10) agg(nosmk, "pm25_ns")[, .(GEOID, pm25_nosmoke_summer = m)] else data.table(GEOID = character(), pm25_nosmoke_summer = numeric()),
  smk_share))
alt <- Reduce(function(a, b) merge(a, b, by = "GEOID", all = TRUE), list(
  rd("daymet_summer.csv")[, .(daymet_tmax_summer = mean(daymet_tmax_summer, na.rm = TRUE)), by = GEOID],
  rd("prism_summer.csv")[,  .(prism_tmax_summer = mean(prism_tmax_summer, na.rm = TRUE),
                               prism_hi_summer = mean(prism_hi_summer, na.rm = TRUE)), by = GEOID],
  rd("acag_summer.csv")[,   .(acag_pm25_summer = mean(acag_pm25_summer, na.rm = TRUE),
                               acag_pm25_annual = mean(acag_pm25_annual, na.rm = TRUE)), by = GEOID],
  rd("di_summer.csv")[,     .(di_pm25_summer = mean(di_pm25_summer, na.rm = TRUE)), by = GEOID]))

holc <- rd("holc_tracts.csv")
m <- Reduce(function(a, b) merge(a, b, by = "GEOID", all.x = TRUE), list(
  lookup, acs, E, alt, holc, rd("cbd_distance.csv"), rd("segregation_tract.csv")))
m <- merge(m, fread(file.path(DATA_REV, "segregation_cbsa.csv"), colClasses = list(character = "cbsa_code")), by = "cbsa_code", all.x = TRUE)

# ---- Derived variables ------------------------------------------------------------
m[, analytic := total_pop > 0 & is.finite(lst_summer) & is.finite(pm25_summer) &
               is.finite(pct_poc) & is.finite(pct_poverty) & is.finite(pct_renter) & is.finite(pct_pre1960)]
zc <- function(x) (x - mean(x, na.rm = TRUE)) / sd(x, na.rm = TRUE)
for (v in c("lst_summer", "pm25_summer", "o3_summer", "pm25_nosmoke_summer", "daymet_tmax_summer",
            "prism_tmax_summer", "prism_hi_summer", "acag_pm25_summer", "di_pm25_summer")) {
  m[(analytic), (sub("_summer$", "_z", v)) := zc(get(v)), by = cbsa_code]
}
setnames(m, c("lst_z", "pm25_z"), c("lst_z", "pm25_z"))
m[(analytic), ccei := (lst_z + pm25_z) / 2]
m[, dominant_group := fcase(pct_nhwhite >= GROUP_THRESH, "White", pct_nhblack >= GROUP_THRESH, "Black",
                            pct_hispanic >= GROUP_THRESH, "Hispanic", pct_nhasian >= GROUP_THRESH, "Asian",
                            default = "Mixed")]
m[, holc_grade := holc_grade_primary]

fwrite(m, MASTER_PATH, na = "NA")
a <- m[(analytic)]
num("n_tracts", nrow(a), 0); num("n_cbsa", uniqueN(a$cbsa_code), 0)
num("pop_millions", sum(a$total_pop) / 1e6, 1)
num("n_holc_tracts", sum(!is.na(a$holc_grade)), 0); num("n_holc_cbsa", uniqueN(a[!is.na(holc_grade), cbsa_code]), 0)
num("pct_holc_of_sample", 100 * mean(!is.na(a$holc_grade)), 1)
num("n_dropped_incomplete", sum(!m$analytic), 0)
save_numbers("A9_build_master")
print(a[, .N, by = dominant_group])
msg("A9 done:", nrow(a), "analytic tracts in", uniqueN(a$cbsa_code), "CBSAs")
