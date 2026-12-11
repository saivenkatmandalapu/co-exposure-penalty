# EPA FAQSD daily PM2.5 and ozone; summer means on 2020 tracts.

source("pipeline/R/00_config.R"); source("pipeline/R/00_functions.R")
lookup <- fread(file.path(DATA_REV, "tract_lookup.csv"), colClasses = list(character = "GEOID"))
study20 <- lookup$GEOID
study_states <- unique(substr(study20, 1, 2))

# ---- Relationship file 2020 <-> 2010 tracts --------------------------------
rel_url  <- "https://www2.census.gov/geo/docs/maps-data/data/rel2020/tract/tab20_tract20_tract10_natl.txt"
rel_file <- file.path(DATA_REV, "tab20_tract20_tract10_natl.txt")
if (!file.exists(rel_file)) download.file(rel_url, rel_file, mode = "wb")
rel <- fread(rel_file, sep = "|", colClasses = "character")
g20 <- grep("^GEOID_TRACT_20$", names(rel), value = TRUE); g10 <- grep("^GEOID_TRACT_10$", names(rel), value = TRUE)
a20 <- grep("^AREALAND_TRACT_20$", names(rel), value = TRUE); ap <- grep("^AREALAND_PART$", names(rel), value = TRUE)
stopifnot(length(c(g20, g10, a20, ap)) == 4)
rel <- rel[get(g20) %in% study20, .(GEOID20 = get(g20), GEOID10 = get(g10),
                                    w = as.numeric(get(ap)) / as.numeric(get(a20)))]
rel <- rel[is.finite(w) & w > 0][, w := w / sum(w), by = GEOID20]   # land-area shares sum to 1
msg("relationship rows:", nrow(rel), "| 2020 tracts covered:", uniqueN(rel$GEOID20), "of", length(study20))

read_faqsd <- function(f) {
  hdr <- names(fread(f, nrows = 0))
  if ("Loc_Label1" %in% hdr) {                         # 2015-2016 format
    x <- fread(f, select = c("Date", "Loc_Label1", "Prediction"), colClasses = list(character = "Loc_Label1"))
    setnames(x, c("Date", "fips", "val")); x[, date := as.IDate(Date, format = "%b-%d-%Y")]
  } else {                                              # 2017+ format
    vcol <- hdr[5]
    x <- fread(f, select = c("Date", "FIPS", vcol), colClasses = list(character = "FIPS"))
    setnames(x, c("Date", "fips", "val")); x[, date := as.IDate(Date, format = "%Y/%m/%d")]
  }
  x[, Date := NULL]
  x[, fips := paste0(strrep("0", pmax(0, 11 - nchar(fips))), fips)]
  x[month(date) %in% SUMMER_MONTHS & substr(fips, 1, 2) %in% study_states]
}

process <- function(dir, pattern, name) {
  files <- sort(list.files(file.path(RAW, "epa_faqsd", dir), pattern = pattern, full.names = TRUE))
  rbindlist(lapply(files, function(f) {
    x <- read_faqsd(f); yr <- year(x$date[1])
    s10 <- mean(unique(x$fips) %in% rel$GEOID10); s20 <- mean(study20 %in% unique(x$fips))
    # 2010-geography files contain only ~75% of 2020 codes (unchanged tracts);
    # a 2020-geography file contains essentially all of them.
    # (checked on real files: 2015/2017 contain 73% of study 2020 codes)
    geo <- if (s20 > 0.90) "2020" else "2010"
    msg(name, yr, "| rows", nrow(x), "| share of file tracts in 2010 set", f2(s10, 3),
        "| share of study 2020 tracts present", f2(s20, 3), "-> geography", geo)
    if (geo == "2010") {
      y <- merge(rel, x, by.x = "GEOID10", by.y = "fips", allow.cartesian = TRUE)
      y <- y[, .(val = sum(w * val) / sum(w), wcov = sum(w)), by = .(GEOID = GEOID20, date)]
      y <- y[wcov >= 0.5][, wcov := NULL]               # require >=50% of land area with data
    } else {
      y <- x[fips %in% study20, .(GEOID = fips, date, val)]
    }
    y[, year := yr]; y
  }))
}

pm <- process("pm25", "pm25.*\\.txt$", "PM2.5"); setnames(pm, "val", "pm25")
o3 <- process("ozone", "ozone.*\\.txt$", "O3");  setnames(o3, "val", "o3")
daily <- merge(pm, o3, by = c("GEOID", "date", "year"), all = TRUE)
saveRDS(daily, file.path(DATA_REV, "faqsd_daily_jja.rds"), compress = "xz")

summer <- daily[, .(pm25_summer = mean(pm25, na.rm = TRUE), o3_summer = mean(o3, na.rm = TRUE),
                    n_days = sum(!is.na(pm25))), by = .(GEOID, year)]
fwrite(summer, file.path(DATA_REV, "faqsd_summer.csv"))

cov <- summer[, .(years_with_pm = sum(is.finite(pm25_summer))), by = GEOID][, .N, by = years_with_pm][order(years_with_pm)]
print(cov); write_tab(cov, "A4_faqsd_year_coverage")
msg("A4 done")
