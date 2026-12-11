# Study metropolitan areas and census tracts.

source("pipeline/R/00_config.R"); source("pipeline/R/00_functions.R")
suppressPackageStartupMessages({ library(sf); library(readxl); library(tigris) })
options(tigris_use_cache = TRUE)
sf_use_s2(FALSE)

# ---- 1. Delineation ---------------------------------------------------------
del <- as.data.table(read_xlsx(file.path(RAW, "cbsa_definitions", "cbsa_delineation_2023.xlsx"), skip = 2))
setnames(del, gsub("[^A-Za-z0-9]+", "_", trimws(names(del))))
del <- del[!is.na(CBSA_Code) & grepl("Metropolitan", Metropolitan_Micropolitan_Statistical_Area)]
del[, GEOID_county := paste0(sprintf("%02d", as.integer(FIPS_State_Code)), sprintf("%03d", as.integer(FIPS_County_Code)))]

# ---- 2. Rank by 2020 population (Vintage 2023 CBSA estimates) ---------------
pop_url <- "https://www2.census.gov/programs-surveys/popest/datasets/2020-2023/metro/totals/cbsa-est2023-alldata.csv"
pop_file <- file.path(DATA_REV, "cbsa-est2023-alldata.csv")
if (!file.exists(pop_file)) download.file(pop_url, pop_file, mode = "wb")
pop <- fread(pop_file, encoding = "Latin-1", colClasses = list(character = "CBSA"))
pop <- pop[LSAD == "Metropolitan Statistical Area", .(cbsa_code = CBSA, name = NAME, pop2020 = ESTIMATESBASE2020)]
pop <- pop[cbsa_code %in% del$CBSA_Code][order(-pop2020)]
# Study population: the 50 most populous MSAs in the contiguous US
# (Puerto Rico excluded before ranking: no FAQSD coverage).
pop <- pop[!cbsa_code %in% EXCLUDE_CBSA & !grepl(", PR", name)]
top <- pop[1:N_CBSA_TARGET][, rank := .I][, included := TRUE]
fwrite(top, file.path(DATA_REV, "cbsa_list.csv"))
print(top)
msg("50th metro:", top[N_CBSA_TARGET, name], "| pop", top[N_CBSA_TARGET, pop2020])

# ---- 3. Tracts --------------------------------------------------------------
lk <- del[CBSA_Code %in% top$cbsa_code, .(cbsa_code = CBSA_Code, cbsa_title = CBSA_Title,
                                           state = substr(GEOID_county, 1, 2), GEOID_county)]
states <- sort(unique(lk$state))
tr <- do.call(rbind, lapply(states, function(st) {
  x <- tracts(state = st, year = 2020, cb = FALSE, progress_bar = FALSE)
  x$GEOID_county <- paste0(x$STATEFP, x$COUNTYFP)
  x <- st_cast(x[, c("GEOID", "STATEFP", "GEOID_county", "ALAND", "INTPTLAT", "INTPTLON")], "MULTIPOLYGON")
  x
}))   # sf rbind: tigris returns POLYGON for some states, MULTIPOLYGON for others

# Connecticut: 2020 tracts -> 2022 planning regions by largest overlap
if ("09" %in% states) {
  ct_pr <- counties(state = "09", year = 2022, cb = FALSE, progress_bar = FALSE)
  ct_tr <- tr[tr$STATEFP == "09", ]
  ct_tr_p <- st_transform(ct_tr, 5070); ct_pr_p <- st_transform(ct_pr, 5070)
  ov <- suppressWarnings(st_intersection(ct_tr_p[, "GEOID"], ct_pr_p[, c("GEOID")]))
  ov$a <- as.numeric(st_area(ov))
  ov <- as.data.table(st_drop_geometry(ov))
  setnames(ov, c("GEOID", "GEOID.1"), c("GEOID", "PR"))
  best <- ov[order(-a)][, .SD[1], by = GEOID][, share := NA_real_]
  tot <- ov[, .(tot = sum(a)), by = GEOID]
  best <- merge(best, tot, by = "GEOID"); best[, share := a / tot]
  msg("CT tracts assigned to planning regions:", nrow(best), "| min overlap share:", f2(min(best$share), 3))
  tr$GEOID_county[tr$STATEFP == "09"] <- best$PR[match(tr$GEOID[tr$STATEFP == "09"], best$GEOID)]
}

tr <- merge(tr, as.data.frame(unique(lk[, .(GEOID_county, cbsa_code, cbsa_title)])), by = "GEOID_county")
tr <- tr[tr$ALAND > 0, ]                                   # drop water-only tracts
tr$principal_state <- sapply(strsplit(sub(".*, ", "", tr$cbsa_title), "-"), `[`, 1)
st_abb <- c(setNames(tigris::fips_codes$state_code, tigris::fips_codes$state))
tr$region <- REGION_OF_STATE[st_abb[tr$principal_state]]
tr$lon <- as.numeric(tr$INTPTLON); tr$lat <- as.numeric(tr$INTPTLAT)
tr <- st_transform(tr, 4326)

lookup <- as.data.table(st_drop_geometry(tr))[, .(GEOID, STATEFP, GEOID_county, cbsa_code, cbsa_title, region, lon, lat, ALAND)]
fwrite(lookup, file.path(DATA_REV, "tract_lookup.csv"))
st_write(tr[, c("GEOID", "cbsa_code")], file.path(DATA_REV, "tracts_study.gpkg"), delete_dsn = TRUE, quiet = TRUE)

msg("A1 done:", nrow(lookup), "tracts in", uniqueN(lookup$cbsa_code), "CBSAs")
