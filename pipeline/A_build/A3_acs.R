# ACS 2016-2020 tract demographics.

source("pipeline/R/00_config.R"); source("pipeline/R/00_functions.R")
suppressPackageStartupMessages(library(tidycensus))

lookup <- fread(file.path(DATA_REV, "tract_lookup.csv"), colClasses = list(character = c("GEOID", "STATEFP", "GEOID_county")))
vars <- c(total_pop = "B03002_001", nhwhite = "B03002_003", nhblack = "B03002_004",
          nhnative = "B03002_005", nhasian = "B03002_006", nhpacific = "B03002_007",
          nhother = "B03002_008", nhtwomore = "B03002_009", hispanic = "B03002_012",
          median_hh_income = "B19013_001", pov_total = "B17001_001", pov_below = "B17001_002",
          tenure_total = "B25003_001", tenure_renter = "B25003_003",
          yr_built_total = "B25034_001", yr_built_1950_59 = "B25034_009",
          yr_built_1940_49 = "B25034_010", yr_built_pre1940 = "B25034_011")

lab <- as.data.table(load_variables(2020, "acs5", cache = TRUE))[name %in% c("B25034_009", "B25034_010", "B25034_011")]
print(lab[, .(name, label)])
stopifnot(grepl("1950 to 1959", lab[name == "B25034_009", label]),
          grepl("1940 to 1949", lab[name == "B25034_010", label]),
          grepl("1939 or earlier", lab[name == "B25034_011", label]))

acs <- rbindlist(lapply(sort(unique(lookup$STATEFP)), function(st) {
  x <- as.data.table(get_acs(geography = "tract", variables = vars, state = st,
                             year = 2020, survey = "acs5", output = "wide"))
  x[GEOID %in% lookup$GEOID]
}))
a <- acs[, .(GEOID,
  total_pop = total_popE, total_pop_moe = total_popM,
  nhwhite = nhwhiteE, nhblack = nhblackE, hispanic = hispanicE, nhasian = nhasianE,
  nhother_all = nhnativeE + nhpacificE + nhotherE + nhtwomoreE,
  median_hh_income = median_hh_incomeE,
  pct_poverty = 100 * pov_belowE / pov_totalE,
  pct_renter  = 100 * tenure_renterE / tenure_totalE,
  pct_pre1960 = 100 * (yr_built_1950_59E + yr_built_1940_49E + yr_built_pre1940E) / yr_built_totalE,
  pct_pre1950 = 100 * (yr_built_1940_49E + yr_built_pre1940E) / yr_built_totalE,
  pct_pre1940 = 100 * yr_built_pre1940E / yr_built_totalE)]
a[, `:=`(pct_nhwhite = 100 * nhwhite / total_pop, pct_nhblack = 100 * nhblack / total_pop,
         pct_hispanic = 100 * hispanic / total_pop, pct_nhasian = 100 * nhasian / total_pop,
         pct_poc = 100 * (total_pop - nhwhite) / total_pop)]
fwrite(a, file.path(DATA_REV, "acs_2016_2020.csv"))

msg("A3 done:", nrow(a), "tracts")
