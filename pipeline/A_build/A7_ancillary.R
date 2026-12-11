# Distance to city centre, smoke days and segregation measures.

source("pipeline/R/00_config.R"); source("pipeline/R/00_functions.R")
suppressPackageStartupMessages({ library(sf); library(tigris) })
options(tigris_use_cache = TRUE); sf_use_s2(TRUE)
lookup <- fread(file.path(DATA_REV, "tract_lookup.csv"), colClasses = list(character = c("GEOID", "cbsa_code", "STATEFP")))
pts <- st_as_sf(lookup, coords = c("lon", "lat"), crs = 4326)

# ---- 1. Principal-city centres -----------------------------------------------
cb <- unique(lookup[, .(cbsa_code, cbsa_title)])
cb[, city := sub("[-,/].*$", "", cbsa_title)]
cb[, st := sub("-.*$", "", sub(".*, ", "", cbsa_title))]
fips <- unique(as.data.table(tigris::fips_codes)[, .(st = state, state_code)])
cb <- merge(cb, fips, by = "st")
cb[city == "Urban Honolulu", city := "Urban Honolulu"]
cen <- rbindlist(lapply(seq_len(nrow(cb)), function(i) {
  pl <- as.data.table(places(state = cb$state_code[i], year = 2020, cb = FALSE, progress_bar = FALSE))
  m <- pl[NAME == cb$city[i]]
  if (!nrow(m)) m <- pl[grepl(paste0("^", cb$city[i]), NAME)][order(-ALAND)][1]
  data.table(cbsa_code = cb$cbsa_code[i], city = cb$city[i], place = m$NAMELSAD,
             cbd_lon = as.numeric(m$INTPTLON), cbd_lat = as.numeric(m$INTPTLAT))
}))
print(cen[, .(city, place)])
stopifnot(!anyNA(cen$cbd_lon))
fwrite(cen, file.path(DATA_REV, "cbd_points.csv"))
cp <- st_as_sf(cen, coords = c("cbd_lon", "cbd_lat"), crs = 4326)
idx <- match(lookup$cbsa_code, cen$cbsa_code)
lookup[, dist_cbd_km := as.numeric(st_distance(pts, cp[idx, ], by_element = TRUE)) / 1000]
fwrite(lookup[, .(GEOID, dist_cbd_km)], file.path(DATA_REV, "cbd_distance.csv"))

# ---- 2. HMS smoke days -------------------------------------------------------
hms_dir <- file.path(DATA_REV, "hms_smoke"); dir.create(hms_dir, showWarnings = FALSE)
days <- seq(as.Date("2015-06-01"), as.Date("2020-08-31"), by = "day")
days <- days[as.integer(format(days, "%m")) %in% SUMMER_MONTHS]
sf_use_s2(FALSE)
# Some HMS shapefiles contain rings that are not closed (GEOS refuses them).
# Close each ring explicitly and rebuild the polygon; drop a feature only if
# it still cannot be built (counted in hms_day_status.csv).
close_rings <- function(g) {
  cl <- function(m) { m <- m[stats::complete.cases(m), , drop = FALSE]
    if (nrow(m) < 3) return(NULL)
    if (any(m[1, ] != m[nrow(m), ])) m <- rbind(m, m[1, ]); if (nrow(m) < 4) NULL else m }
  out <- lapply(seq_along(g), function(i) {
    x <- g[[i]]
    polys <- if (inherits(x, "MULTIPOLYGON")) unclass(x) else list(unclass(x))
    polys <- lapply(polys, function(pp) Filter(Negate(is.null), lapply(pp, cl)))
    polys <- Filter(function(pp) length(pp) > 0, polys)
    if (!length(polys)) return(NULL)
    tryCatch(st_make_valid(st_multipolygon(polys)), error = function(e) NULL)
  })
  keep <- !vapply(out, is.null, TRUE)
  list(geom = st_sfc(out[keep], crs = st_crs(g)), keep = keep)
}
safe_valid <- function(p) {
  v <- tryCatch(st_make_valid(p), error = function(e) NULL)
  if (!is.null(v)) return(list(p = v, dropped = 0L))
  cr <- close_rings(st_geometry(p))
  p <- p[cr$keep, ]; if (nrow(p)) st_geometry(p) <- cr$geom
  list(p = p, dropped = sum(!cr$keep))
}
n_day <- 0L
smoke <- rbindlist(lapply(days, function(d) {
  n_day <<- n_day + 1L; if (n_day %% 50 == 0) msg("  HMS day", n_day, "of", length(days))
  ymd <- format(d, "%Y%m%d")
  zf <- file.path(hms_dir, paste0("hms_smoke", ymd, ".zip"))
  url <- sprintf("https://satepsanone.nesdis.noaa.gov/pub/FIRE/web/HMS/Smoke_Polygons/Shapefile/%s/%s/hms_smoke%s.zip",
                 format(d, "%Y"), format(d, "%m"), ymd)
  if (!file.exists(zf)) try(download.file(url, zf, mode = "wb", quiet = TRUE), silent = TRUE)
  if (!file.exists(zf) || file.size(zf) < 200) return(data.table(date = d, GEOID = NA_character_, status = "missing"))
  ex <- file.path(tempdir(), ymd); unzip(zf, exdir = ex)
  shp <- list.files(ex, pattern = "\\.shp$", full.names = TRUE)[1]
  p <- try(st_read(shp, quiet = TRUE), silent = TRUE)
  if (inherits(p, "try-error") || !nrow(p)) return(data.table(date = d, GEOID = NA_character_, status = "none"))
  if (is.na(st_crs(p))) st_crs(p) <- 4326
  if ("Density" %in% names(p)) p <- p[p$Density %in% c("Medium", "Heavy"), ]
  if (!nrow(p)) return(data.table(date = d, GEOID = NA_character_, status = "none"))
  sv <- safe_valid(st_transform(p, 4326)); p <- sv$p
  st <- if (sv$dropped > 0) paste0("ok_dropped_", sv$dropped) else "ok"
  if (!nrow(p)) return(data.table(date = d, GEOID = NA_character_, status = st))
  hit <- lengths(st_intersects(pts, p)) > 0
  if (!any(hit)) return(data.table(date = d, GEOID = NA_character_, status = st))
  data.table(date = d, GEOID = lookup$GEOID[hit], status = st)
}), fill = TRUE)
status <- smoke[, .(status = status[1]), by = date]
msg("HMS days:", nrow(status), "| missing files:", sum(status$status == "missing"),
    "| days with unrepairable polygons dropped:", sum(grepl("dropped", status$status)))
fwrite(status, file.path(DATA_REV, "hms_day_status.csv"))
fwrite(smoke[startsWith(status, "ok") & !is.na(GEOID), .(GEOID, date)], file.path(DATA_REV, "smoke_days.csv"))

# ---- 3. Segregation -----------------------------------------------------------
acs <- fread(file.path(DATA_REV, "acs_2016_2020.csv"), colClasses = list(character = "GEOID"))
s <- merge(acs, lookup[, .(GEOID, cbsa_code)], by = "GEOID")[total_pop > 0]
grp <- c("nhwhite", "nhblack", "hispanic", "nhasian", "nhother_all")
for (g in grp) s[, (paste0("pi_", g)) := get(g) / total_pop]
for (g in grp) s[, (paste0("Pi_", g)) := sum(get(g)) / sum(total_pop), by = cbsa_code]
s[, divergence := Reduce(`+`, lapply(grp, function(g) {
  pi <- get(paste0("pi_", g)); Pi <- get(paste0("Pi_", g)); ifelse(pi > 0, pi * log(pi / Pi), 0) }))]
s[, entropy := -Reduce(`+`, lapply(grp, function(g) { pi <- get(paste0("pi_", g)); ifelse(pi > 0, pi * log(pi), 0) })) / log(length(grp))]
s[, lq_white := pi_nhwhite / Pi_nhwhite]
t_hi <- quantile(s$divergence, 2/3); t_lo <- quantile(s$divergence, 1/3); e_med <- median(s$entropy)
s[, obi_class := fcase(
  divergence >= t_hi & pi_nhwhite > 0.5 & lq_white > 1.25, "High white segregation",
  divergence >= t_hi & pi_nhwhite <= 0.5,                  "High POC segregation",
  divergence <= t_lo & entropy >= e_med & (pi_nhblack + pi_hispanic) >= 0.20, "Racially integrated",
  default = "Low-medium segregation")]
fwrite(s[, .(GEOID, divergence, entropy, lq_white, obi_class)], file.path(DATA_REV, "segregation_tract.csv"))
dis <- s[, .(dissim_bw = 0.5 * sum(abs(nhblack / sum(nhblack) - nhwhite / sum(nhwhite)))), by = cbsa_code]
fwrite(dis, file.path(DATA_REV, "segregation_cbsa.csv"))
print(s[, .N, by = obi_class])
msg("A7 done")
