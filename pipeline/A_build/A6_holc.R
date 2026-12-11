# HOLC grades on 2020 tracts (area-weighted crosswalk).

source("pipeline/R/00_config.R"); source("pipeline/R/00_functions.R")
suppressPackageStartupMessages(library(sf))
sf_use_s2(FALSE)

tracts_path <- Sys.getenv("COEXP_TRACTS", file.path(DATA_REV, "tracts_study.gpkg"))
tr <- st_transform(st_read(tracts_path, quiet = TRUE)[, c("GEOID", "cbsa_code")], 5070)
if (!"cbsa_code" %in% names(tr) || all(is.na(tr$cbsa_code))) stop("tracts file needs cbsa_code")
tr$tract_area <- as.numeric(st_area(tr))

h <- st_read(file.path(RAW, "holc_redlining", "_holc_redlining.geojson"), quiet = TRUE)
h$grade <- toupper(trimws(h$grade))
h <- h[h$grade %in% c("A", "B", "C", "D"), ]
h <- st_make_valid(st_transform(h, 5070))
h <- h[!st_is_empty(h), c("grade")]
h$poly_id <- seq_len(nrow(h))
msg("HOLC polygons A-D:", nrow(h))

one <- function(cc) {
  t <- tr[tr$cbsa_code == cc, ]
  hp <- h[lengths(st_intersects(h, st_as_sfc(st_bbox(t)))) > 0, ]
  if (!nrow(hp)) return(NULL)
  t <- t[lengths(st_intersects(t, hp)) > 0, ]
  if (!nrow(t)) return(NULL)
  ix <- suppressWarnings(st_intersection(t, hp)); ix$a <- as.numeric(st_area(ix))
  ix <- as.data.table(st_drop_geometry(ix))[a > 0]
  # union within grade (neighbourhood polygons can overlap)
  gu <- do.call(rbind, lapply(intersect(c("A", "B", "C", "D"), unique(hp$grade)), function(g)
    st_sf(grade = g, geometry = st_union(hp[hp$grade == g, ]))))
  gx <- suppressWarnings(st_intersection(t, gu)); gx$a <- as.numeric(st_area(gx))
  gs <- as.data.table(st_drop_geometry(gx))[, .(share = sum(a) / tract_area[1]), by = .(GEOID, grade)]
  leg <- ix[, .(share = sum(a) / tract_area[1]), by = .(GEOID, poly_id, grade)][order(GEOID, -share)][, .SD[1], by = GEOID]
  list(gs = gs, leg = leg[, .(GEOID, holc_grade_legacy = grade, legacy_share = share)])
}
cbs <- unique(tr$cbsa_code)
res <- parallel::mclapply(cbs, function(cc) tryCatch(one(cc), error = function(e) { message(cc, ": ", conditionMessage(e)); NULL }),
                          mc.cores = N_CORES)
gs  <- rbindlist(lapply(res, `[[`, "gs")); leg <- rbindlist(lapply(res, `[[`, "leg"))

w <- dcast(gs, GEOID ~ grade, value.var = "share", fill = 0)
for (g in c("A", "B", "C", "D")) if (!g %in% names(w)) w[, (g) := 0]
setnames(w, c("A", "B", "C", "D"), paste0("share_", c("A", "B", "C", "D")))
w[, cover_raw := share_A + share_B + share_C + share_D]
w[, holc_cover := pmin(cover_raw, 1)]
w[, holc_plurality := c("A", "B", "C", "D")[max.col(as.matrix(.SD), ties.method = "first")],
  .SDcols = paste0("share_", c("A", "B", "C", "D"))]
w[, holc_score := (1 * share_A + 2 * share_B + 3 * share_C + 4 * share_D) / cover_raw]
w[, holc_grade_primary := fifelse(holc_cover >= HOLC_MIN_COVER, holc_plurality, NA_character_)]
w <- merge(w, leg, by = "GEOID", all.x = TRUE)
fwrite(w, file.path(DATA_REV, "holc_tracts.csv"), na = "NA")

cnt <- function(x) as.list(table(factor(x, levels = c("A", "B", "C", "D"))))
summ <- rbind(
  data.table(rule = "primary (plurality, cover>=0.5)", n = sum(!is.na(w$holc_grade_primary)), as.data.table(cnt(w$holc_grade_primary))),
  data.table(rule = "legacy (largest polygon, any cover)", n = sum(!is.na(w$holc_grade_legacy)), as.data.table(cnt(w$holc_grade_legacy))))
print(summ); write_tab(summ, "A6_holc_rules")
agree <- w[!is.na(holc_grade_primary) & !is.na(holc_grade_legacy), mean(holc_grade_primary == holc_grade_legacy)]
msg("agreement primary vs legacy where both defined:", f2(agree, 3), "| CBSAs with graded tracts:",
    uniqueN(merge(w[!is.na(holc_grade_primary)], as.data.table(st_drop_geometry(tr))[, .(GEOID, cbsa_code)], by = "GEOID")$cbsa_code))
