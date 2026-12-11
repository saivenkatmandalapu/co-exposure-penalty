# Sensitivity analyses.

source("pipeline/R/00_config.R"); source("pipeline/R/00_functions.R")
suppressPackageStartupMessages(library(lme4))
m <- read_master()
A0 <- m[(analytic)]
zs <- function(x) as.numeric(scale(x))
A0[, `:=`(poc = zs(pct_poc), pov = zs(pct_poverty), rent = zs(pct_renter), pre60 = zs(pct_pre1960))]

# Rates from CBSA-level sufficient statistics (fast bootstrap)
rate_suff <- function(d, wcols) rbindlist(lapply(names(wcols), function(g) {
  w <- d[[wcols[[g]]]]
  d[, .(N = sum(w[.I]), H = sum(w[.I] * h), P = sum(w[.I] * p), J = sum(w[.I] * j)), by = cbsa_code][, grp := g]
}))
rate_stats <- function(s) {
  s <- s[N > 0]
  r <- s[, .(N = sum(N), H = sum(H), P = sum(P), J = sum(J), strat = sum(J) / sum(H * P / N)), by = grp]
  r[, `:=`(ph = H / N, pp = P / N, pj = J / N)]
  # fixed-length output: a resample (or stratum, e.g. the West) may contain no
  # tracts of a group; that group's statistics are then NA, not dropped.
  g <- function(grp_, col) { x <- r[grp == grp_][[col]]; if (length(x) == 1) x else NA_real_ }
  c(bw_joint = g("Black", "pj") / g("White", "pj"), bw_heat = g("Black", "ph") / g("White", "ph"),
    bw_pm = g("Black", "pp") / g("White", "pp"),
    cer_white = g("White", "strat"), cer_black = g("Black", "strat"), cer_hispanic = g("Hispanic", "strat"),
    joint_white = g("White", "pj"), joint_black = g("Black", "pj"))
}
boot_rates <- function(s, B = B_BOOT) {
  Sl <- split(s, by = "cbsa_code"); K <- length(Sl); set.seed(SEED)
  t(sapply(seq_len(B), function(b) { idx <- sample.int(K, K, replace = TRUE)
    rate_stats(rbindlist(lapply(seq_along(idx), function(i) copy(Sl[[idx[i]]])[, cbsa_code := paste0(cbsa_code, "_", i)]))) }))
}

pred_w <- function(d, thr = GROUP_THRESH) {
  d[, `:=`(w_White = total_pop * (pct_nhwhite >= thr), w_Black = total_pop * (pct_nhblack >= thr),
           w_Hispanic = total_pop * (pct_hispanic >= thr))]
  list(White = "w_White", Black = "w_Black", Hispanic = "w_Hispanic") }
grp_w <- function(d) list(White = "nhwhite", Black = "nhblack", Hispanic = "hispanic")

spec <- function(label, heat, pm, p = P_PRIMARY, national = FALSE, weights = "predominant", thr = GROUP_THRESH,
                 sample_filter = NULL, models = TRUE) {
  d <- copy(A0)
  if (!is.null(sample_filter)) d <- d[eval(sample_filter)]
  d <- d[is.finite(get(heat)) & is.finite(get(pm))]
  if (nrow(d) < 1000) { msg("spec skipped (no data):", label); return(NULL) }
  if (identical(national, TRUE)) {
    add_exceed(d, heat, pm, p, by = NULL)
  } else if (identical(national, "pm_only")) {          # PM2.5 national; heat relative to local climate
    add_exceed(d, heat, pm, p)
    pq <- quantile(d[[pm]], p, na.rm = TRUE)
    d[, p := as.integer(.SD[[1]] > pq), .SDcols = pm][, j := h * p]
  } else add_exceed(d, heat, pm, p)
  wc <- if (weights == "group_population") grp_w(d) else pred_w(d, thr)
  s <- rate_suff(d, wc); th <- rate_stats(s); bt <- boot_rates(s)
  out <- data.table(spec = label, n_tracts = nrow(d), stat = names(th), est = th,
                    lo = apply(bt, 2, function(x) pct_ci(x)[1]), hi = apply(bt, 2, function(x) pct_ci(x)[2]))
  if (models) {
    d[, `:=`(cx = (zs(get(heat)) + zs(get(pm))) / 2)]
    if (isFALSE(national)) d[, cx := ((get(heat) - mean(get(heat))) / sd(get(heat)) + (get(pm) - mean(get(pm))) / sd(get(pm))) / 2, by = cbsa_code]
    f <- lm(cx ~ poc + pov + rent + pre60 + factor(cbsa_code), data = d)      # within-CBSA, as in B2
    rc <- robust_coefs(f, d$cbsa_code, "poc")
    hh <- d[!is.na(holc_grade)][, grade := factor(holc_grade, levels = c("A", "B", "C", "D"))]
    fe <- glm(j ~ grade + poc + pov + rent + pre60 + factor(cbsa_code), data = hh, family = binomial)
    hc <- robust_coefs(fe, hh$cbsa_code, "gradeD")
    out <- rbind(out, data.table(spec = label, n_tracts = nrow(d), stat = c("poc_beta", "holc_or"),
                                 est = c(rc$est, exp(hc$est)), lo = c(rc$lo, exp(hc$lo)), hi = c(rc$hi, exp(hc$hi))))
  }
  msg("spec done:", label); out
}

# ---- Table S1 / Fig. 5: exposure surfaces and definitions ------------------------
S1 <- rbindlist(list(
  spec("Primary: FAQSD PM2.5 + MODIS LST",            "lst_z", "pm25_z"),
  spec("ACAG V5 summer PM2.5 + MODIS LST",             "lst_z", "acag_pm25_z"),
  spec("Di et al. PM2.5 (2015-16) + MODIS LST",        "lst_z", "di_pm25_z"),
  spec("FAQSD PM2.5 + PRISM Tmax",                     "prism_tmax_z", "pm25_z"),
  spec("FAQSD PM2.5 + Daymet Tmax",                    "daymet_tmax_z", "pm25_z"),
  spec("FAQSD PM2.5 + PRISM heat index",               "prism_hi_z", "pm25_z"),
  spec("FAQSD PM2.5, smoke days removed + MODIS LST",  "lst_z", "pm25_nosmoke_z"),
  spec("Ozone (MDA8) in place of PM2.5 + MODIS LST",   "lst_z", "o3_z"),
  spec("National thresholds, both stressors",   "lst_summer", "pm25_summer", national = TRUE),
  spec("National PM2.5 threshold, local heat",  "lst_z", "pm25_summer", national = "pm_only"),
  spec("Group-population weighting",            "lst_z", "pm25_z", weights = "group_population"),
  spec("Predominance threshold 60%",                   "lst_z", "pm25_z", thr = 60),
  spec("Predominance threshold 40%",                   "lst_z", "pm25_z", thr = 40)))
write_tab(S1, "tableS1_sensitivity_specifications")

# ---- Table 6: thresholds ----------------------------------------------------------
T6 <- rbindlist(lapply(P_GRID, function(pq) spec(sprintf("%dth percentile", round(100 * pq)), "lst_z", "pm25_z", p = pq, models = FALSE)))
write_tab(T6, "table6_threshold_sensitivity")
x <- T6[stat == "bw_joint"]; num("t6_bw_min", min(x$est), 2); num("t6_bw_max", max(x$est), 2)

# ---- Summer-by-summer (balanced panel, same tracts every year) -------------------
yrs <- fread(file.path(DATA_REV, "master_years.csv"), colClasses = list(character = "GEOID"))
bal <- yrs[GEOID %in% A0$GEOID & is.finite(lst) & is.finite(pm25)][, .N, by = GEOID][N == length(STUDY_YEARS), GEOID]
YR <- rbindlist(lapply(STUDY_YEARS, function(yy) {
  d <- merge(A0[GEOID %in% bal, !c("lst_z", "pm25_z")], yrs[year == yy, .(GEOID, ly = lst, py = pm25)], by = "GEOID")
  d[, `:=`(ly_z = (ly - mean(ly)) / sd(ly), py_z = (py - mean(py)) / sd(py)), by = cbsa_code]
  A_sav <- A0; A0 <<- d; on.exit(A0 <<- A_sav)
  r <- spec(paste("Summer", yy), "ly_z", "py_z"); r[, year := yy]; r }))
write_tab(YR, "tableS_year_by_year")
x <- YR[stat == "poc_beta"]; num("year_poc_min", min(x$est), 3); num("year_poc_max", max(x$est), 3)
x <- YR[stat == "bw_joint"]; num("year_bw_min", min(x$est), 2); num("year_bw_max", max(x$est), 2)
num("year_balanced_n", length(bal), 0)

# ---- CCEI weighting -----------------------------------------------------------------
CW <- rbindlist(lapply(c(0.3, 0.5, 0.7), function(wh) {
  d <- copy(A0); d[, cx := wh * lst_z + (1 - wh) * pm25_z]
  f <- lm(cx ~ poc + pov + rent + pre60 + factor(cbsa_code), data = d)
  rc <- robust_coefs(f, d$cbsa_code, "poc")
  gap <- d[dominant_group == "Black", wmean(cx, total_pop)] - d[dominant_group == "White", wmean(cx, total_pop)]
  data.table(w_heat = wh, poc_beta = rc$est, lo = rc$lo, hi = rc$hi, bw_ccei_gap = gap) }))
write_tab(CW, "tableS_ccei_weights")

# ---- Region and metro-size strata ----------------------------------------------------
sz <- A0[, .(pop = sum(total_pop)), by = cbsa_code][, size := cut(rank(-pop), c(0, 17, 34, 50), labels = c("Largest third", "Middle third", "Smallest third"))]
A0 <- merge(A0, sz[, .(cbsa_code, size)], by = "cbsa_code")
ST <- rbind(
  rbindlist(lapply(c("Northeast", "Midwest", "South", "West"), function(rg)
    spec(paste("Region:", rg), "lst_z", "pm25_z", sample_filter = bquote(region == .(rg)), models = FALSE))),
  rbindlist(lapply(levels(sz$size), function(s)
    spec(paste("Metro size:", s), "lst_z", "pm25_z", sample_filter = bquote(size == .(s)), models = FALSE))))
write_tab(ST, "tableS_strata_region_size")
for (rg in c("Northeast", "Midwest", "South", "West")) {
  x <- ST[spec == paste("Region:", rg) & stat == "bw_joint"]; num(paste0("bw_", tolower(rg)), x$est, 2) }

# ---- OBI segregation typology --------------------------------------------
d <- copy(A0); add_exceed(d)
OB <- d[, .(n = .N, pop = sum(total_pop), joint_pct = 100 * wmean(j, total_pop), ccei = wmean(ccei, total_pop)), by = obi_class]
write_tab(OB, "tableS_obi_typology")
d[, obi := relevel(factor(obi_class), ref = "Racially integrated")]
f1 <- lm(ccei ~ poc + pov + rent + pre60 + obi + factor(cbsa_code), data = d)
ob_rc <- robust_coefs(f1, d$cbsa_code, c("poc", grep("^obi", names(coef(f1)), value = TRUE)))
write_tab(ob_rc, "tableS_obi_model"); num("poc_beta_obi_adjusted", ob_rc[term == "poc", est], 3)

# headline numbers from S1
for (lab in unique(S1$spec)) { k <- gsub("[^a-z0-9]+", "_", tolower(substr(lab, 1, 40)))
  for (st in c("bw_joint", "holc_or", "poc_beta")) { x <- S1[spec == lab & stat == st]
    if (nrow(x)) { num(paste0("S1_", k, "_", st), x$est, 2); num(paste0("S1_", k, "_", st, "_lo"), x$lo, 2); num(paste0("S1_", k, "_", st, "_hi"), x$hi, 2) } } }
save_numbers("B6_sensitivity")
print(dcast(S1, spec ~ stat, value.var = "est"))
