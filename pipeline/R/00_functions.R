# Estimators used throughout the analysis.

wmean <- function(x, w) { ok <- !is.na(x) & !is.na(w); sum(x[ok] * w[ok]) / sum(w[ok]) }

# Read the canonical analysis file. Counts are stored as integers; they are
# converted to double here so products of population sums cannot overflow.
read_master <- function(path = MASTER_PATH) {
  m <- fread(path, colClasses = list(character = c("GEOID", "cbsa_code", "STATEFP")))
  for (v in intersect(c("total_pop", "nhwhite", "nhblack", "hispanic", "nhasian", "nhother_all"), names(m)))
    set(m, j = v, value = as.double(m[[v]]))
  m
}

# ---- Numbers registry -------------------------------------------------------
# Every number quoted in the manuscript is written here, then merged by
# C_outputs/C3_numbers.R into numbers.json. The manuscript is checked against it.
.NUM <- new.env()
.NUM$items <- list()
num <- function(key, value, digits = 2, note = "") {
  .NUM$items[[key]] <- list(value = unname(value),
                            display = if (is.numeric(value)) formatC(value, format = "f", digits = digits) else as.character(value),
                            note = note)
  invisible(value)
}
save_numbers <- function(script_name) {
  f <- file.path(OUT_NUM, paste0(script_name, ".json"))
  write_json(.NUM$items, f, auto_unbox = TRUE, pretty = TRUE, digits = NA)
  msg("numbers written:", length(.NUM$items), "->", basename(f))
}

# ---- Exceedance flags --------------------------------------------------------
# Within-CBSA exceedance of quantile p, computed on the tracts in `d`
# (the analytic sample). type = 7 is R's default quantile.
add_exceed <- function(d, heat = "lst_z", pm = "pm25_z", p = P_PRIMARY,
                       by = "cbsa_code", suffix = "") {
  hn <- paste0("h", suffix); qn <- paste0("p", suffix); jn <- paste0("j", suffix)
  pp <- p
  exc <- function(x) as.integer(x > quantile(x, pp, na.rm = TRUE, type = 7))
  d[, (hn) := exc(.SD[[1]]), by = by, .SDcols = heat]
  d[, (qn) := exc(.SD[[1]]), by = by, .SDcols = pm]
  d[, (jn) := .SD[[1]] * .SD[[2]], .SDcols = c(hn, qn)]
  invisible(d)
}

# ---- Group rates and the four metrics ---------------------------------------
# Population-weighted marginal and joint exceedance, by group.
group_rates <- function(d, group = "dominant_group", w = "total_pop",
                        h = "h", p = "p", j = "j") {
  cols <- c(h, p, j, w)
  d[, .(n_tracts = .N, n_cbsa = uniqueN(cbsa_code), pop = sum(.SD[[4]]),
        P_heat  = wmean(.SD[[1]], .SD[[4]]),
        P_pm    = wmean(.SD[[2]], .SD[[4]]),
        P_joint = wmean(.SD[[3]], .SD[[4]])), by = c(group), .SDcols = cols]
}

# Pooled CER: P(joint) / (P(heat) P(pm)) within a group, pooling across CBSAs.
cer_pooled <- function(d, w = "total_pop") {
  wmean(d$j, d[[w]]) / (wmean(d$h, d[[w]]) * wmean(d$p, d[[w]]))
}

# CBSA-stratified (Mantel-Haenszel-type) CER: sum_c O_c / sum_c E_c with
# E_c = N_c * P_c(heat) * P_c(pm) computed within CBSA. Removes the spurious
# co-occurrence that pooling creates when CBSAs differ in both marginals.
cer_strat <- function(d, w = "total_pop") {
  s <- d[, .(O = sum(j * get(w)), N = sum(get(w)),
             ph = wmean(h, get(w)), pp = wmean(p, get(w))), by = cbsa_code]
  sum(s$O) / sum(s$N * s$ph * s$pp)
}

# Margin-free association: within-group odds ratio of the 2x2 exceedance table
# (population-weighted), pooled across CBSAs (Mantel-Haenszel).
or_mh <- function(d, w = "total_pop") {
  s <- d[, .(a = sum(j * get(w)), b = sum(h * (1 - p) * get(w)),
             c = sum((1 - h) * p * get(w)), dd = sum((1 - h) * (1 - p) * get(w)),
             N = sum(get(w))), by = cbsa_code]
  sum(s$a * s$dd / s$N) / sum(s$b * s$c / s$N)
}

# Weighted pseudo-observations: within-CBSA ranks (so tail measures share the
# CER's within-CBSA reference frame).
add_pobs <- function(d, heat = "lst_z", pm = "pm25_z", by = "cbsa_code") {
  d[, `:=`(U = frank(get(heat), ties.method = "average") / (.N + 1),
           V = frank(get(pm),   ties.method = "average") / (.N + 1)), by = by]
  invisible(d)
}
# chi(u) = P(V > u | U > u), population-weighted, within group.
chi_u <- function(d, u, w = "total_pop") {
  a <- d$U > u; if (!any(a)) return(NA_real_)
  sum((a & d$V > u) * d[[w]]) / sum(a * d[[w]])
}
# chi-bar(u) = 2 log P(U>u) / log P(U>u, V>u) - 1  (Coles, Heffernan, Tawn 1999)
chibar_u <- function(d, u, w = "total_pop") {
  pu <- sum((d$U > u) * d[[w]]) / sum(d[[w]])
  pj <- sum((d$U > u & d$V > u) * d[[w]]) / sum(d[[w]])
  if (pj <= 0 || pu <= 0) return(NA_real_)
  2 * log(pu) / log(pj) - 1
}

# ---- CBSA-block bootstrap ---------------------------------------------------
# stat_fun(d) returns a named numeric vector. Resamples whole CBSAs with
# replacement; resampled copies of a CBSA get distinct ids.
block_boot <- function(d, stat_fun, B = B_BOOT, seed = SEED, cores = N_CORES) {
  by_c <- split(d, by = "cbsa_code", keep.by = TRUE)
  K <- length(by_c)
  one <- function(b) {
    set.seed(seed + b)
    idx <- sample.int(K, K, replace = TRUE)
    bd <- rbindlist(lapply(seq_along(idx), function(k) {
      x <- by_c[[idx[k]]]; x <- copy(x); x[, cbsa_code := paste0(cbsa_code, "_", k)]; x }))
    stat_fun(bd)
  }
  res <- if (cores > 1 && .Platform$OS.type == "unix")
    parallel::mclapply(seq_len(B), one, mc.cores = cores) else lapply(seq_len(B), one)
  do.call(rbind, res)
}
# Leave-one-CBSA-out jackknife (for BCa acceleration and influence checks).
loco <- function(d, stat_fun) {
  cs <- unique(d$cbsa_code)
  out <- do.call(rbind, lapply(cs, function(cc) stat_fun(d[cbsa_code != cc])))
  rownames(out) <- cs
  out
}
# BCa interval (Efron 1987) from bootstrap draws and jackknife values.
bca_ci <- function(theta, boot, jack, alpha = 0.05) {
  boot <- boot[is.finite(boot)]; jack <- jack[is.finite(jack)]
  pl <- mean(boot < theta) + 0.5 * mean(boot == theta)
  pl <- min(max(pl, 1 / (2 * length(boot))), 1 - 1 / (2 * length(boot)))
  z0 <- qnorm(pl)
  jb <- mean(jack); num <- sum((jb - jack)^3); den <- 6 * sum((jb - jack)^2)^1.5
  a <- if (den > 0) num / den else 0
  zs <- qnorm(c(alpha / 2, 1 - alpha / 2))
  pr <- pnorm(z0 + (z0 + zs) / (1 - a * (z0 + zs)))
  unname(c(quantile(boot, pr, type = 6, names = FALSE), z0, a))
}
pct_ci <- function(boot, alpha = 0.05) quantile(boot[is.finite(boot)], c(alpha/2, 1 - alpha/2), names = FALSE, type = 6)

# Summarise a bootstrap: estimate, percentile CI, BCa CI (if jackknife given).
summ_boot <- function(theta, boot, jack = NULL) {
  out <- data.table(stat = names(theta), est = unname(theta),
                    se = apply(boot, 2, sd, na.rm = TRUE),
                    pct_lo = apply(boot, 2, function(x) pct_ci(x)[1]),
                    pct_hi = apply(boot, 2, function(x) pct_ci(x)[2]))
  if (!is.null(jack)) {
    bc <- t(sapply(seq_along(theta), function(i) bca_ci(theta[i], boot[, i], jack[, i])))
    out[, `:=`(bca_lo = bc[, 1], bca_hi = bc[, 2], z0 = bc[, 3], accel = bc[, 4])]
  }
  out
}

# ---- Regression helpers -----------------------------------------------------
# CR2 cluster-robust test for a fitted model. Uses clubSandwich when available;
# otherwise falls back to CR1 (sandwich::vcovCL) and labels the output.
robust_coefs <- function(fit, cluster, terms) {
  if (requireNamespace("clubSandwich", quietly = TRUE)) {
    ct <- clubSandwich::coef_test(fit, vcov = "CR2", cluster = cluster, test = "Satterthwaite")
    ct <- as.data.table(ct)
    est_col <- intersect(c("beta", "Est"), names(ct))[1]
    se_col  <- intersect(c("SE"), names(ct))[1]
    df_col  <- intersect(c("df_Satt", "df"), names(ct))[1]
    p_col   <- intersect(c("p_Satt", "p_val"), names(ct))[1]
    out <- data.table(term = ct$Coef, est = ct[[est_col]], se = ct[[se_col]],
                      df = ct[[df_col]], p = ct[[p_col]], vcov = "CR2")
  } else {
    # Fallback only for machines without clubSandwich (code testing). For a
    # mixed model it uses the fixed-effects-only lm/glm refit.
    if (inherits(fit, "merMod")) {
      ff <- lme4::nobars(formula(fit))
      fit <- if (inherits(fit, "glmerMod")) glm(ff, data = model.frame(fit), family = family(fit)) else lm(ff, data = model.frame(fit))
    }
    V <- sandwich::vcovCL(fit, cluster = cluster, type = "HC1")
    b <- coef(fit)
    se <- sqrt(diag(V))[names(b)]
    out <- data.table(term = names(b), est = b, se = se, df = length(unique(cluster)) - 1,
                      p = 2 * pt(-abs(b / se), length(unique(cluster)) - 1), vcov = "CR1-fallback")
  }
  out[, `:=`(lo = est - qt(0.975, df) * se, hi = est + qt(0.975, df) * se)]
  out[term %in% terms]
}

# ---- E-values (VanderWeele & Ding 2017) -------------------------------------
evalue_rr <- function(rr) { rr <- ifelse(rr < 1, 1 / rr, rr); rr + sqrt(rr * (rr - 1)) }
# OR -> RR: common outcome (>15%) uses sqrt(OR) (VanderWeele 2017)
or_to_rr <- function(or, common) if (common) sqrt(or) else or
# Standardised mean difference d -> RR = exp(0.91 d)
smd_to_rr <- function(d) exp(0.91 * d)

# ---- Formatting -------------------------------------------------------------
f2 <- function(x, d = 2) formatC(x, format = "f", digits = d)
fci <- function(est, lo, hi, d = 2) sprintf(paste0("%.", d, "f (%.", d, "f to %.", d, "f)"), est, lo, hi)
write_tab <- function(x, name) { fwrite(x, file.path(OUT_TAB, paste0(name, ".csv"))); msg("table:", name) }
