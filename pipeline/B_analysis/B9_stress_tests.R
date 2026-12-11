# Stress tests.

source("pipeline/R/00_config.R"); source("pipeline/R/00_functions.R")
m <- read_master()
a <- m[(analytic)]; add_exceed(a)
zs <- function(x) as.numeric(scale(x))
a[, `:=`(poc = zs(pct_poc), pov = zs(pct_poverty), rent = zs(pct_renter), pre60 = zs(pct_pre1960))]
results <- list()
cer3 <- function(d) sapply(GROUPS_MAIN, function(g) cer_strat(d[dominant_group == g]))
bw <- function(d) d[dominant_group == "Black", wmean(j, total_pop)] / d[dominant_group == "White", wmean(j, total_pop)]
obs_cer <- cer3(a); obs_bw <- bw(a)

# ---- ST1 --------------------------------------------------------------------------
st1 <- do.call(rbind, parallel::mclapply(seq_len(N_PERM), function(r) {
  set.seed(SEED + r); d <- copy(a)[, pm25_z := sample(pm25_z), by = cbsa_code]; add_exceed(d); cer3(d) }, mc.cores = N_CORES))
results$ST1 <- data.table(test = "ST1 PM2.5 permuted within CBSA", quantity = paste("CER", GROUPS_MAIN),
                          observed = obs_cer, null_mean = colMeans(st1), null_lo = apply(st1, 2, function(x) pct_ci(x)[1]),
                          null_hi = apply(st1, 2, function(x) pct_ci(x)[2]), expected_under_null = 1)

# ---- ST2 --------------------------------------------------------------------------
st2 <- unlist(parallel::mclapply(seq_len(N_PERM), function(r) {
  set.seed(SEED + 10000 + r); d <- copy(a)[, dominant_group := sample(dominant_group), by = cbsa_code]; bw(d) }, mc.cores = N_CORES))
results$ST2 <- data.table(test = "ST2 composition labels permuted within CBSA", quantity = "B-W joint ratio",
                          observed = obs_bw, null_mean = mean(st2), null_lo = pct_ci(st2)[1], null_hi = pct_ci(st2)[2],
                          expected_under_null = 1)

# ---- ST3 --------------------------------------------------------------------------
# Known truth: Gaussian copula within CBSA, group-specific correlation and
# group mean shifts on the real tract/CBSA/group/weight structure.
rho <- c(White = 0.55, Black = 0.25, Hispanic = 0.15, Mixed = 0.35, Asian = 0.35)
mu  <- c(White = -0.25, Black = 0.55, Hispanic = 0.45, Mixed = 0.15, Asian = 0.20)
simulate <- function(d, seed) { set.seed(seed); d <- copy(d)
  z1 <- rnorm(nrow(d)); z2 <- rnorm(nrow(d)); r <- rho[d$dominant_group]; s <- mu[d$dominant_group]
  d[, `:=`(lst_z = s + z1, pm25_z = s + r * z1 + sqrt(1 - r^2) * z2)]; add_exceed(d); d }
big <- rbindlist(lapply(1:20, function(k) simulate(a, 900000 + k)[, cbsa_code := cbsa_code]))  # truth: 20 replicates pooled
truth <- cer3(big); rm(big)
B_SIM <- min(B_BOOT, 1000)
st3 <- rbindlist(parallel::mclapply(seq_len(N_SIM), function(r) {
  d <- simulate(a, SEED + 20000 + r)
  est <- cer3(d)
  S <- d[dominant_group %in% GROUPS_MAIN, .(N = sum(total_pop), H = sum(total_pop * h), P = sum(total_pop * p), J = sum(total_pop * j)), by = .(cbsa_code, dominant_group)]
  f <- function(s) sapply(GROUPS_MAIN, function(g) { x <- s[dominant_group == g]; sum(x$J) / sum(x$H * x$P / x$N) })
  cbs <- unique(S$cbsa_code); Sl <- split(S, by = "cbsa_code")
  set.seed(r); bb <- t(sapply(seq_len(B_SIM), function(b) f(rbindlist(Sl[sample.int(length(cbs), length(cbs), TRUE)]))))
  jj <- t(sapply(cbs, function(cc) f(S[cbsa_code != cc])))
  rbindlist(lapply(seq_along(GROUPS_MAIN), function(i) { ci <- bca_ci(est[i], bb[, i], jj[, i])
    data.table(sim = r, group = GROUPS_MAIN[i], est = est[i], lo = ci[1], hi = ci[2]) }))
}, mc.cores = N_CORES))
st3 <- merge(st3, data.table(group = GROUPS_MAIN, truth = truth), by = "group")
results$ST3 <- st3[, .(test = "ST3 simulation with known truth", quantity = paste("CER", group[1]),
                      observed = mean(est), null_mean = truth[1], null_lo = mean(lo <= truth & hi >= truth),
                      null_hi = mean(est - truth) / truth[1], expected_under_null = 0.95), by = group][, !"group"]
setnames(results$ST3, c("observed", "null_mean", "null_lo", "null_hi"), c("mean_estimate", "true_value", "bca_coverage", "relative_bias"))

# ---- ST4 --------------------------------------------------------------------------
st4 <- rbindlist(lapply(GROUPS_MAIN, function(g) {
  d <- copy(a)
  qh <- d[dominant_group != g, .(qh = quantile(lst_z, P_PRIMARY), qp = quantile(pm25_z, P_PRIMARY)), by = cbsa_code]
  d <- merge(d, qh, by = "cbsa_code")
  d[, `:=`(h = as.integer(lst_z > qh), p = as.integer(pm25_z > qp))][, j := h * p]
  data.table(group = g, cer_logo = cer_strat(d[dominant_group == g]), cer_primary = obs_cer[g],
             bw_joint_logo = if (g %in% c("Black", "White")) bw(d) else NA_real_)
}))
results$ST4 <- data.table(test = "ST4 leave-group-out thresholds", quantity = c(paste("CER", st4$group), "B-W joint ratio (thresholds without Black tracts)", "B-W joint ratio (thresholds without White tracts)"),
                          observed = c(st4$cer_primary, obs_bw, obs_bw), null_mean = c(st4$cer_logo, st4[group == "Black", bw_joint_logo], st4[group == "White", bw_joint_logo]),
                          null_lo = NA, null_hi = NA, expected_under_null = NA)

# ---- ST5 --------------------------------------------------------------------------
head_stats <- function(d) {
  fe <- lm(ccei ~ poc + pov + rent + pre60 + factor(cbsa_code), data = d)
  hh <- d[!is.na(holc_grade)][, grade := factor(holc_grade, levels = c("A", "B", "C", "D"))]
  fl <- glm(j ~ grade + poc + pov + rent + pre60 + factor(cbsa_code), data = hh, family = binomial)
  c(bw_joint = bw(d), cer3(d), poc_beta_fe = unname(coef(fe)["poc"]), holc_or_fe = unname(exp(coef(fl)["gradeD"])))
}
full <- head_stats(a)
lo5 <- do.call(rbind, parallel::mclapply(unique(a$cbsa_code), function(cc) c(head_stats(a[cbsa_code != cc])), mc.cores = N_CORES))
rownames(lo5) <- unique(a$cbsa_code)
infl <- data.table(quantity = names(full), full = full, loco_min = apply(lo5, 2, min, na.rm = TRUE), loco_max = apply(lo5, 2, max, na.rm = TRUE),
                   most_influential = a[match(rownames(lo5)[apply(abs(sweep(lo5, 2, full)), 2, which.max)], cbsa_code), cbsa_title])
write_tab(infl, "stress_ST5_loco_influence")
results$ST5 <- infl[, .(test = "ST5 leave-one-CBSA-out", quantity, observed = full, null_mean = NA, null_lo = loco_min, null_hi = loco_max, expected_under_null = NA)]

# ---- ST6 --------------------------------------------------------------------------
hh <- a[!is.na(holc_grade)][, grade := factor(holc_grade, levels = c("A", "B", "C", "D"))]
hh[, dband := cut(dist_cbd_km, unique(quantile(dist_cbd_km, 0:10 / 10)), include.lowest = TRUE), by = cbsa_code]
fit_or <- function(d) exp(coef(glm(j ~ grade + poc + pov + rent + pre60 + factor(cbsa_code), data = d, family = binomial))["gradeD"])
obs_or <- fit_or(hh)
st6 <- unlist(parallel::mclapply(seq_len(N_PERM), function(r) { set.seed(SEED + 30000 + r)
  d <- copy(hh)[, grade := sample(grade), by = .(cbsa_code, dband)]; fit_or(d) }, mc.cores = N_CORES))
results$ST6 <- data.table(test = "ST6 placebo HOLC (permuted within CBSA x distance decile)", quantity = "HOLC D vs A OR (FE logit)",
                          observed = obs_or, null_mean = mean(st6), null_lo = pct_ci(st6)[1], null_hi = pct_ci(st6)[2], expected_under_null = NA)
num("placebo_or_mean", mean(st6), 2); num("placebo_or_hi", pct_ci(st6)[2], 2); num("placebo_p", mean(st6 >= obs_or), 3)

out <- rbindlist(results, fill = TRUE)
write_tab(out, "stress_tests_summary")
num("st1_cer_null_white", out[test %like% "ST1" & quantity == "CER White", null_mean], 2)
num("st2_bw_null", out[test %like% "ST2", null_mean], 2)
x <- results$ST3; for (i in seq_len(nrow(x))) { g <- tolower(sub("CER ", "", x$quantity[i]))
  num(paste0("st3_coverage_", g), x$bca_coverage[i], 2); num(paste0("st3_relbias_", g), x$relative_bias[i], 3) }
save_numbers("B9_stress_tests")
print(out)
