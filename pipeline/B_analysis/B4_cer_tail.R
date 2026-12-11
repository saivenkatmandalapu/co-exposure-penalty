# Conditional exceedance ratios and tail co-occurrence.

source("pipeline/R/00_config.R"); source("pipeline/R/00_functions.R")
suppressPackageStartupMessages(library(copula))
m <- read_master()
a <- m[(analytic)]; add_exceed(a); add_pobs(a)

# ---- CBSA x group sufficient statistics -------------------------------------------
suff <- function(d) {
  base <- d[, .(N = sum(total_pop), H = sum(total_pop * h), P = sum(total_pop * p), J = sum(total_pop * j)),
            by = .(cbsa_code, dominant_group)]
  for (u in U_GRID) {
    s <- d[, .(A = sum(total_pop * (U > u)), Bj = sum(total_pop * (U > u & V > u))), by = .(cbsa_code, dominant_group)]
    setnames(s, c("A", "Bj"), paste0(c("A_", "B_"), u))
    base <- merge(base, s, by = c("cbsa_code", "dominant_group"))
  }
  base
}
S <- suff(a)[dominant_group %in% GROUPS_MAIN]

stats_from <- function(s) {
  out <- c()
  for (g in GROUPS_MAIN) {
    x <- s[dominant_group == g]
    N <- sum(x$N); H <- sum(x$H); P <- sum(x$P); J <- sum(x$J)
    out[paste0(g, ".cer_pooled")] <- (J / N) / ((H / N) * (P / N))
    out[paste0(g, ".cer_strat")]  <- J / sum(x$H * x$P / x$N)
    out[paste0(g, ".or_mh")]      <- sum(x$J * (x$N - x$H - x$P + x$J) / x$N) / sum((x$H - x$J) * (x$P - x$J) / x$N)
    out[paste0(g, ".P_heat")] <- H / N; out[paste0(g, ".P_pm")] <- P / N; out[paste0(g, ".P_joint")] <- J / N
    for (u in U_GRID) {
      A <- sum(x[[paste0("A_", u)]]); B <- sum(x[[paste0("B_", u)]])
      out[paste0(g, ".chi_", u)]    <- B / A
      out[paste0(g, ".chibar_", u)] <- if (B > 0) 2 * log(A / N) / log(B / N) - 1 else NA
    }
  }
  # Contrasts and the Black-White decomposition terms
  for (st in c("cer_strat", "cer_pooled", paste0("chi_", U_GRID))) {
    out[paste0("WminusB.", st)] <- out[paste0("White.", st)] - out[paste0("Black.", st)]
    out[paste0("WminusH.", st)] <- out[paste0("White.", st)] - out[paste0("Hispanic.", st)]
    out[paste0("BminusH.", st)] <- out[paste0("Black.", st)] - out[paste0("Hispanic.", st)]
  }
  out["BW.joint_ratio"] <- out["Black.P_joint"] / out["White.P_joint"]
  out["BW.heat_ratio"]  <- out["Black.P_heat"] / out["White.P_heat"]
  out["BW.pm_ratio"]    <- out["Black.P_pm"] / out["White.P_pm"]
  out["BW.dependence_ratio"] <- out["Black.cer_pooled"] / out["White.cer_pooled"]
  out
}
theta <- stats_from(S)

# Bootstrap over CBSAs on sufficient statistics (identical to resampling tracts)
cbs <- unique(S$cbsa_code); K <- length(cbs); Sl <- split(S, by = "cbsa_code")
set.seed(SEED)
boot <- t(sapply(seq_len(B_BOOT), function(b) {
  idx <- sample.int(K, K, replace = TRUE)
  s <- rbindlist(lapply(seq_along(idx), function(i) copy(Sl[[idx[i]]])[, cbsa_code := paste0(cbsa_code, "_", i)]))
  stats_from(s)
}))
jack <- t(sapply(cbs, function(cc) stats_from(S[cbsa_code != cc])))
saveRDS(list(theta = theta, boot = boot, jack = jack), file.path(OUT_CACHE, "B4_cer_tail_bootstrap.rds"))
sb <- summ_boot(theta, boot, jack)
# two-sided bootstrap p for contrasts
sb[, p_boot := sapply(stat, function(s) { x <- boot[, s]; x <- x[is.finite(x)]; 2 * min(mean(x <= 0), mean(x >= 0)) })]
sb[!grepl("minus", stat), p_boot := NA]
write_tab(sb, "cer_tail_bootstrap_summary")

tabS5 <- rbindlist(lapply(GROUPS_MAIN, function(g) {
  f <- function(s) sb[stat == paste0(g, ".", s)]
  data.table(group = g, P_heat = theta[paste0(g, ".P_heat")], P_pm = theta[paste0(g, ".P_pm")],
             P_joint = theta[paste0(g, ".P_joint")],
             cer_strat = f("cer_strat")$est, cer_strat_lo = f("cer_strat")$bca_lo, cer_strat_hi = f("cer_strat")$bca_hi,
             cer_pooled = f("cer_pooled")$est, cer_pooled_lo = f("cer_pooled")$bca_lo, cer_pooled_hi = f("cer_pooled")$bca_hi,
             or_mh = f("or_mh")$est, or_mh_lo = f("or_mh")$bca_lo, or_mh_hi = f("or_mh")$bca_hi)
}))
write_tab(tabS5, "tableS5_cer")
for (g in GROUPS_MAIN) { x <- tabS5[group == g]; k <- tolower(g)
  num(paste0("cer_", k), x$cer_strat, 2); num(paste0("cer_", k, "_lo"), x$cer_strat_lo, 2); num(paste0("cer_", k, "_hi"), x$cer_strat_hi, 2)
  num(paste0("cer_pooled_", k), x$cer_pooled, 2); num(paste0("cer_pooled_", k, "_lo"), x$cer_pooled_lo, 2); num(paste0("cer_pooled_", k, "_hi"), x$cer_pooled_hi, 2)
  num(paste0("ormh_", k), x$or_mh, 2) }
for (cst in c("WminusB", "WminusH", "BminusH")) { x <- sb[stat == paste0(cst, ".cer_strat")]
  num(paste0("cer_contrast_", cst), x$est, 2); num(paste0("cer_contrast_", cst, "_p"), x$p_boot, 3) }

chi <- rbindlist(lapply(GROUPS_MAIN, function(g) rbindlist(lapply(U_GRID, function(u) {
  x <- sb[stat == paste0(g, ".chi_", u)]; y <- sb[stat == paste0(g, ".chibar_", u)]
  data.table(group = g, u = u, chi = x$est, chi_lo = x$pct_lo, chi_hi = x$pct_hi, independence = 1 - u,
             chibar = y$est, chibar_lo = y$pct_lo, chibar_hi = y$pct_hi) }))))
write_tab(chi, "tableS8_chi_curve")
for (g in GROUPS_MAIN) for (u in c(0.8, 0.95, 0.975)) {
  x <- chi[group == g & u == get("u", envir = environment())]
}
for (g in GROUPS_MAIN) { k <- tolower(g)
  x <- chi[group == g & abs(u - 0.975) < 1e-9]; num(paste0("chi975_", k), x$chi, 3); num(paste0("chibar975_", k), x$chibar, 2)
  x <- chi[group == g & abs(u - 0.8) < 1e-9];   num(paste0("chi80_", k), x$chi, 3) }

# ---- Supplement: model-based tail dependence --------------------------------------
cfg_lambda <- function(U, V) {
  xi <- -log(U); eta <- -log(V); g <- 0.5772156649
  lA <- function(t) -g + mean(log(pmax((1 - t) * xi, t * eta)))
  A <- exp(lA(0.5) - 0.5 * lA(0) - 0.5 * lA(1)); max(0, min(1, 2 * (1 - A)))
}
# estimate.variance = FALSE: the variance step calls LAPACK solve(), which
# segfaults inside forked workers with Apple's Accelerate BLAS; the bootstrap
# gives the uncertainty anyway.
gum_lambda <- function(U, V) { th <- try(coef(fitCopula(gumbelCopula(), cbind(U, V), method = "mpl", estimate.variance = FALSE)), silent = TRUE)
  if (inherits(th, "try-error")) NA else 2 - 2^(1 / max(1, th)) }
tail_stats <- function(d) unlist(lapply(GROUPS_MAIN, function(g) { x <- d[dominant_group == g]
  # group pseudo-observations re-ranked within the group (copulas are fitted to the group's own ranks)
  u <- frank(x$U) / (nrow(x) + 1); v <- frank(x$V) / (nrow(x) + 1)
  setNames(c(cfg_lambda(u, v), gum_lambda(u, v)), paste0(g, c(".cfg", ".gumbel"))) }))
lam_hat <- tail_stats(a)
# (model refit in every replicate: B_BOOT_GLMM replicates; Monte Carlo SE reported)
lam_boot <- block_boot(a[, .(cbsa_code, dominant_group, U, V)], tail_stats, B = B_BOOT_GLMM)
saveRDS(lam_boot, file.path(OUT_CACHE, "B4_lambda_bootstrap.rds"))
lam <- summ_boot(lam_hat, lam_boot)
write_tab(lam, "tableS3_lambda_model_based")

# Test of extreme-value dependence (Kojadinovic & Yan 2010), random subsample of
# 2,000 tracts per group (the test is O(n^2)); seed fixed.
set.seed(SEED)
evt <- rbindlist(lapply(GROUPS_MAIN, function(g) { x <- a[dominant_group == g]; x <- x[sample.int(nrow(x), min(2000, nrow(x)))]
  t <- evTestK(cbind(x$U, x$V))
  data.table(group = g, statistic = t$statistic, p_value = t$p.value, n = nrow(x)) }))
write_tab(evt, "tableS_ev_dependence_test")
for (g in GROUPS_MAIN) num(paste0("evtest_p_", tolower(g)), evt[group == g, p_value], 3)

save_numbers("B4_cer_tail")
print(tabS5); print(chi[u %in% c(0.8, 0.95, 0.975)]); print(lam); print(evt)
